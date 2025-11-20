import numpy as np
import freud
import gsd.hoomd
import numpy as np
import glob, os
import numpy as np
import freud
import gsd.hoomd
import numpy as np
import math
import time
from collections import defaultdict
from sklearn.cluster import DBSCAN
from scipy.spatial import cKDTree as KDTree
from tqdm import tqdm
np.seterr(divide='ignore', invalid='ignore')

class CrystalAnalyzer():
    def connected_components(self,lists):
        neighbors = defaultdict(set)
        seen = set()
        for each in lists:
            for item in each:
                neighbors[item].update(each)
        def component(node, neighbors=neighbors, seen=seen, see=seen.add):
            nodes = set([node])
            next_node = nodes.pop
            while nodes:
                node = next_node()
                see(node)
                nodes |= neighbors[node] - seen
                yield node
        for node in neighbors:
            if node not in seen:
                yield sorted(component(node))

    def analyze_crystallinity(self, input_filename, output_filename):
        trajectory = gsd.hoomd.open(input_filename, 'r')
        out = gsd.hoomd.open(output_filename, 'w')

        q_cutoff = 0.25
        radius_dense = 2.0
        density_for_core_of_crystal = 2.0

        cluster_cutoff = 1.0
        angle_aligned_cutoff = 0.174533  # 10 deg

        for frame in tqdm(trajectory[7:1007:4],total=len(trajectory[7:1007:4])):
            try:
                box = freud.box.Box(*frame.configuration.box)

                box_cubic = freud.Box(Lx = frame.configuration.box[0],
                                        Ly = frame.configuration.box[1],
                                        Lz = frame.configuration.box[2])
                pos = frame.particles.position
                images = frame.particles.image

                new_pos = box.unwrap(pos, images)
                new_pos_wrapped = box_cubic.wrap(new_pos)
                #frame.particles.position = new_pos_wrapped
                #frame.configuration.box[3]=0
                box = box_cubic
                positions = np.asarray(new_pos_wrapped)

                system = (box_cubic, (positions))  # Convert to NumPy array for freud
                bonds = frame.bonds.group
                polymers = list(self.connected_components(bonds))

                ids_to_calculate_bond_vectors_from = []
                for p in polymers:
                    ids_to_calculate_bond_vectors_from.append([p[0], p[1]])
                    for i in range(1, len(p) - 1):
                        ids_to_calculate_bond_vectors_from.append([p[i - 1], p[i + 1]])
                    ids_to_calculate_bond_vectors_from.append([p[-2], p[-1]])
                ids_to_calculate_bond_vectors_from = np.array(ids_to_calculate_bond_vectors_from)

                all_bond_vectors = box_cubic.wrap((positions[ids_to_calculate_bond_vectors_from[:, 0]]) - (positions[ids_to_calculate_bond_vectors_from[:, 1]]))
                norm_all_bond_vectors = (all_bond_vectors) / np.linalg.norm(np.asarray(all_bond_vectors), axis=1, keepdims=True)

                norm_all_bond_vectors *= np.sign(norm_all_bond_vectors[:, 2])[:, np.newaxis]
                norm_all_bond_vectors[:, 0] *= np.sign(norm_all_bond_vectors[:, 0])
                norm_all_bond_vectors[:, 1] *= np.sign(norm_all_bond_vectors[:, 1])
                angle_theta = np.arccos(norm_all_bond_vectors[:, 2])
                angle_phi = np.sign(norm_all_bond_vectors[:, 1]) * np.arccos(norm_all_bond_vectors[:, 0] / np.sqrt(norm_all_bond_vectors[:, 0]**2 + norm_all_bond_vectors[:, 1]**2))
                angle_phi = np.nan_to_num(angle_phi)


                aq = freud.locality.Voronoi()
                neigh = aq.compute(system=system).nlist  # Use system with NumPy array
                neigh.filter(neigh.weights > 0.1)

                ql6_prime = freud.order.Steinhardt(l=6, wl=False, average=True, weighted=True)
                ql6_prime.compute(system=system, neighbors=neigh)
                ql4_prime = freud.order.Steinhardt(l=4, wl=False, average=True, weighted=True)
                ql4_prime.compute(system=system, neighbors=neigh)


                particle_index = np.arange(frame.particles.N)
                subsystem_index = particle_index[(np.asarray(ql4_prime.particle_order) > q_cutoff) & (np.asarray(ql6_prime.particle_order) > q_cutoff)]
                crystalline = np.ones(frame.particles.N, dtype=np.int32) * -2
                crystalline[subsystem_index] = 1
                neighbors_filtered = np.zeros(frame.particles.N, dtype=np.int32)
                neighbors_density = np.zeros(frame.particles.N)

                neigh.filter((crystalline[neigh.query_point_indices] > 0) & (crystalline[neigh.point_indices] > 0))  # Convert to NumPy for filtering
                all_remaining_particles = np.asarray(np.unique(neigh[:].flatten()))  # Convert back to CuPy

                labels = np.ones(frame.particles.N, dtype=np.int32) * -2

                if len(all_remaining_particles) > 0:

                    aq = freud.locality.AABBQuery(box_cubic, np.asanyarray(positions)[all_remaining_particles])  # Convert to NumPy
                    neigh2 = aq.query(np.asanyarray(positions)[all_remaining_particles], dict(r_max=radius_dense, exclude_ii=True))
                    nlist2 = neigh2.toNeighborList()

                    volume = 4*np.pi/3.*(radius_dense)**3
                    neighbors_density[all_remaining_particles] = nlist2.neighbor_counts/volume

                    neighbors_filtered[neighbors_density>density_for_core_of_crystal] = 1

                    neigh.filter(neighbors_filtered[neigh.query_point_indices] > 0 & (neighbors_filtered[neigh.point_indices] > 0))  # Convert to NumPy
                    all_remaining_particles_core = np.asarray(np.unique(neigh[:].flatten()))  # Convert back to CuPy

                    # cluster the crystalline, dense cores
                    if len(all_remaining_particles_core)>0:
                        cl = freud.cluster.Cluster()

                        current_pos = positions[all_remaining_particles_core]
                        system2 = freud.AABBQuery(box_cubic, current_pos)
                        cl.compute(system2,neighbors={"r_max": cluster_cutoff})
                        labels[all_remaining_particles_core] = cl.cluster_idx

                labels2 = np.copy(labels)
                labels3 = np.copy(labels)
                all_clusters_ids,counts = np.unique(labels3[labels3>-2],return_counts=True)

                av_theta_cluster =[]
                av_phi_cluster = []
                for k in all_clusters_ids:
                    av_theta_cluster.append(np.average(angle_theta[labels==k]))
                    av_phi_cluster.append(np.average(angle_phi[labels==k]))

                if len(counts)>0:

                    aq_new = freud.locality.Voronoi()
                    neigh_new = aq_new.compute(system=system).nlist  # Use system with NumPy array
                    for i in range(5):
                        for i,j in neigh_new[:]:
                            if crystalline[j]>0 and crystalline[i]>0 and labels[j]>=0 and labels[i]<0:
                                # j = cluster
                                # i = test particle
                                cluster_id_to_be_added_to = labels[j]
                                if np.abs(av_theta_cluster[cluster_id_to_be_added_to]-angle_theta[i])<angle_aligned_cutoff and\
                                np.abs(av_phi_cluster[cluster_id_to_be_added_to]-angle_phi[i])< angle_aligned_cutoff:
                                    labels2[i] = cluster_id_to_be_added_to


                frame_new = gsd.hoomd.Frame()
                frame_new.particles.N = frame.particles.N #len(new_pos_wrapped)
                frame_new.particles.position = np.asarray(new_pos_wrapped)
                frame_new.particles.image = frame.particles.image
                frame_new.particles.typeid = frame.particles.typeid
                frame_new.particles.types = frame.particles.types
                frame_new.configuration.step = frame.configuration.step
                frame_new.configuration.box = frame.configuration.box
                frame_new.configuration.box[3]=0

                frame_new.bonds.N = frame.bonds.N
                frame_new.bonds.group = frame.bonds.group

                frame_new.log['particles/order_q4']=ql4_prime.particle_order
                frame_new.log['particles/order_q6']=ql6_prime.particle_order

                frame_new.log['particles/angle_phi']= angle_phi
                frame_new.log['particles/angles_theta']= angle_theta

                frame_new.log['particles/cluster_ids'] = labels2
                frame_new.log['particles/crystalline'] = crystalline
                frame_new.log['particles/core_ids'] = labels

                frame_new.log['particles/neigh_density'] = neighbors_density

                out.append(frame_new)
                out.flush()
            except Exception as e:
                print(f"Error processing frame {e}")
                continue
        out.close()



files = glob.glob('../Data/Protocol_*/**/trajectory_*.gsd',recursive=True)



files = ['../Data/Protocol_A/Monodisperse/50/Wi_10/trajectory_A_length_50_Wi_10_r2.gsd']

files = ['../Data/Protocol_A/Monodisperse/30/Wi_0/trajectory_A_length_30_Wi_0_r0.gsd']

files = ['../Data/Protocol_A/Monodisperse/100/Wi_0/trajectory_A_length_100_Wi_0_r0.gsd']

files = ['../Data/Protocol_A/Monodisperse/200/Wi_1/trajectory_A_length_200_Wi_1_r0.gsd']

files =['../Data/Protocol_A/Bidisperse/30-200/Wi_10/trajectory_A_length_30_200_Wi_10.gsd',
        ]

files = ['../Data/Protocol_C/Bidisperse/30-100/Wi_10/trajectory_C_length_30_100_Wi_10.gsd']

files =['../Data/Protocol_A/Monodisperse/200/Wi_1/trajectory_A_length_200_Wi_1_r1.gsd']

files = ['../Data/Protocol_C/Bidisperse/30-100/Wi_1/trajectory_C_length_30_100_Wi_1.gsd']

files =['../Data/Protocol_C/Bidisperse/50-200/Wi_1/trajectory_C_length_50_200_Wi_1.gsd']

N = len(files)

for i,name in enumerate(files):
    folder_name = os.path.dirname(name)
    file_name = os.path.basename(name)
    file_name =file_name.replace('trajectory','crystals')
    output_filename = folder_name+'/'+file_name

    #print(f"Processing file {name} {i}/{N}")

   #if not os.path.isfile(output_filename):
   #     print(f"Processing file {name} {i}/{N}")
    analyzer = CrystalAnalyzer()
    analyzer.analyze_crystallinity(name, output_filename)
    #else:
    #    print(name,os.path.getmtime(name)>os.path.getmtime(output_filename))
