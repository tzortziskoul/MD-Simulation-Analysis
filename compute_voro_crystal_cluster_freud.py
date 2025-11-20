#!/usr/bin/env python3
"""
Analyze crystallinity on a single quench.gsd file, sampling every 3 frames,
produce a summary with step and crystallinity percentage, and save per-particle
data under frame.log['particles/...'] as q4, q6, crystalline, cluster_ids.

Usage:
    python run_crystallinity.py <input_quench.gsd> <output_crystal.gsd> <summary.txt>
"""
import sys
import os
import numpy as np
import freud
import gsd.hoomd
from collections import defaultdict
from tqdm import tqdm

np.seterr(divide='ignore', invalid='ignore')


class CrystalAnalyzer:
    def connected_components(self, lists):
        neighbors = defaultdict(set)
        seen = set()
        for each in lists:
            for item in each:
                neighbors[item].update(each)

        def component(node, neighbors=neighbors, seen=seen, see=seen.add):
            nodes = {node}
            while nodes:
                n = nodes.pop()
                see(n)
                nodes |= neighbors[n] - seen
                yield n

        for node in neighbors:
            if node not in seen:
                yield sorted(component(node))

    def analyze_crystallinity(self, traj, out, summary):
        q_cutoff = 0.25
        radius_dense = 2.0
        density_threshold = 2.0
        cluster_cutoff = 1.0
        angle_cutoff = 0.174533  # ~10°

        total_frames = len(traj)
        for idx in tqdm(range(0, total_frames, 3), desc="Analyzing frames"):
            frame = traj[idx]
            step = frame.configuration.step
            try:
                # Unwrap & wrap positions
                box = freud.box.Box(*frame.configuration.box)
                box_cubic = freud.box.Box(Lx=frame.configuration.box[0],
                                          Ly=frame.configuration.box[1],
                                          Lz=frame.configuration.box[2])
                pos, images = frame.particles.position, frame.particles.image
                unwrapped = box.unwrap(pos, images)
                wrapped = box_cubic.wrap(unwrapped)
                positions = np.asarray(wrapped)
                system = (box_cubic, positions)

                # Bond connectivity -> vectors -> angles
                bonds = frame.bonds.group
                polymers = list(self.connected_components(bonds))
                pairs = []
                for p in polymers:
                    if len(p) > 1:
                        pairs.append([p[0], p[1]])
                    for i in range(1, len(p) - 1):
                        pairs.append([p[i - 1], p[i + 1]])
                    if len(p) > 1:
                        pairs.append([p[-2], p[-1]])
                pairs = np.array(pairs)
                vecs = box_cubic.wrap(positions[pairs[:, 0]] - positions[pairs[:, 1]])
                norms = vecs / np.linalg.norm(vecs, axis=1, keepdims=True)
                norms *= np.sign(norms[:, 2])[:, None]
                theta = np.arccos(norms[:, 2])
                phi = np.sign(norms[:, 1]) * np.arccos(
                    norms[:, 0] / np.hypot(norms[:, 0], norms[:, 1])
                )
                phi = np.nan_to_num(phi)

                # Voronoi neighbour list – build once
                voro = freud.locality.Voronoi()
                nl_orig = voro.compute(system=system).nlist       # keep untouched
                neigh = nl_orig.copy()                            # working copy
                neigh.filter(neigh.weights > 0.1)

                # Steinhardt Q4 & Q6
                q6 = freud.order.Steinhardt(l=6, wl=False, average=True, weighted=True)
                q6.compute(system=system, neighbors=neigh)
                q4 = freud.order.Steinhardt(l=4, wl=False, average=True, weighted=True)
                q4.compute(system=system, neighbors=neigh)
                q4_vals = np.array(q4.particle_order, dtype=np.float32)
                q6_vals = np.array(q6.particle_order, dtype=np.float32)

                # Initial crystalline mask: -2 and 1
                N = frame.particles.N
                crystalline = np.full(N, -2, dtype=np.int32)
                mask = (q4_vals > q_cutoff) & (q6_vals > q_cutoff)
                crystalline[mask] = 1

                # Density-based core selection
                neigh.filter(
                    (crystalline[neigh.query_point_indices] > 0) &
                    (crystalline[neigh.point_indices] > 0)
                )
                core = np.unique(neigh[:].flatten()) if neigh else np.array([])
                labels = np.full(N, -2, dtype=np.int32)
                if core.size:
                    aabb = freud.locality.AABBQuery(box_cubic, positions[core])
                    neigh2 = aabb.query(positions[core],
                                        dict(r_max=radius_dense, exclude_ii=True))
                    counts = neigh2.toNeighborList().neighbor_counts
                    density = counts / (4 / 3 * np.pi * radius_dense ** 3)
                    core_mask = density > density_threshold
                    cl = freud.cluster.Cluster()
                    query = freud.locality.AABBQuery(box_cubic, positions[core][core_mask])
                    cl.compute(query, neighbors={"r_max": cluster_cutoff})
                    labels[core[core_mask]] = cl.cluster_idx

                # Cluster growth by orientation – reuse nl_orig
                neigh2 = nl_orig
                for _ in range(5):
                    added = 0
                    theta_means = {cid: theta[labels == cid].mean()
                                   for cid in np.unique(labels[labels >= 0])}
                    phi_means = {cid: phi[labels == cid].mean()
                                 for cid in np.unique(labels[labels >= 0])}
                    for i, j in neigh2:
                        if (crystalline[j] > 0 and crystalline[i] > 0 and
                                labels[j] >= 0 and labels[i] < 0):
                            cid = labels[j]
                            if (abs(theta[i] - theta_means[cid]) < angle_cutoff and
                                    abs(phi[i] - phi_means[cid]) < angle_cutoff):
                                labels[i] = cid
                                added += 1
                    if added == 0:
                        break

                # Append modified frame with log entries
                frame.log['particles/q4'] = q4_vals
                frame.log['particles/q6'] = q6_vals
                frame.log['particles/crystalline'] = crystalline
                frame.log['particles/cluster_ids'] = labels
                out.append(frame)
                out.flush()

                # Record % crystallinity
                pct = np.sum(crystalline == 1) / N * 100
                summary.append((step, pct))

            except Exception as e:
                print(f"Error on frame idx {idx}, step {step}: {e}")
                continue


# Main
if __name__ == '__main__':
    if len(sys.argv) != 4:
        print("Usage: python run_crystallinity.py <input_quench.gsd> "
              "<output_crystal.gsd> <summary.txt>")
        sys.exit(1)

    input_gsd, output_gsd, summary_txt = sys.argv[1], sys.argv[2], sys.argv[3]

    traj = gsd.hoomd.open(input_gsd, 'r')
    out = gsd.hoomd.open(output_gsd, 'w')
    summary = []

    analyzer = CrystalAnalyzer()
    analyzer.analyze_crystallinity(traj, out, summary)

    out.close()
    try:
        traj.close()
    except Exception:
        pass

    # Write summary without temperature column
    with open(summary_txt, 'w') as f:
        f.write("# step\tcrystallinity_percent\n")
        for step, pct in summary:
            f.write(f"{step}\t{pct:.2f}\n")
