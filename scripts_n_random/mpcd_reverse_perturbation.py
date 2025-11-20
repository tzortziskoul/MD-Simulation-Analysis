"""
Script Name: mpcd_reverse_perturbation.py

Description:
    This script runs a production molecular dynamics + MPCD simulation for a polymer system and the built-in reverse perturbation (RNEMD) method to measure shear viscosity.

Usage (example):
    python mpcd_post_equilibration.py --num_monomers 50 --num_polymers 5 --replica 1
"""

import os
import argparse
import hoomd
import hoomd.md
import hoomd.mpcd
import gsd.hoomd
import numpy as np
import time

def add_mpcd(snapshot, density, kT, geometry="Bulk", geometry_args=None):

    Lx = snapshot.configuration.box[0]
    Ly = snapshot.configuration.box[1]
    Lz = snapshot.configuration.box[2]

    volume = Lx * Ly * Lz
    Nmpcd = int(np.round(volume * density))

    # Random positions
    coords_x = np.random.uniform(-Lx / 2., +Lx / 2., size=Nmpcd)
    coords_y = np.random.uniform(-Ly / 2., +Ly / 2., size=Nmpcd)
    coords_z = np.random.uniform(-Lz / 2., +Lz / 2., size=Nmpcd)
    all_coords = np.vstack((coords_x, coords_y, coords_z)).T

    selected_coords = all_coords

    # Initialize velocities
    N = len(selected_coords)
    vel = np.random.normal(0.0, np.sqrt(kT), size=(N, 3))
    vel -= np.mean(vel, axis=0)  # remove net drift

    # Store data in snapshot
    snapshot.mpcd.types = ['S', 'W']
    snapshot.mpcd.N = N
    snapshot.mpcd.position[:] = selected_coords
    snapshot.mpcd.velocity[:] = vel

    return snapshot

dt = 0.005

class PrintStatus(hoomd.custom.Action):
    def __init__(self):
        self.last_time = time.time()
        self.last_timestep = None

    def act(self, timestep):
        # Compute simulation time as timestep * dt
        sim_time = timestep * dt
        now = time.time()
        if self.last_timestep is None:
            tps = None
        else:
            dt_real = now - self.last_time
            dt_steps = timestep - self.last_timestep
            tps = dt_steps / dt_real if dt_real > 0 else 0
        out_str = f"Timestep: {timestep}, Simulation Time: {sim_time:.3f}"
        if tps is not None:
            out_str += f", TPS: {tps:.1f}"
        print(out_str)
        self.last_time = now
        self.last_timestep = timestep

# === Argument Parsing ===
parser = argparse.ArgumentParser(description="Run production simulation for polymer-MPCD system with RNEMD.")
parser.add_argument("--num_monomers", type=int, required=True, help="Number of monomers per polymer.")
parser.add_argument("--num_polymers", type=int, required=True, help="Number of polymers.")
parser.add_argument("--replica", type=int, required=True, help="the replica ID, i.e. which run this is.")
args = parser.parse_args()

num_monomers = args.num_monomers
num_polymers = args.num_polymers
replica = args.replica

# === Simulation Box and Physical Parameters ===
Lx, Ly, Lz = 60, 60, 60      # Box
density = 50                 # MPCD solvent density (particles per unit volume)
kT = 1.0
geometry = "Bulk"
geometry_args = {}

# === Directory Setup ===
input_dir = f"{num_monomers}mers_replica_{replica}"
output_dir = input_dir
os.makedirs(output_dir, exist_ok=True)

# Construct file paths
initial_gsd_file = os.path.join(
    input_dir,
    f"bulk_mpcd_{num_monomers}mers_{num_polymers}_polymers_"
    f"Lx_{Lx}_Ly_{Ly}_Lz_{Lz}_initialization_replica_{replica}.gsd"
)

output_gsd_file = os.path.join(
    output_dir,
    f"bulk_mpcd_{num_monomers}mers_{num_polymers}_polymers_"
    f"Lx_{Lx}_Ly_{Ly}_Lz_{Lz}_simulation_replica_{replica}.gsd"
)

# Check for existence of the initialization file
if not os.path.exists(initial_gsd_file):
    raise FileNotFoundError(f"Initial configuration file not found: {initial_gsd_file}")

# === Simulation Setup ===
device = hoomd.device.GPU() 
device.notice_level = 1
seed = np.random.randint(1, 100000)
simulation = hoomd.Simulation(device=device, seed=seed)
simulation.create_state_from_gsd(filename=initial_gsd_file)

snapshot = simulation.state.get_snapshot()
if snapshot.communicator.rank == 0:
    snapshot = add_mpcd(snapshot, density=density, kT=kT, geometry=geometry, geometry_args=geometry_args)
    com_velocity = np.mean(snapshot.particles.velocity, axis=0)
    snapshot.particles.velocity[:] -= com_velocity

simulation.state.set_snapshot(snapshot)

# === MPCD Integrator Setup ===
mpcd_stream = hoomd.mpcd.stream.Bulk(period=20)
mpcd_collide = hoomd.mpcd.collide.StochasticRotationDynamics(
    period=20,
    angle=130,
    kT=kT,
    embedded_particles=hoomd.filter.All()
)

solute_method = hoomd.md.methods.ConstantVolume(filter=mpcd_collide.embedded_particles)

mpcd_integrator = hoomd.mpcd.Integrator(
    dt=0.005,
    methods=[solute_method],
    streaming_method=mpcd_stream,
    collision_method=mpcd_collide,
    mpcd_particle_sorter=hoomd.mpcd.tune.ParticleSorter(trigger=hoomd.trigger.Periodic(400))
)

polymer_nlist = hoomd.md.nlist.Tree(buffer=0.4)

polymer_lj = hoomd.md.pair.LJ(nlist=polymer_nlist)
polymer_lj.params[('A', 'A')] = dict(epsilon=1.0, sigma=1.0)
polymer_lj.r_cut[('A', 'A')] = 2 ** (1/6.)

polymer_fenewca = hoomd.md.bond.FENEWCA()
polymer_fenewca.params['A'] = dict(k=30.0, r0=1.5, epsilon=1.0, sigma=1.0, delta=0.0)

mpcd_integrator.forces.append(polymer_lj)
mpcd_integrator.forces.append(polymer_fenewca)

simulation.operations.integrator = mpcd_integrator

# share with Mike and Antonia just to check if the code is correct, must tune the parameters for the production run to make a meaningful velocity profile.
flow = hoomd.mpcd.update.ReverseNonequilibriumShearFlow(
    trigger=1, num_swaps=1_000, slab_width=1, target_momentum=2.0)
simulation.operations.updaters.append(flow)

print_updater = hoomd.update.CustomUpdater(
    action=PrintStatus(),
    trigger=hoomd.trigger.Periodic(20000)
)
simulation.operations.updaters.append(print_updater)

# === GSD Writer ===
gsd_writer = hoomd.write.GSD(
    trigger=hoomd.trigger.Periodic(20000),
    mode='wb',
    dynamic=['property', 'momentum'],
    filename=output_gsd_file
)
simulation.operations.writers.append(gsd_writer)

# === Production Run ===
num_steps = 20_000_000  
simulation.run(num_steps)

if device.communicator.rank == 0:
    print("Simulation complete.")
