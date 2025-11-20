import numpy as np
import math
import os, sys
import hoomd
from hoomd import data, md
import azplugins
import gsd, gsd.hoomd
import random

def wrap_pbc(x, box):
    delta = np.where(x > 0.5 * box, x - box, x)
    delta = np.where(delta < -0.5 * box, box + delta, delta)
    return delta

def generate_random_walk(N):
    dims = 3
    step_n = N - 1
    vec = np.random.randn(dims, step_n)
    vec /= np.linalg.norm(vec, axis=0)
    vec = vec.T
    origin = np.zeros((1, dims))
    path = np.concatenate([origin, vec]).cumsum(0)
    return path

class Simulator():
    def __init__(self):
        # Set simulation parameters directly
        self.kT = 1.5             # Temperature
        self.rho = 3            # Density
        self.L = 30.0             # Box length
        self.N_total = 81000       # Total number of particles
        self.M_polymer = 30       # Polymer chain length (number of monomers per chain)
        self.N_polymer = 2700       # Number of polymer chains
        self.kappa = 150.0        # Bond coefficient
        self.gamma = 0          # Gamma (if used)
        self.Wi = 0             # Wi (if used)
        self.r0 = 0.2            # Equilibrium bond length
        self.A = 150             # Amplitude for DPD interactions
        self.tau = 1            # Integration time constant

        # Output file names for GSD files
        self.init_gsd_file = f"init_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd"
        self.shear_gsd_file = f"shear_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd"
        self.equi_gsd_file = f"equi_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd"
        self.period_gsd_file = f"per_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd"

    def initialize(self):
        # Initialize HOOMD in GPU mode (change to CPU if desired)
        hoomd.context.initialize("--notice-level=2 --mode=gpu")
        sim = hoomd.context.SimulationContext()

        # Create a snapshot of the system
        snapshot = hoomd.data.make_snapshot(N=self.N_total,
                                            particle_types=['A'],
                                            bond_types=['b'],
                                            box=hoomd.data.boxdim(L=self.L))
        pos_pol = []
        n = 0
        while n < self.N_polymer:
            d = generate_random_walk(self.M_polymer)
            d = d + np.random.uniform(-self.L/4., self.L/4., 3)
            # Accept chain only if it is within a central region
            if np.any(d > 0.25 * self.L) or np.any(d < -0.25 * self.L):
                continue
            else:
                pos_pol.append(d)
                n += 1
        pos_pol = np.asarray(pos_pol).flatten().reshape(-1, 3)
        snapshot.particles.position[:len(pos_pol)] = pos_pol
        snapshot.particles.velocity[:] = np.random.normal(0, np.sqrt(self.kT), (self.N_total, 3))
        snapshot.particles.velocity[:] -= np.average(snapshot.particles.velocity, axis=0)

        # Set up bonds connecting monomers in each polymer chain
        bonds = []
        for i in range(self.N_polymer):
            for j in range(self.M_polymer - 1):
                k = i * self.M_polymer + j
                bonds.append([k, k + 1])
        bonds = np.asarray(bonds).reshape(-1, 2)
        snapshot.bonds.resize(len(bonds))
        snapshot.bonds.group[:] = bonds

        system = hoomd.init.read_snapshot(snapshot)

        # Set up pair interactions using DPD conservative force
        nl = hoomd.md.nlist.tree()
        nl.reset_exclusions(exclusions=[])
        dpdc = hoomd.md.pair.dpd_conservative(r_cut=1.0, nlist=nl)
        dpdc.pair_coeff.set('A', 'A', A=self.A)

        # Set up harmonic bonds
        bond = hoomd.md.bond.harmonic()
        bond.bond_coeff.set('b', k=self.kappa, r0=self.r0)

        # Perform FIRE minimization followed by NVT integration
        hoomd.md.integrate.mode_minimize_fire(dt=0.002)
        nvt = hoomd.md.integrate.nvt(group=hoomd.group.all(), kT=self.kT, tau=self.tau)

        # Dump initial configuration to a GSD file
        gsd_dump = hoomd.dump.gsd(filename=self.init_gsd_file, overwrite=True, truncate=False,
                                    dynamic=['property', 'attribute', 'momentum'],
                                    period=5000, group=hoomd.group.all(), phase=0)
        hoomd.run(1000)
        gsd_dump.write_restart()
        nvt.disable()

        # Switch to standard integration mode for production run
        hoomd.md.integrate.mode_standard(dt=0.02)
        seed = random.randint(1, 1000)

        # Set up SLLOD Langevin dynamics for flow (using zero shear rate for testing)
        sllod = azplugins.flow.sllod_langevin(group=hoomd.group.all(), kT=self.kT,
                                              seed=seed, dscale=self.tau, shear_rate=0)
        hoomd.run(49000)
        gsd_dump.write_restart()
        print("Simulation complete at step:", hoomd.get_step())

if __name__ == "__main__":
    sim = Simulator()
    sim.initialize()
