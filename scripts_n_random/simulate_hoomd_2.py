import numpy as np
import math
import os, sys
sys.path.insert(0,"/home/tk16/scratch/programs/hoomd-2.9.6/")
sys.path.insert(0,"/home/tk16/scratch/programs/azplugins-1.0/")
sys.path.insert(0,"/Users/tzortziskoulaxizis/hoomd-2.9.6/")
sys.path.insert(0,"/Users/tzortziskoulaxizis/azplugins-1.0/")
import hoomd
from hoomd import data, md
import azplugins
import gsd, gsd.hoomd
import random

def wrap_pbc(x,box):
    delta = np.where(x > 0.5 * box, x - box, x)
    delta = np.where(delta < - 0.5 * box, box + delta, delta)
    return delta

def generate_random_walk(N):
    dims = 3
    step_n = N-1
    vec = np.random.randn(dims, step_n)
    vec /= np.linalg.norm(vec, axis=0)
    vec = vec.T
    origin = np.zeros((1,dims))
    path = np.concatenate([origin, vec]).cumsum(0)
    return path

class Simulator():
    def __init__(self,job):
        self.job = job
        self.kT = job.sp['temperature']
        self.rho = job.sp['density']
        self.L = job.sp['box_length']

        self.N_total = job.sp['N_total']
        self.M_polymer = job.sp['M_polymer']
        self.N_polymer = job.sp['N_polymer']
        self.kappa = job.sp['bond_coeff']
        self.gamma = job.sp['gamma']
        self.Wi = job.sp['Wi']
        self.r0 = job.sp['r0']
        self.A = job.sp['A']
        self.tau = job.sp['tau']

        self.init_gsd_file = job.fn(f'init_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd')
        self.shear_gsd_file = job.fn(f'shear_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd')
        self.equi_gsd_file = job.fn(f'equi_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd')
        self.period_gsd_file = job.fn(f'per_B_length{self.M_polymer}_temp_{self.kT}_Wi_{self.Wi}.gsd')


    def initialize(self):

        hoomd.context.initialize("--notice-level=2 --mode=gpu")
        sim = hoomd.context.SimulationContext()
        # setup MD particles
        snapshot = hoomd.data.make_snapshot(N=self.N_total,\
                                            particle_types=['A'],
                                            bond_types=['b'],
                                            box=hoomd.data.boxdim(L=self.L))
        pos_pol = []
        n = 0
        while n<self.N_polymer:
            d = generate_random_walk(self.M_polymer)
            d = d + np.random.uniform(-self.L/4., self.L/4.,3)
            if np.any(d > 0.5 * self.L/2) or np.any(d <-0.5 * self.L/2):
                pass
            else:
                pos_pol.append(d)
                n+=1
        pos_pol = np.asarray(pos_pol).flatten().reshape(-1,3)
        snapshot.particles.position[:len(pos_pol)]  = pos_pol
        snapshot.particles.velocity[:] = np.random.normal(0, np.sqrt(self.kT), (self.N_total,3))
        snapshot.particles.velocity[:] -= np.average(snapshot.particles.velocity,axis=0)
        bonds = []
        for i in range(self.N_polymer):
            for j in range(self.M_polymer-1):
                k = i*self.M_polymer + j
                bonds.append([k, k+1])
        bonds = np.asarray(bonds).flatten().reshape(-1,2)
        snapshot.bonds.resize(len(bonds))
        snapshot.bonds.group[:]  = bonds


        system = hoomd.init.read_snapshot(snapshot)

        # pair interactions
        nl = hoomd.md.nlist.tree()
        nl.reset_exclusions(exclusions = [])
        dpdc = hoomd.md.pair.dpd_conservative(r_cut=1.0, nlist=nl)
        dpdc.pair_coeff.set('A','A', A = self.A)
        bond = hoomd.md.bond.harmonic()
        bond.bond_coeff.set('b', k=self.kappa, r0=self.r0)

        # Initialize FIRE minimization
        fire = hoomd.md.integrate.mode_minimize_fire(dt=0.002)
        nvt = hoomd.md.integrate.nvt(group=hoomd.group.all(), kT=1.5, tau=self.tau)

        gsd_restart = hoomd.dump.gsd(filename=self.init_gsd_file, overwrite=False, truncate=False, dynamic=['property', 'attribute', 'momentum'], period=5e3, group=hoomd.group.all(), phase=0)
        log = hoomd.analyze.log(self.job.fn("output.log"),quantities=['temperature_sllod_all','temperature','potential_energy','kinetic_energy'], period=5e3, overwrite=False)
        hoomd.run(1e4)
        gsd_restart.write_restart()
        nvt.disable()

        # Switch to standard mode for further integration
        hoomd.md.integrate.mode_standard(dt=0.02)
        seed = random.randint(1, 1000)
        # Setup Sllod Langevin dynamics for flow
        sllod = azplugins.flow.sllod_langevin(group=hoomd.group.all(), kT=1.5, seed=seed, dscale=self.tau, shear_rate=0)
        hoomd.run(490000)
        gsd_restart.write_restart()
        self.job.doc['init_step'] = hoomd.get_step()


    def shear(self, job):
        self.job = job
        hoomd.context.initialize("--notice-level=2 --mode=gpu")
        sim = hoomd.context.SimulationContext()
        system = hoomd.init.read_gsd(filename=self.init_gsd_file,restart=self.init_gsd_file,frame=-1)

        # pair interactions

        nl = hoomd.md.nlist.tree()
        nl.reset_exclusions(exclusions = [])
        dpdc = hoomd.md.pair.dpd_conservative(r_cut=1.0, nlist=nl)
        dpdc.pair_coeff.set('A','A', A = self.A)
        bond = hoomd.md.bond.harmonic()
        bond.bond_coeff.set('b', k=self.kappa, r0=self.r0)

        hoomd.md.integrate.mode_standard(dt=0.02)
        seed = random.randint(1, 1000)
        sllod = azplugins.flow.sllod_langevin(group=hoomd.group.all(), kT=1.5, seed=seed, dscale=self.tau, shear_rate=0)
        gsd_restart = hoomd.dump.gsd(filename=self.equi_gsd_file,truncate=True, overwrite=True,dynamic=['property','attribute','momentum'], period=5e3, group=hoomd.group.all(), phase=0)
        gsd_per_file = hoomd.dump.gsd(filename = self.shear_gsd_file,truncate=False, overwrite=False, dynamic=['attribute','momentum'],period=5e3,group=hoomd.group.all())
        log = hoomd.analyze.log(job.fn("output.log"),quantities=['temperature_sllod_all','temperature','potential_energy','kinetic_energy'], period=5e3, overwrite=False)

        for i in range(15):
            hoomd.run(1e5)
            gsd_restart.write_restart()
            self.job.doc['shear_step'] = hoomd.get_step()


    def equilibrate(self, job):
        self.job = job
        hoomd.context.initialize("--notice-level=2 --mode=gpu")
        sim = hoomd.context.SimulationContext()
        system = hoomd.init.read_gsd(filename=self.shear_gsd_file,restart=self.equi_gsd_file,frame=-1)

        # pair interactions

        nl = hoomd.md.nlist.tree()
        nl.reset_exclusions(exclusions = [])
        dpdc = hoomd.md.pair.dpd_conservative(r_cut=1.0, nlist=nl)
        dpdc.pair_coeff.set('A','A', A = self.A)
        bond = hoomd.md.bond.harmonic()
        bond.bond_coeff.set('b', k=self.kappa, r0=self.r0)

        hoomd.md.integrate.mode_standard(dt=0.02)
        seed = random.randint(1, 1000)
        sllod = azplugins.flow.sllod_langevin(group=hoomd.group.all(), kT=1.5, seed=seed, dscale=self.tau, shear_rate=0)
        gsd_restart = hoomd.dump.gsd(filename=self.equi_gsd_file,truncate=True, overwrite=True,dynamic=['property','attribute','momentum'], period=5e3, group=hoomd.group.all(), phase=0)
        gsd_per_file = hoomd.dump.gsd(filename = self.period_gsd_file,truncate=False, overwrite=False, dynamic=['attribute','momentum'],period=5e3,group=hoomd.group.all())
        log = hoomd.analyze.log(job.fn("output.log"),quantities=['temperature_sllod_all','temperature','potential_energy','kinetic_energy'], period=5e3, overwrite=False)

        for i in range(80):
            hoomd.run(1e5)
            gsd_restart.write_restart()
            self.job.doc['equil_step'] = hoomd.get_step()
