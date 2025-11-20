import random
import numpy as np
import math
import os, sys
import hoomd
import hoomd.md
import gsd, gsd.hoomd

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
    def __init__(self, job):
        self.job = job
        self.kT = job.sp['temperature']
        self.rho = job.sp['density']
        self.L = job.sp['box_length']
        self.N_total = job.sp['N_total']
        self.M_polymer = job.sp['M_polymer']
        self.N_polymer = job.sp['N_polymer']
        self.kappa = job.sp['bond_coeff']
        self.gamma = job.sp['gamma']
        self.r0 = job.sp['r0']
        self.A = job.sp['A']
        self.tau = job.sp['tau']
        self.init_gsd_file = job.fn('init.gsd')
        self.equi_gsd_file = job.fn('equi.gsd')
        self.period_gsd_file = job.fn('per.gsd')

        self.device = hoomd.device.GPU()
        self.sim = hoomd.Simulation(device=self.device, seed=random.randint(1, 1000))

    def initialize(self):
        snapshot = hoomd.Snapshot()

        snapshot.particles.N = self.N_total
        snapshot.particles.types = ['A']
        num_bonds = self.N_polymer * (self.M_polymer - 1)
        snapshot.bonds.N = num_bonds
        snapshot.bonds.types = ['b']

        snapshot.configuration.box = [self.L, self.L, self.L, 0, 0, 0]

        snapshot.particles.position[:] = np.random.uniform(-self.L/2., self.L/2., (self.N_total, 3))
        snapshot.particles.velocity[:] = np.random.normal(0, np.sqrt(self.kT), (self.N_total, 3))
        snapshot.particles.velocity[:] -= np.average(snapshot.particles.velocity, axis=0)

        # Place polymers via random walks and apply periodic wrapping.
        pol_pos_list = []
        for i in range(self.N_polymer):
            u = generate_random_walk(self.M_polymer)
            offset = np.random.uniform(-self.L/3., self.L/3., 3)
            pol_pos_list.append(u + offset)
        pol_pos = np.asarray(pol_pos_list).reshape(-1, 3)
        pol_pos = wrap_pbc(pol_pos, np.array([self.L, self.L, self.L]))
        snapshot.particles.position[:len(pol_pos)] = pol_pos

        bonds = []
        for i in range(self.N_polymer):
            for j in range(self.M_polymer - 1):
                k = i * self.M_polymer + j
                bonds.append([k, k+1])
        bonds = np.array(bonds, dtype=np.int32)
        snapshot.bonds.group[:] = bonds

        # Set the simulation state from the snapshot.
        self.sim.create_state_from_snapshot(snapshot)

        # Set up neighbor list, pair potential, and bond potential.
        nl = hoomd.md.nlist.Tree(buffer = 0.4)
        dpdc = hoomd.md.pair.DPDConservative(default_r_cut=1.0, nlist=nl)
        dpdc.params[('A','A')] = {'A': self.A}

        harmonic = hoomd.md.bond.Harmonic()
        harmonic.params['b'] = {'k': self.kappa, 'r0': self.r0}

        # Energy minimization using the FIRE method.
        fire = hoomd.md.minimize.FIRE(
            dt=0.002,
            force_tol=1e-6,
            angmom_tol=1e-6,
            energy_tol=1e-7
        )
        fire.methods.append(hoomd.md.methods.ConstantVolume(hoomd.filter.All()))
        self.sim.operations.integrator = fire

        gsd_writer = hoomd.write.GSD(
        filename=self.init_gsd_file,
        trigger=hoomd.trigger.Periodic(int(5e3)),
        mode='ab',
        filter=hoomd.filter.All(),
        dynamic=['property', 'attribute', 'momentum']
        )
        
        self.sim.operations.writers.append(gsd_writer)

        thermodynamic_properties = hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All())
        self.sim.operations.computes.append(thermodynamic_properties)

        logger = hoomd.logging.Logger(categories=['scalar','string'])
        logger.add(self.sim, quantities=['timestep', 'tps', 'walltime'])
        logger.add(thermodynamic_properties, quantities=['kinetic_temperature',
                               'kinetic_energy',
                               'potential_energy',
                               'pressure',
                               'volume'])
        
        output_file = open(self.job.fn("log.txt"), "a")

        table = hoomd.write.Table(
            trigger=hoomd.trigger.Periodic(5000),
            logger=logger,
            output=output_file,  
            header_sep='.',
            delimiter=' ',
            pretty=True
        )

        self.sim.operations.writers.append(table)

        self.sim.run(10000)
        
        langevin = hoomd.md.methods.Langevin(
            filter=hoomd.filter.All(),
            kT=1.5)
    
        integrator = hoomd.md.Integrator(
            dt=0.02,
            methods=[langevin],
            forces=[dpdc, harmonic]
        )
        self.sim.operations.integrator = integrator

        self.sim.run(490000)
        self.job.doc['init_step'] = self.sim.timestep

    def equilibrate(self):
        restart_file = self.equi_gsd_file if os.path.exists(self.equi_gsd_file) else self.init_gsd_file
        self.sim.create_state_from_gsd(filename=restart_file)

        nl = hoomd.md.nlist.Tree(buffer = 0.4)
        dpdc = hoomd.md.pair.DPDConservative(default_r_cut=1.0, nlist=nl)
        dpdc.params[('A','A')] = {'A': self.A}

        harmonic = hoomd.md.bond.Harmonic()
        harmonic.params['b'] = {'k': self.kappa, 'r0': self.r0}

        seed = random.randint(1, 1000)
        langevin = hoomd.md.methods.Langevin(
            filter=hoomd.filter.All(),
            kT=1.5)
        integrator = hoomd.md.Integrator(
            dt=0.02,
            methods=[langevin],
            forces=[dpdc, harmonic]
        )
        self.sim.operations.integrator = integrator

        thermodynamic_properties = hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All())
        self.sim.operations.computes.append(thermodynamic_properties)

        logger = hoomd.logging.Logger(categories=['scalar','string'])
        logger.add(self.sim, quantities=['timestep', 'tps', 'walltime'])
        logger.add(thermodynamic_properties, quantities=['kinetic_temperature',
                               'kinetic_energy',
                               'potential_energy',
                               'pressure',
                               'volume'])
        
        output_file = open(self.job.fn("log.txt"), "a")

        table = hoomd.write.Table(
            trigger=hoomd.trigger.Periodic(5000),
            logger=logger,
            output=output_file,
            header_sep='.',
            delimiter=' ',
            pretty=True
        )

        self.sim.operations.writers.append(table)
        gsd_restart_writer = hoomd.write.GSD(filename=self.equi_gsd_file,
                                              trigger=hoomd.trigger.Periodic(int(1e4)),
                                              mode='wb',
                                              filter=hoomd.filter.All())
        gsd_periodic_writer = hoomd.write.GSD(filename=self.period_gsd_file,
                                               trigger=hoomd.trigger.Periodic(int(1e4)),
                                               mode='ab',
                                               filter=hoomd.filter.All())
        self.sim.operations.writers.append(gsd_restart_writer)
        self.sim.operations.writers.append(gsd_periodic_writer)


        for i in range(1000):
            self.sim.run(1e5)
            self.job.doc['equil_step'] = self.sim.timestep
