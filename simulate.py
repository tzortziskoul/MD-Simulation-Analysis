import random
import numpy as np
import math
import os, sys

import hoomd
import hoomd.md
import gsd, gsd.hoomd
from hoomd.logging import Logger

def generate_random_walk(N, step_size=0.5):
    """Generate a 3D random walk of N points with given step size."""
    dims = 3
    step_n = N - 1  # Number of steps
    vec = np.random.randn(dims, step_n)  # Random directions
    vec /= np.linalg.norm(vec, axis=0)  # Normalize to unit length
    vec *= step_size  # Scale to desired step length
    vec = vec.T  # Transpose for easier handling
    origin = np.zeros((1, dims))  # Start at (0, 0, 0)
    path = np.concatenate([origin, vec]).cumsum(0)  # Cumulative sum for the path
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
        self.r0 = job.sp['r0']
        self.A = job.sp['A']
        self.tau = job.sp['tau']

        self.init_gsd_file = job.fn('init.gsd')
        self.equi_gsd_file = job.fn('equi.gsd')
        self.period_gsd_file = job.fn('per.gsd')

        self.device = hoomd.device.GPU()
        self.sim = hoomd.Simulation(device=self.device, seed=random.randint(1, 1000))


    def initialize(self):
        """Create initial configuration and run a short minimization + relaxation."""
        # Initial Snapshot construction, pleace polymers randomly, initialize velocities, create bond list
        snapshot = hoomd.Snapshot()

        snapshot.particles.N = self.N_total
        snapshot.particles.types = ['A']
        num_bonds = self.N_polymer * (self.M_polymer - 1)
        snapshot.bonds.N = num_bonds
        snapshot.bonds.types = ['b']
        if snapshot.communicator.rank == 0:
            snapshot.particles.image[:] = np.zeros((snapshot.particles.N, 3), dtype=int)
        snapshot.configuration.box = [self.L, self.L, self.L, 0, 0, 0]

        # Random initial positions/velocities
        snapshot.particles.position[:] = np.random.uniform(-self.L/2., self.L/2., (self.N_total, 3))
        snapshot.particles.velocity[:] = np.random.normal(0, np.sqrt(self.kT), (self.N_total, 3))
        snapshot.particles.velocity[:] -= np.average(snapshot.particles.velocity, axis=0)

        # Place polymers via random walks (ensuring no PBC wrapping is needed)
        pol_pos_list = []
        if self.M_polymer > 50:
            margin = self.M_polymer * 0.5 # Ensure space for the polymer inside box
        else:
            margin = self.M_polymer * 0.8

        for i in range(self.N_polymer):
            u = generate_random_walk(self.M_polymer)

            # Randomly position polymer **safely inside box** to avoid crossing boundaries
            offset = np.random.uniform(-self.L/2. + margin, self.L/2. - margin, 3)
            u += offset  # Shift polymer starting point

            pol_pos_list.append(u)

        pol_pos = np.asarray(pol_pos_list).reshape(-1, 3)
        snapshot.particles.position[:len(pol_pos)] = pol_pos
        snapshot.wrap()
        # Construct the bond list
        bonds = []
        for i in range(self.N_polymer):
            for j in range(self.M_polymer - 1):
                k = i * self.M_polymer + j
                bonds.append([k, k+1])
        bonds = np.array(bonds, dtype=np.int32)
        snapshot.bonds.group[:] = bonds

        # Set the simulation's initial state
        self.sim.create_state_from_snapshot(snapshot)

        # Define potential & minimize energy
        nl = hoomd.md.nlist.Cell(buffer=0.4, exclusions=[])
        dpdc = hoomd.md.pair.DPDConservative(default_r_cut=1.0, nlist=nl)
        dpdc.params[('A','A')] = {'A': self.A}

        harmonic = hoomd.md.bond.Harmonic()
        harmonic.params['b'] = {'k': self.kappa, 'r0': self.r0}

        # Minimizer
        fire = hoomd.md.minimize.FIRE(
            dt=0.002,
            force_tol=1e-6,
            angmom_tol=1e-6,
            energy_tol=1e-7
        )
        fire.methods.append(hoomd.md.methods.ConstantVolume(hoomd.filter.All()))
        self.sim.operations.integrator = fire

        # Writers: GSD + Table
        thermodynamic_properties = hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All())
        self.sim.operations.computes.append(thermodynamic_properties)

        logger_table = Logger(categories=['scalar', 'string'])
        logger_table.add(self.sim, quantities=['timestep', 'tps', 'walltime'])
        logger_table.add(thermodynamic_properties, quantities=[
            'kinetic_temperature',
            'kinetic_energy',
            'potential_energy',
            'pressure',
            'volume'
        ])

        output_file = open(self.job.fn("log.txt"), "a")
        table = hoomd.write.Table(
            trigger=hoomd.trigger.Periodic(5_000),
            logger=logger_table,
            output=output_file,
            header_sep='.',
            delimiter=' ',
            pretty=True
        )
        self.sim.operations.writers.append(table)

        # GSD writer that appends frames (after minimization) to init.gsd
        gsd_writer = hoomd.write.GSD(
            filename=self.init_gsd_file,
            trigger=hoomd.trigger.Periodic(int(5e3)),
            mode='ab',
            filter=hoomd.filter.All(),
            dynamic=['property', 'attribute', 'momentum', 'particles/image']
        )
        self.sim.operations.writers.append(gsd_writer)

        # Run the minimization + short relaxation
        self.sim.run(10000)
        mttk = hoomd.md.methods.thermostats.MTTK(kT=self.kT, tau = self.tau)
        nvt = hoomd.md.methods.ConstantVolume(
            filter=hoomd.filter.All(), thermostat=mttk)

        # MTTK thermostat

        integrator = hoomd.md.Integrator(
            dt=0.01,
            methods=[nvt],
            forces=[dpdc, harmonic]
        )
        self.sim.operations.integrator = integrator

        for i in range(99):
            self.sim.run(1e4)
            writer = hoomd.write.GSD(
                trigger=hoomd.trigger.Periodic(int(5e3)),
                filename = self.equi_gsd_file,
                mode='wb',
                filter=hoomd.filter.All(),
                dynamic=['property','attribute','momentum','particles/image']
            )
            writer.write(self.sim.state, self.equi_gsd_file)
            del writer
            self.job.doc['init_step'] = self.sim.timestep




    def equilibrate(self):
        """Load from the last state (init or equi) and run a long simulation, logging data."""
        # Pick up from existing equi.gsd (if it exists) or from init.gsd
        restart_file = self.equi_gsd_file if os.path.exists(self.equi_gsd_file) else self.init_gsd_file
        self.sim.create_state_from_gsd(filename=restart_file)

        # Define forces again
        nl = hoomd.md.nlist.Tree(buffer=0.4, exclusions=[])
        dpdc = hoomd.md.pair.DPDConservative(default_r_cut=1.0, nlist=nl)
        dpdc.params[('A','A')] = {'A': self.A}

        harmonic = hoomd.md.bond.Harmonic()
        harmonic.params['b'] = {'k': self.kappa, 'r0': self.r0}

        mttk = hoomd.md.methods.thermostats.MTTK(kT = self.kT , tau = self.tau)
        nvt = hoomd.md.methods.ConstantVolume(
            filter=hoomd.filter.All(), thermostat=mttk)
        integrator = hoomd.md.Integrator(
            dt=0.01,
            methods=[nvt],
            forces=[dpdc, harmonic]
        )

        self.sim.operations.integrator = integrator

        #Table logger
        thermodynamic_properties = hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All())
        self.sim.operations.computes.append(thermodynamic_properties)

        logger_table = Logger(categories=['scalar','string'])
        logger_table.add(self.sim, quantities=['timestep', 'tps', 'walltime'])
        logger_table.add(thermodynamic_properties, quantities=[
            'kinetic_temperature',
            'kinetic_energy',
            'potential_energy',
            'pressure',
            'volume'
        ])

        output_file = open(self.job.fn("log.txt"), "a")
        table = hoomd.write.Table(
            trigger=hoomd.trigger.Periodic(5_000),
            logger=logger_table,
            output=output_file,
            header_sep='.',
            delimiter=' ',
            pretty=True
        )
        self.sim.operations.writers.append(table)

        gsd_periodic_writer = hoomd.write.GSD(
            filename=self.period_gsd_file,
            trigger=hoomd.trigger.Periodic(int(2e4)),
            mode='ab',
            filter=hoomd.filter.All(),
            dynamic=['property', 'attribute', 'momentum', 'particles/image']
        )

        self.sim.operations.writers.append(gsd_periodic_writer)

        for i in range(5000):
            self.sim.run(1e4)
            writer = hoomd.write.GSD(
                trigger=hoomd.trigger.Periodic(20_000),  # required even if we only call write() manually
                filename = self.equi_gsd_file,
                filter=hoomd.filter.All(),
                dynamic=['property', 'attribute', 'momentum', 'particles/image'],
                mode='wb'  # Overwrites the file with the current snapshot.
            )
            writer.write(self.sim.state, self.equi_gsd_file)
            del writer
            self.job.doc['equil_step'] = self.sim.timestep


    def equilibrate_further(self):
        """Load from the last state (init or equi) and run a long simulation, logging data."""
        # Pick up from existing equi.gsd (if it exists) or from init.gsd
        restart_file = self.equi_gsd_file if os.path.exists(self.equi_gsd_file) else self.period_gsd_file
        self.sim.create_state_from_gsd(filename=restart_file)

        # Define forces again
        nl = hoomd.md.nlist.Tree(buffer=0.4, exclusions=[])
        dpdc = hoomd.md.pair.DPDConservative(default_r_cut=1.0, nlist=nl)
        dpdc.params[('A','A')] = {'A': self.A}

        harmonic = hoomd.md.bond.Harmonic()
        harmonic.params['b'] = {'k': self.kappa, 'r0': self.r0}

        mttk = hoomd.md.methods.thermostats.MTTK(kT = self.kT , tau = self.tau)
        nvt = hoomd.md.methods.ConstantVolume(
            filter=hoomd.filter.All(), thermostat=mttk)
        integrator = hoomd.md.Integrator(
            dt=0.01,
            methods=[nvt],
            forces=[dpdc, harmonic]
        )

        self.sim.operations.integrator = integrator

        #Table logger
        thermodynamic_properties = hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All())
        self.sim.operations.computes.append(thermodynamic_properties)

        logger_table = Logger(categories=['scalar','string'])
        logger_table.add(self.sim, quantities=['timestep', 'tps', 'walltime'])
        logger_table.add(thermodynamic_properties, quantities=[
            'kinetic_temperature',
            'kinetic_energy',
            'potential_energy',
            'pressure',
            'volume'
        ])

        output_file = open(self.job.fn("log.txt"), "a")
        table = hoomd.write.Table(
            trigger=hoomd.trigger.Periodic(5_000),
            logger=logger_table,
            output=output_file,
            header_sep='.',
            delimiter=' ',
            pretty=True
        )
        self.sim.operations.writers.append(table)

        gsd_periodic_writer = hoomd.write.GSD(
            filename=self.period_gsd_file,
            trigger=hoomd.trigger.Periodic(int(2e4)),
            mode='ab',
            filter=hoomd.filter.All(),
            dynamic=['property', 'attribute', 'momentum', 'particles/image']
        )

        self.sim.operations.writers.append(gsd_periodic_writer)

        for i in range(2000):
            self.sim.run(1e4)
            writer = hoomd.write.GSD(
                trigger=hoomd.trigger.Periodic(20_000),  # required even if we only call write() manually
                filename = self.equi_gsd_file,
                filter=hoomd.filter.All(),
                dynamic=['property', 'attribute', 'momentum', 'particles/image'],
                mode='wb'  # Overwrites the file with the current snapshot.
            )
            writer.write(self.sim.state, self.equi_gsd_file)
            del writer
            self.job.doc['equil_step'] = self.sim.timestep
