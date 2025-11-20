#!/usr/bin/env python3
"""
dmsd_relaxation.py
=========================================
This script batch‑processes GSD trajectories from the *Elastic Turbulence* project
and extracts the long‑time polymer center‑of‑mass diffusivity **D** to estimate the
segmental relaxation time of DPD melts (50‑, 100‑, or 150‑mer chains).

Key steps
---------
1. **File discovery** – scans the Data directory for files matching
   ``*_<N>mers_*_simulation_*.gsd`` where ``N`` is chosen at runtime.
2. **Unwrapping & recentring** – converts fractional coordinates to
   absolute positions and removes the instantaneous system COM.
3. **MSD computation** – uses ``freud.msd.MSD(mode='window')`` to obtain
   the sliding‑window MSD of polymer COMs (``msd3``).
4. **Time‑dependent diffusivity** – estimates
   ``D(t) = (1/6) d/dt MSD_COM(t)`` via a finite difference.
5. **Ensemble averaging** – averages MSD and D across all matching
   trajectories and shades ±1 SD.
6. **Plateau extraction & relaxation time** – averages D over a
   user‑defined window (dependent on chain length) and computes
   ``tau_relax = R_g^2 / D_plateau``.

Outputs
-------
* ``msd.png`` – stacked plot: MSD_COM (top) and time‑dependent D (bottom)
  with ensemble average and SD band.
* Console line: ``<N> tau_relax D_plateau`` for quick logging.
"""

import freud
import matplotlib.pyplot as plt
import numpy as np
import gsd.hoomd
import glob

fig, ax = plt.subplots(2, 1, figsize=(6, 4))

# ------------------------------ user parameters ------------------------------
N = 150  # chain length (50, 100, or 150)
TIMESTEP = 0.02  # MD timestep (τ)
FILE_PATTERN = (
    "/Users/tzortziskoulaxizis/Desktop/Bulk_mpcd_relaxation_time/Data/" +
    f"**/*_{N}mers_*_simulation_*.gsd")
# ----------------------------------------------------------------------------

files = glob.glob(FILE_PATTERN, recursive=True)

MSD_com = []
MSD_grad = []

for file in files:
    trajectory = gsd.hoomd.open(file, "r")
    nparticles = len(trajectory[0].particles.position)
    nframes = len(trajectory)

    # ---- containers ----
    all_unwrapped_positions = []
    all_unwrapped_coms = []
    all_unwrapped_coms_particles = []
    times = []

    box = trajectory[0].configuration.box[:3]
    bonds = trajectory[0].bonds.group
    polymer_delimiters = (
        bonds[np.where((bonds[:-1, 1] - bonds[1:, 0]) != 0)[0] + 1][:, 0]
        if bonds.shape[0] >= 2 else np.array([], int)
    )
    time0 = trajectory[0].configuration.step

    # ---- unwrap & split into chains ----
    for frame in trajectory:
        unwrapped = frame.particles.position + frame.particles.image * box
        unwrapped -= unwrapped.mean(axis=0)  # remove system COM

        polys = np.split(unwrapped, polymer_delimiters) if polymer_delimiters.size else [unwrapped]
        coms = np.array([p.mean(axis=0) for p in polys])
        tiled_coms = np.repeat(coms, len(p), axis=0)

        all_unwrapped_positions.append(unwrapped)
        all_unwrapped_coms.append(coms)
        all_unwrapped_coms_particles.append(unwrapped - tiled_coms)
        times.append(frame.configuration.step - time0)

    # ---- convert lists to arrays ----
    pos_traj = np.asarray(all_unwrapped_positions)
    com_traj = np.asarray(all_unwrapped_coms)

    # ---- MSD with sliding window ----
    msd_calc = freud.msd.MSD(mode="window")
    msd_calc.compute(com_traj)
    msd_com = np.nanmean(msd_calc.particle_msd, axis=1)

    lagtimes = np.asarray(times) * TIMESTEP

    ax[0].plot(lagtimes, msd_com, c="red", alpha=0.2)
    D_t = np.gradient(msd_com, lagtimes) / 6.0
    ax[1].plot(lagtimes, D_t, c="black", alpha=0.2, ls=":")

    MSD_com.append(msd_com)
    MSD_grad.append(D_t)

# ------------------ ensemble average ------------------

avg_msd = np.mean(MSD_com, axis=0)
avg_D = np.mean(MSD_grad, axis=0)
std_D = np.std(MSD_grad, axis=0)

ax[0].plot(lagtimes, avg_msd, c="red", label="⟨MSD_COM⟩")
ax[1].plot(lagtimes, avg_D, c="red", label="⟨D(t)⟩")
ax[1].fill_between(lagtimes, avg_D - std_D, avg_D + std_D, color="red", alpha=0.2, edgecolor="none")

# ------------------ plateau & relaxation time ------------------
if N == 100:
    upper = 3e4; Rg = 7.45
elif N == 50:
    upper = 3e4; Rg = 4.83
else:  # N == 150
    upper = 1.7e4; Rg = 9.61

plateau_mask = (lagtimes > 3e3) & (lagtimes < upper)
D_plateau = np.mean(avg_D[plateau_mask])
relax_time = Rg ** 2 / D_plateau

ax[1].plot([3e3, upper], [D_plateau, D_plateau], c="black")
print(N, relax_time, D_plateau)

# ------------------ figure cosmetics ------------------
ax[0].set_xscale("log"); ax[0].set_yscale("log")
ax[0].set_ylabel("MSD$_{COM}$")
ax[0].legend()
ax[1].set_xlabel("time [τ]")
ax[1].set_ylabel("D(t)")

plt.tight_layout()
plt.savefig("msd.png")
plt.show()
