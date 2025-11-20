#!/usr/bin/env python3
"""
calc_sq_2d_avg_gsd.py

Reads a GSD file, computes the 3D structure factor S(q) via GPU-accelerated 
direct Fourier summation using one of two methods, then groups the results 
to produce 2D averaged data. Time-averages over multiple frames if more than one 
GSD file is specified (delimited by ':' in the --infile option).

Usage:
  python calc_sq_2d_avg_gsd.py --infile my_trajectory.gsd --frame -1 --n_max 24 \
                               --method 1 --outfile avg_Sq_3D.dat

Author: Adapted from a script by Qinyu (adapted by pkawak), modified to read GSD.
"""

import sys
import os
import json
import numpy as np
from numba import cuda, njit, float64
from timeit import default_timer as timer
import math
import gsd.hoomd
import pandas as pd
import argparse

# Default parameters
n_max  = 24   # maximum q index (max q ~ n_max*pi/L)
filt   = 0    # filtering flag (requires appropriate field in GSD)
method = 1    # 1: direct summation, 2: pairwise (Pan2014 method)
desired_ids = [""]  # for filtering if needed (requires modification if using GSD)

def parse_args():
    parser = argparse.ArgumentParser(description="Compute 3D S(q) via direct summation (GPU) from GSD, then average to 2D slices.")
    parser.add_argument("--infile", type=str, required=True,
                        help="Input GSD file (or multiple files delimited by ':').")
    parser.add_argument("--frame", type=int, default=-1,
                        help="Which frame to read from GSD (default: last).")
    parser.add_argument("--n_max", type=int, default=n_max,
                        help="Maximum q index (max q ~ n_max*pi/L).")
    parser.add_argument("--method", type=int, choices=[1,2], default=1,
                        help="Method for computing S(q): 1 (direct summation) or 2 (pairwise, Pan2014).")
    parser.add_argument("--outfile", type=str, default='avg_Sq_3D.dat',
                        help="Output text file to save averaged 3D structure factor data.")
    return parser.parse_args()

args = parse_args()
n_max = args.n_max
method = args.method

# Read simulation parameters from the first GSD file
with gsd.hoomd.open(name=args.infile.split(':')[0], mode='r') as f:
    snap = f[args.frame]
positions = snap.particles.position
box_data  = snap.configuration.box   # [Lx, Ly, Lz, xy, xz, yz]
N = positions.shape[0]

Lx, Ly, Lz, xy, xz, yz = box_data
if abs(xy) > 1e-8 or abs(xz) > 1e-8 or abs(yz) > 1e-8:
    print("Warning: Non-orthorhombic (tilted) box detected. This script does not handle tilt.")

# For example purposes, assume the system is monodisperse (one type of particle)
Npo = N

# Initiate the wave vector grid
sizex = sizey = sizez = 2 * n_max + 1
q_base = np.arange(-n_max, n_max + 1)
qx = 2 * np.pi / Lx * q_base
qy = 2 * np.pi / Ly * q_base
qz = 2 * np.pi / Lz * q_base

# Create full 3D grid of q vectors
Qx, Qy, Qz = np.meshgrid(qx, qy, qz, indexing='ij')
Qx = np.reshape(Qx, sizex * sizey * sizez)
Qy = np.reshape(Qy, sizex * sizey * sizez)
Qz = np.reshape(Qz, sizex * sizey * sizez)
Q = np.vstack((Qx, Qy, Qz)).T
q = np.ascontiguousarray(Q)  # For GPU efficiency
num_q = np.shape(q)[0]

# -----------------------------
# Calculation functions
# -----------------------------

@njit
def calc_single_Sq(q_xyz, R, Np_A):
    """
    Method 1: Direct summation for single q.
    """
    sine = 0.0
    cosine = 0.0
    for k in range(Np_A):
        x = R[k, 0]
        y = R[k, 1]
        z = R[k, 2]
        dot_product = q_xyz[0]*x + q_xyz[1]*y + q_xyz[2]*z
        sine += math.sin(dot_product)
        cosine += math.cos(dot_product)
    return cosine**2 + sine**2

@njit
def calc_single_Sq_Pan2014(q_xyz, R, Np_A, lx, ly, lz):
    """
    Method 2: Pairwise summation (Pan et al., 2014) for single q.
    """
    cosine = 0.0
    for k in range(Np_A):
        xk = R[k, 0]
        yk = R[k, 1]
        zk = R[k, 2]
        for j in range(k+1, Np_A):
            xj = R[j, 0]
            yj = R[j, 1]
            zj = R[j, 2]
            dx = xk - xj
            dy = yk - yj
            dz = zk - zj
            # Apply periodic boundary conditions
            if abs(dx) > lx/2.0:
                dx -= math.copysign(lx, dx)
            if abs(dy) > ly/2.0:
                dy -= math.copysign(ly, dy)
            if abs(dz) > lz/2.0:
                dz -= math.copysign(lz, dz)
            dot_product = q_xyz[0]*dx + q_xyz[1]*dy + q_xyz[2]*dz
            cosine += 2.0 * math.cos(dot_product)
    return cosine

@cuda.jit
def calc_Sq(S_q, q, R, Np_A, num_q, lx, ly, lz):
    """
    CUDA kernel: each thread computes S(q) for one q vector.
    """
    idx = cuda.threadIdx.x + cuda.blockIdx.x * cuda.blockDim.x
    if idx >= num_q:
        return
    q_xyz = q[idx]
    if method == 1:
        uq = calc_single_Sq(q_xyz, R, Np_A)
        S_q[idx] = uq / Np_A
    elif method == 2:
        uq = calc_single_Sq_Pan2014(q_xyz, R, Np_A, lx, ly, lz)
        S_q[idx] = uq / Np_A + 1.0

# -----------------------------
# Loop over frames/files and average
# -----------------------------

tpb = 512
bpg = int(np.ceil(num_q / tpb))
Sq_sum = np.zeros(num_q)
start = timer()
Np_A = Npo  # For GSD, use total number of particles

# Split infile by ':' if multiple files are provided
file_list = args.infile.split(':')
num_files = len(file_list)

for fname in file_list:
    with gsd.hoomd.open(name=fname, mode='r') as f:
        snap = f[args.frame]  # use the specified frame from each file
    R = snap.particles.position  # positions from GSD
    # If filtering is needed, you'll need to extract the proper field from the snapshot.
    # For now, we assume no filtering (filt == 0)
    
    # Transfer data to GPU and compute S(q)
    S_q = np.zeros(num_q, dtype=np.float64)
    dS_q = cuda.to_device(S_q)
    d_q = cuda.to_device(q)
    d_R = cuda.to_device(R)
    calc_Sq[bpg, tpb](dS_q, d_q, d_R, R.shape[0], num_q, Lx, Ly, Lz)
    S_q = dS_q.copy_to_host()
    Sq_sum += S_q

elapsed = (timer() - start) / 60.0
print("Total time elapsed: ", elapsed, " minutes")
Sq_ave = Sq_sum / num_files  # average over frames/files

# -----------------------------
# Post-processing: Group into 2D averages
# -----------------------------
df = pd.DataFrame({'qx': q[:,0],
                   'qy': q[:,1],
                   'qz': q[:,2],
                   'Sq': Sq_ave})
z_avg = df.groupby(['qx', 'qy']).mean().reset_index()
y_avg = df.groupby(['qx', 'qz']).mean().reset_index()
x_avg = df.groupby(['qy', 'qz']).mean().reset_index()

# Save outputs; you can choose one grouping depending on your needs.
# Here we save all three groupings.
z_avg.to_csv("gsd_" + args.outfile + ".x1.y1.z.dat", sep=' ', header=False, index=False)
y_avg.to_csv("gsd_" + args.outfile + ".x1.y.z1.dat", sep=' ', header=False, index=False)
x_avg.to_csv("gsd_" + args.outfile + ".x.y1.z1.dat", sep=' ', header=False, index=False)
print("Done! 3D S(q) averaged data saved to files.")
