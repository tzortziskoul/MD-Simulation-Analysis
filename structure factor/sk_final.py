#!/usr/bin/env python2
from __future__ import print_function
import argparse, glob, sys, math, re, os
import numpy as np
import gsd.hoomd
import pylab as pl
from pylab import sin
from scipy.fftpack import fft, ifft
import matplotlib.pyplot as plt


def FT(r, f, density):
    K = 2.0 * pl.pi / r
    dr = r[1:] - r[:-1]
    f = f[:-1]
    r = r[:-1]
    ft = pl.zeros(len(r - 1))
    for i in range(len(r - 1)):
        k = K[i]
        ft[i] = 4 * density * np.pi * ((f - 1) * r**2 * (sin(k * r) / (k * r)) * dr).sum() + 1
    return K, ft

def norm(r, dr, dz):
    r_small = r[r <= dz]
    r_large = r[r > dz]
    dr_small = dr[r <= dz]
    dr_large = dr[r > dz]
    norm_small = 4 * dr_small * np.pi * r_small**2
    norm_large = 4 * dr_large * dz * np.pi * r_large
    return np.hstack((norm_small, norm_large))

def distance_pbc(x0, x1, dimensions):
    delta = np.abs(x1 - x0)
    delta = np.where(delta > 0.5 * dimensions, dimensions - delta, delta)
    return np.sqrt((delta**2.0).sum(axis=1))

def chunk_z(Pol, zbins):
    # Sort in z dimension
    Pol = np.vstack(Pol)
    Pol = Pol[Pol[:, 2].argsort()]
    Pol = Pol[np.logical_and(Pol[:, 2] <= max(zbins), Pol[:, 2] >= min(zbins))]
    b = np.digitize(Pol[:, 2], zbins)
    chop = np.where(b[:-1] != b[1:])[0]
    Pol = np.split(Pol, chop, axis=0)
    return Pol

def pair_corr_parallel(Pol, Box, bins, dz, n, N_frames):
    Pol = np.vstack(Pol)
    hist_all, bin_edges_all = np.histogram(0, bins)
    for index in range(len(Pol)):
        sys.stdout.write("\rCurrent dist %3d/%3d      %3d/%3d   " % (index, len(Pol), n, N_frames))
        sys.stdout.flush()
        d = distance_pbc(Pol[index], np.delete(Pol, index, axis=0), Box)
        hist, bin_edges = np.histogram(d, bins)
        hist_all += hist
        bincenters = 0.5 * (bin_edges[1:] + bin_edges[:-1])
    rho = len(Pol) / (Box[0] * Box[1] * dz)
    dr = (bins[1:] - bins[:-1]) * 0.5
    div = rho * norm(bincenters, dr, dz)
    hist_all = hist_all / (div * len(Pol))
    return bincenters, rho, hist_all

parser = argparse.ArgumentParser(description='Calculate parallel (z) S(q) as Fourier transform of g(r)')
non_opt = parser.add_argument_group('mandatory arguments')
non_opt.add_argument('-i', '--input', metavar="<gsd-file>", type=str, required=True,
                     help="Path to gsd file ")
non_opt.add_argument('-o', '--out', metavar='<file>', dest='output', required=True,
                     help='Name for the output file for saving the histogram')
parser.add_argument('-s', '--skip', metavar='<int>', dest='skip', type=int, default=0,
                     help='Number of timesteps to be skipped at the beginning or end, default=0/all')
parser.add_argument('-b', '--bin_size', metavar='<float>', dest='binsize', type=float, default=0.1,
                     help='Bin size for the resulting static structure factor, default = 0.01')
parser.add_argument('-z', '--z_layer', metavar='<float>', dest='z_layer', type=float, default=1.0,
                     help='Layer size in z-direction, default = 0.9')
parser.add_argument('-c', '--cut', metavar='<float>', dest='cut', type=float, default=10.0,
                     help='cut off value for Fourier transforming g(r), default = 10')
parser.add_argument('-L', '--limits', metavar='<float>', dest='limits', nargs=2, required=False,
                     help='Limits for layers in z-direction')

args = parser.parse_args()
input_file = args.input
output_file = args.output
skip = args.skip
binsize = args.binsize
binsize_z = args.z_layer
cut = args.cut

# Properly open the GSD file and ensure it stays open during iteration
with gsd.hoomd.open(name=input_file, mode='r') as traj:
    N_frames = len(traj)
    Box = np.array([traj[0].configuration.box[0], traj[0].configuration.box[1], traj[0].configuration.box[2]])
    if skip > 0:
        frames_to_take = np.arange(skip, N_frames, 1)
    elif skip < 0:
        frames_to_take = np.arange(N_frames + skip, N_frames, 1)
    else:
        frames_to_take = np.arange(0, N_frames, 1)

    print("Total number of frames: ", N_frames)
    print("S(q) from frames: ", frames_to_take[0], ' -- ', frames_to_take[-1])
    print("Box size: ", Box)

    rmax = min(Box[0], Box[1]) / 2.0
    num = int(rmax / binsize)  # Convert num to an integer
    K = np.linspace(binsize, rmax, num=num - 1)
    R = 2 * np.pi / K
    R = R[R < rmax]
    bins = np.sort(R)

    if not args.limits:
        zbins = np.arange(-Box[2] / 2.0, Box[2] / 2.0, binsize_z)
    else:
        limits = [float(i) for i in args.limits]
        z_num = np.abs(max(limits) - min(limits)) / binsize_z
        zbins = np.arange(min(limits), max(limits) + 0.01 * binsize_z, binsize_z)
        if len(zbins) < 2:
            print("Error: z bins is too small!", zbins)
            exit(1)

    print("Calculating S(q) in z-layers")
    print("binwidth for S(q): ", binsize)
    print("bins for S(q): ", K[0], K[1], K[2], " ... ")
    print("binwidth for z-layers: ", binsize_z)
    print("bins for g(r): ", bins[0], bins[1], bins[2], " ... ")
    print("bin edges for z-layers: ", zbins)

    for j, frame in enumerate(traj):
        if j in frames_to_take:
            pos = frame.particles.position
            Pol_chunks = chunk_z(pos, zbins)
            for l, p in enumerate(Pol_chunks):
                r = np.zeros((len(zbins) - 1, len(bins) - 1))
                density = np.zeros(len(zbins) - 1)
                gr = np.zeros((len(zbins) - 1, len(bins) - 1))
                n = np.zeros(len(zbins) - 1)
                rn, dens, grn = pair_corr_parallel(p, Box, bins, binsize_z, j, N_frames)
                n[l] += 1
                r[l] += rn
                gr[l] += grn
                density[l] += dens

                r = r / n[:, np.newaxis]
                gr = gr / n[:, np.newaxis]
                density = density / n

                head, tail = os.path.split(output_file)
                if head == '':
                    out_folder = './'
                else:
                    out_folder = head
                filename, file_extension = os.path.splitext(tail)
                if not os.path.exists(out_folder):
                    os.makedirs(out_folder)

                name = "%s/%s_frame_%03d_slice_%03d%s" % (out_folder, filename, j, l, file_extension)
                name_Sk = "%s/%s_frame_%03d_slice_%03d_%f_Sq.txt" % (out_folder, filename, j, l, cut)
                gr[l] = np.nan_to_num(gr[l])
                dens = np.ones(len(gr[l])) * np.nan_to_num(density[l])
                r[l] = np.nan_to_num(r[l])
                np.savetxt(name, np.c_[r[l], gr[l], dens], header="# bin, pol, sol %f" % zbins[l])
                K, FFh = FT(r[l], gr[l], density[l])
                np.savetxt(name_Sk, np.column_stack((K[:-1], FFh)), fmt='%g')

sys.stdout.write("\nDONE\n")
sys.stdout.flush()

exit(0)
