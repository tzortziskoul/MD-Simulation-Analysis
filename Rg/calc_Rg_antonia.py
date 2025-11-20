#!/usr/bin/env python3
"""Antonia‑prototype Rg calculator

Quick script shared by Antonia for estimating the mean squared radius of
gyration (Rg²) of every polymer in each frame of one or more GSD
trajectories. It un‑wraps coordinates, groups beads into polymers via the
bond list, computes Rg² per polymer, pools all polymer–frame values, and
prints the global ⟨Rg²⟩ and Rg.

Usage::
    python calc_rg_antonia_prototype.py data1.gsd data2.gsd

The script writes no output files; it only prints the averages. Use it as a
prototype or reference implementation – more polished tools are preferred
for production analysis.
"""

import sys, os, glob
import numpy as np
import gsd.hoomd
from collections import defaultdict

# -------------------- helpers --------------------

def connected_components(bonds):
    """Return a list of polymer bead‑index lists from a bond array."""
    neigh = defaultdict(set)
    for i, j in bonds:
        neigh[i].add(j)
        neigh[j].add(i)
    visited, components = set(), []
    for node in neigh:
        if node in visited:
            continue
        stack, comp = [node], []
        while stack:
            n = stack.pop()
            if n in visited:
                continue
            visited.add(n)
            comp.append(n)
            stack.extend(neigh[n] - visited)
        components.append(sorted(comp))
    return components

# -------------------- main loop --------------------

def analyze(path):
    with gsd.hoomd.open(path, "r") as traj:
        if len(traj) == 0:
            print(f"{path}: empty trajectory – skipped")
            return
        box = np.array(traj[0].configuration.box[:3])
        polymers = connected_components(traj[0].bonds.group)
        rg2_vals = []
        for frame in traj:
            pos = frame.particles.position + frame.particles.image * box
            for poly in polymers:
                p = pos[poly]
                cm = p.mean(axis=0)
                rg2_vals.append(np.mean(np.sum((p - cm) ** 2, axis=1)))
        mean_rg2 = np.mean(rg2_vals)
        print(f"{os.path.basename(path)}: ⟨Rg²⟩ = {mean_rg2:.6f}, Rg = {np.sqrt(mean_rg2):.6f}")

# --------------------------------------------------
if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python calc_rg_antonia_prototype.py <file1.gsd> [file2.gsd …]")
        sys.exit(0)
    for fp in sys.argv[1:]:
        analyze(fp)
