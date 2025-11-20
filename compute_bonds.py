import gsd.hoomd
import numpy as np

def unwrapped_positions(positions, images, box):
    """
    Unwrap positions based on box length and images (assuming orthorhombic box).
    For a triclinic box, you would need a more general approach.
    
    positions: (N, 3) array of wrapped coordinates
    images: (N, 3) array of integer box images
    box: 6-element array [lx, ly, lz, xy, xz, yz]
    
    Returns an (N, 3) array of unwrapped coordinates
    """
    Lx, Ly, Lz, xy, xz, yz = box  # For orthorhombic, xy=xz=yz=0
    unwrapped = np.copy(positions)
    unwrapped[:, 0] += images[:, 0] * Lx
    unwrapped[:, 1] += images[:, 1] * Ly
    unwrapped[:, 2] += images[:, 2] * Lz
    return unwrapped

# --- CONFIGURABLE PARAMETERS ---
threshold = 0.7              # distance threshold for "too long" bonds
trajectory_file = "init.gsd"
output_file = "long_bonds.txt"

# Open the trajectory and the output text file
with gsd.hoomd.open(trajectory_file, "r") as traj, open(output_file, "w") as out:

    # Write a simple header line to the output text file
    out.write("# frame bond_index particle_i particle_j distance\n")

    # Loop over frames in the GSD file
    for frame_idx, frame in enumerate(traj):
        positions = frame.particles.position  # (N, 3)
        images = frame.particles.image        # (N, 3)
        box = frame.configuration.box         # [lx, ly, lz, xy, xz, yz]
        bonds = frame.bonds.group            # (Nbonds, 2)

        # Unwrap coordinates
        unwrapped = unwrapped_positions(positions, images, box)

        # Loop over each bond pair
        for bond_idx, (i, j) in enumerate(bonds):
            dist = np.linalg.norm(unwrapped[j] - unwrapped[i])
            
            # If distance exceeds threshold, write it to file
            if dist > threshold:
                out.write(f"{frame_idx} {bond_idx} {i} {j} {dist:.4f}\n")
