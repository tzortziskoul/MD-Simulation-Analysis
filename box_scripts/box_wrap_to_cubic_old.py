import numpy as np
import gsd, gsd.hoomd
import argparse
import sys, os
import freud
import copy

############################### PARSE ##################################
parser = argparse.ArgumentParser(description='Wrap triclinic box back into cubic box')

non_opt = parser.add_argument_group('mandatory arguments')

non_opt.add_argument('-o','--out',\
                metavar='<gsd-file>', dest='output_file',type=str,\
                required=False,help='Name for the out .gsd file ')

non_opt.add_argument('-i','--in',\
                metavar='<gsd-file>', dest='input_file',type=str,\
                required=True,help='input trajectory *.gsd file')

args = parser.parse_args()

# Read the gsd file
in_trajectory  = gsd.hoomd.open(args.input_file, mode='r')
out_trajectory = gsd.hoomd.open(args.output_file, mode='w')

for i, frame in enumerate(in_trajectory):
    Box = frame.configuration.box  # Box dimensions and tilts

    pos = frame.particles.position  # Particle positions
    img = frame.particles.image  # Particle images (for unwrapping)
    bond_indices = frame.bonds.group if hasattr(frame, 'bonds') else None

    # Only process frames where the box is tilted
    if Box[3] == 0 and Box[4] == 0 and Box[5] == 0:
        print(f"Frame {i}: No tilt present, appending as-is.")
        # Append the frame without modification
        out_trajectory.append(frame)
        continue  # Skip the processing below since the box is already cubic

    # 1. Use Freud to create a periodic box with tilt
    fbox = freud.box.Box(Lx=Box[0], Ly=Box[1], Lz=Box[2], xy=Box[3], xz=Box[4], yz=Box[5])

    # 2. Unwrap the particle positions using the image data
    pos_unwrapped = fbox.unwrap(pos, img)

    # 3. Convert the box back to cubic (remove tilt)
    fbox_cubic = freud.box.Box(Lx=Box[0], Ly=Box[1], Lz=Box[2], xy=0, xz=0, yz=0)

    # 4. Wrap the unwrapped positions back into the cubic box
    pos_wrapped = fbox_cubic.wrap(pos_unwrapped)

    # 5. Manually calculate bond lengths using minimum image convention
    if bond_indices is not None:
        for b in bond_indices:
            # Calculate displacement between particles b[0] and b[1]
            delta = pos_wrapped[b[1]] - pos_wrapped[b[0]]

            # Apply minimum image convention by wrapping the displacement
            delta_wrapped = fbox_cubic.wrap(delta)

            # Calculate the bond length
            bond_length_fixed = np.linalg.norm(delta_wrapped)

            # Print if bond length exceeds a reasonable threshold (e.g., 2.0)
            if bond_length_fixed > 2.0:
                print(f"Corrected bond length: {bond_length_fixed} between particles {b[0]} and {b[1]}")

    # 6. Validate that all particles are within the cubic box after wrapping
    if np.any(pos_wrapped > Box[:3]/2.) or np.any(pos_wrapped < -Box[:3]/2.):
        print(f"Error: Frame {i}, some particles are still outside the cubic box after wrapping!")

    # 7. Create a new snapshot by copying the current frame and updating positions
    snapshot_new = copy.deepcopy(frame)
    snapshot_new.particles.position = pos_wrapped
    snapshot_new.configuration.box = np.array([Box[0], Box[1], Box[2], 0, 0, 0])  # Convert to cubic box

    # 8. Append the new snapshot to the output trajectory
    out_trajectory.append(snapshot_new)

sys.stdout.write("\nDONE\n")
sys.stdout.flush()
