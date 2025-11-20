import gsd.hoomd
import numpy as np
import os
import argparse
import re

import os

file_path = "/Volumes/Research/Crystallization/FIC_DataStructure/Data/Protocol_A/Bidisperse/"
print(f"File exists: {os.path.exists(file_path)}")
print(f"Is it a file: {os.path.isfile(file_path)}")

def calculate_crystallinity(input_gsd_file, output_crystallinity_file, output_relative_file):
    """Analyze a Bidisperse GSD file and write two output files: crystallinity and relative crystallinity."""
    # Extract chain lengths from the file name using regex
    match = re.search(r"crystals_.*_(\d+)_(\d+)_Wi", input_gsd_file)
    if match:
        short_length = match.group(1)  # First chain length (short chains)
        long_length = match.group(2)  # Second chain length (long chains)
    else:
        print(f"Warning: Could not extract chain lengths from file name: {input_gsd_file}. Skipping.")
        return

    try:
        with gsd.hoomd.open(input_gsd_file, 'r') as traj:
            with open(output_crystallinity_file, 'w') as crystallinity_file, \
                 open(output_relative_file, 'w') as relative_file:

                # Write headers with specific chain lengths
                crystallinity_file.write("Timestep\tCrystallinity_Percentage\n")
                relative_file.write(f"Timestep\tOverall_Crystallinity\t{short_length}_Relative\t{long_length}_Relative\n")

                # Loop through each frame
                for frame in traj:
                    try:
                        timestep = frame.configuration.step
                        charges = frame.particles.charge
                        total_particles = len(charges)

                        # Split the charges into short and long chains
                        mid_point = total_particles // 2
                        short_chain_charges = charges[:mid_point]
                        long_chain_charges = charges[mid_point:]

                        # Overall Crystallinity
                        total_crystalline_count = np.sum(charges != -2)
                        overall_crystallinity = (total_crystalline_count / total_particles) * 100 if total_particles > 0 else 0.0

                        # Short Chain Relative Crystallinity
                        crystalline_short = np.sum(short_chain_charges != -2)
                        relative_short = (crystalline_short / total_particles) * 2 * 100 if total_particles > 0 else 0.0

                        # Long Chain Relative Crystallinity
                        crystalline_long = np.sum(long_chain_charges != -2)
                        relative_long = (crystalline_long / total_particles) * 2 * 100 if total_particles > 0 else 0.0

                        # Write to crystallinity file
                        crystallinity_file.write(f"{timestep}\t{overall_crystallinity:.6f}\n")

                        # Write to relative crystallinity file
                        relative_file.write(f"{timestep}\t{overall_crystallinity:.6f}\t{relative_short:.6f}\t{relative_long:.6f}\n")

                    except Exception as e:
                        print(f"Warning: Error processing frame in {input_gsd_file}. Skipping frame. Error: {e}")

    except Exception as e:
        print(f"Error opening file {input_gsd_file}. Skipping file. Error: {e}")

    print(f"Processed: {input_gsd_file}")
    print(f"Output files: {output_crystallinity_file}, {output_relative_file}")

def traverse_and_process(root_dir):
    """Traverse directories and process unique Bidisperse GSD files."""
    for dirpath, _, filenames in os.walk(root_dir):
        for file in filenames:
            if file.startswith("crystals_") and file.endswith(".gsd"):
                # Full path to the input file
                input_gsd_file = os.path.join(dirpath, file)

                # Generate output file names
                output_crystallinity_file = os.path.join(
                    dirpath, file.replace("crystals", "crystallinity").replace(".gsd", ".txt")
                )
                output_relative_file = os.path.join(
                    dirpath, file.replace("crystals", "relative_crystallinity").replace(".gsd", ".txt")
                )

                # Process the GSD file
                calculate_crystallinity(input_gsd_file, output_crystallinity_file, output_relative_file)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Analyze crystallinity and relative crystallinity for Bidisperse GSD files.")
    parser.add_argument("root_dir", help="Path to the root directory containing Bidisperse GSD files.")

    args = parser.parse_args()

    traverse_and_process(args.root_dir)
