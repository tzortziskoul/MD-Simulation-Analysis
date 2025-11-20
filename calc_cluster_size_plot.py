import gsd.hoomd
import numpy as np
from collections import defaultdict
import argparse
import os
import matplotlib.pyplot as plt

def calculate_gyration_tensor(cluster_positions):
    positions = np.array(cluster_positions)
    com = np.mean(positions, axis=0)
    centered_positions = positions - com
    tensor = np.zeros((3, 3))
    for pos in centered_positions:
        tensor += np.outer(pos, pos)
    tensor /= len(positions)
    return tensor

def calculate_radius_of_gyration(tensor):
    eigenvalues = np.linalg.eigvals(tensor)
    Rg = np.sqrt(0.5 * np.sum(eigenvalues))
    return Rg

def analyze_cluster_shape(tensor):
    eigenvalues, _ = np.linalg.eigh(tensor)
    eigenvalues = np.sort(eigenvalues)

    # Check for NaN or zero values
    if np.any(eigenvalues <= 0) or np.any(np.isnan(eigenvalues)):
        return eigenvalues, np.nan, np.nan

    ratio1 = eigenvalues[0] / eigenvalues[2]
    ratio2 = eigenvalues[1] / eigenvalues[2]

    return eigenvalues, ratio1, ratio2

def process_gsd_file(input_filename, output_filename, start_frame=400, excluded_charge=-2):
    with gsd.hoomd.open(name=input_filename, mode='r') as f:
        with open(output_filename, 'w') as out_file:  # Open text file in write mode
            # Write a header line in the text file
            out_file.write(f"{'Frame':<10} {'Avg_Rg':<20} {'Avg_Ratio1':<20} {'Avg_Ratio2':<20}\n")

            for frame_index, frame in enumerate(f):
                if frame_index < start_frame:
                    continue  # Skip frames before the start_frame

                positions = frame.particles.position
                charges = frame.particles.charge
                clusters = defaultdict(list)

                # Collect positions for clusters based on charge
                for pos, charge in zip(positions, charges):
                    if charge == excluded_charge:
                        continue  # Skip clusters with the excluded charge
                    clusters[charge].append(pos)

                # Sort clusters by size and select the 3 largest clusters
                sorted_clusters = sorted(clusters.items(), key=lambda x: len(x[1]), reverse=True)
                largest_clusters = sorted_clusters[:3]  # Keep only the 3 largest clusters

                total_radius_of_gyration = 0
                total_ratio1 = 0
                total_ratio2 = 0
                cluster_count = len(largest_clusters)

                for charge, cluster_positions in largest_clusters:
                    tensor = calculate_gyration_tensor(cluster_positions)
                    Rg = calculate_radius_of_gyration(tensor)
                    eigenvalues, ratio1, ratio2 = analyze_cluster_shape(tensor)

                    total_radius_of_gyration += Rg
                    total_ratio1 += ratio1
                    total_ratio2 += ratio2

                # Calculate the averages for the 3 largest clusters
                if cluster_count > 0:
                    avg_radius_of_gyration = total_radius_of_gyration / cluster_count
                    avg_ratio1 = total_ratio1 / cluster_count
                    avg_ratio2 = total_ratio2 / cluster_count
                else:
                    avg_radius_of_gyration = np.nan
                    avg_ratio1 = np.nan
                    avg_ratio2 = np.nan

                # Write the averages for this frame to the text file
                out_file.write(f"{frame_index:<10} {avg_radius_of_gyration:<20.5f} {avg_ratio1:<20.5f} {avg_ratio2:<20.5f}\n")

    print(f"Processing complete. Results saved in {output_filename}")
    return output_filename

def load_data_from_txt(filename):
    # Load data from text file, skipping the header
    data = np.loadtxt(filename, skiprows=1)

    # Mask out rows with NaN values
    valid_rows = ~np.isnan(data).any(axis=1)
    filtered_data = data[valid_rows]

    frames = filtered_data[:, 0]
    avg_radius_of_gyration = filtered_data[:, 1]
    avg_ratio1 = filtered_data[:, 2]
    avg_ratio2 = filtered_data[:, 3]

    return frames, avg_radius_of_gyration, avg_ratio1, avg_ratio2

def plot_data(frames, avg_radius_of_gyration, avg_ratio1, avg_ratio2, output_path):
    plt.figure(figsize=(10, 6))

    # Plot Average Radius of Gyration
    plt.subplot(3, 1, 1)
    plt.plot(frames, avg_radius_of_gyration, color='b', label='Average Rg')
    plt.title('Average Radius of Gyration over Time')
    plt.xlabel('Frame')
    plt.ylabel('Average Rg')
    plt.grid(True)

    # Plot Average Ratio 1
    plt.subplot(3, 1, 2)
    plt.plot(frames, avg_ratio1, color='g', label='Average Ratio1 (smallest/largest)')
    plt.title('Average Ratio1 over Time')
    plt.xlabel('Frame')
    plt.ylabel('Avg Ratio1')
    plt.grid(True)

    # Plot Average Ratio 2
    plt.subplot(3, 1, 3)
    plt.plot(frames, avg_ratio2, color='r', label='Average Ratio2 (middle/largest)')
    plt.title('Average Ratio2 over Time')
    plt.xlabel('Frame')
    plt.ylabel('Avg Ratio2')
    plt.grid(True)

    # Adjust layout to prevent overlap
    plt.tight_layout()

    # Save the plot to the provided output path
    plt.savefig(output_path)
    plt.close()

    print(f"Plot saved to {output_path}")

def main():
    parser = argparse.ArgumentParser(description="Process GSD files to calculate cluster properties and generate plots.")
    parser.add_argument("-i", "--input_file", help="Path to the input GSD file", required=True)
    args = parser.parse_args()

    # Extract the directory and base name of the input file
    input_filename = args.input_file
    input_directory = os.path.dirname(input_filename)
    base_name = os.path.basename(input_filename)

    # Create the output file name based on the input file
    output_filename = os.path.join(input_directory, base_name.replace(".gsd", "_results.txt"))

    # Process the GSD file
    output_txt_filename = process_gsd_file(input_filename, output_filename)

    # Load data from text file
    frames, avg_radius_of_gyration, avg_ratio1, avg_ratio2 = load_data_from_txt(output_txt_filename)

    # Create the output plot filename
    output_plot_filename = os.path.join(input_directory, base_name.replace(".gsd", "_plot.png"))

    # Plot the data and save it
    plot_data(frames, avg_radius_of_gyration, avg_ratio1, avg_ratio2, output_plot_filename)

if __name__ == "__main__":
    main()
