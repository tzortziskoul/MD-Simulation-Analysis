import pandas as pd
import matplotlib.pyplot as plt
import os
import sys

def plot_thermo_data(file_path):
    """
    Generate subplots for simulation thermodynamic data.

    Args:
        file_path (str): Path to the "cool_thermo.txt" file.
    """
    # Check if the file exists
    if not os.path.isfile(file_path):
        print(f"Error: File '{file_path}' not found.")
        sys.exit(1)

    # Read the file into a DataFrame
    column_names = [
        "Simulation.timestep",
        "Simulation.tps",
        "kinetic_temperature",
        "kinetic_energy",
        "potential_energy",
        "pressure",
        "volume",
    ]

    data = pd.read_csv(file_path, delim_whitespace=True, names=column_names, skiprows=1)

    # Extract the directory and filename
    output_dir = os.path.dirname(file_path)
    output_image_path = os.path.join(output_dir, "thermo_subplots.png")

    # Create subplots
    fig, axs = plt.subplots(5, 1, figsize=(10, 15), sharex=True)
    fig.suptitle("Simulation Thermodynamic Data", fontsize=16)

    axs[0].plot(data["Simulation.timestep"], data["kinetic_temperature"], label="Kinetic Temperature")
    axs[0].set_ylabel("Kinetic Temp")
    axs[0].legend()

    axs[1].plot(data["Simulation.timestep"], data["kinetic_energy"], label="Kinetic Energy", color="orange")
    axs[1].set_ylabel("Kinetic Energy")
    axs[1].legend()

    axs[2].plot(data["Simulation.timestep"], data["potential_energy"], label="Potential Energy", color="green")
    axs[2].set_ylabel("Potential Energy")
    axs[2].legend()

    axs[3].plot(data["Simulation.timestep"], data["pressure"], label="Pressure", color="red")
    axs[3].set_ylabel("Pressure")
    axs[3].legend()

    axs[4].plot(data["Simulation.timestep"], data["volume"], label="Volume", color="purple")
    axs[4].set_xlabel("Simulation Timestep")
    axs[4].set_ylabel("Volume")
    axs[4].legend()

    plt.tight_layout(rect=[0, 0, 1, 0.96])

    # Save the plot
    plt.savefig(output_image_path)
    print(f"Subplots saved to {output_image_path}")

# Entry point for the script
if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python plot_thermo_data.py <path_to_cool_thermo.txt>")
        sys.exit(1)

    input_file = sys.argv[1]
    plot_thermo_data(input_file)

