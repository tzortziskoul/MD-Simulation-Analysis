import pandas as pd
import matplotlib.pyplot as plt
import os
import sys
from io import StringIO

def plot_thermo_data(file_path):
    if not os.path.isfile(file_path):
        print(f"Error: File '{file_path}' not found.")
        sys.exit(1)

    # Load all lines
    with open(file_path, 'r') as f:
        lines = f.readlines()

    # Keep only lines with 8 numeric entries
    data_lines = []
    for line in lines:
        split = line.strip().split()
        if len(split) == 8:
            try:
                [float(x) for x in split]  # ensure all fields are numeric
                data_lines.append(line)
            except ValueError:
                continue

    if not data_lines:
        print("No valid data rows found.")
        sys.exit(1)

    # Create DataFrame
    cleaned_data = StringIO("".join(data_lines))
    column_names = [
        "Simulation.timestep",
        "Simulation.tps",
        "Simulation.walltime",
        "kinetic_temperature",
        "kinetic_energy",
        "potential_energy",
        "pressure",
        "volume",
    ]
    df = pd.read_csv(cleaned_data, delim_whitespace=True, names=column_names)

    # Filter timestep range
    df["Simulation.timestep"] = df["Simulation.timestep"].astype(int)
    df = df[(df["Simulation.timestep"] >= 1010000) & (df["Simulation.timestep"] <= 101000000)]

    if df.empty:
        print("Filtered data is empty. Check timestep range.")
        sys.exit(1)

    # Output plot path
    output_dir = os.path.dirname(file_path)
    output_image_path = os.path.join(output_dir, "thermo_subplots.png")

    # Plot
    fig, axs = plt.subplots(5, 1, figsize=(10, 15), sharex=True)
    fig.suptitle("Simulation Thermodynamic Data", fontsize=16)

    axs[0].plot(df["Simulation.timestep"], df["kinetic_temperature"], label="Kinetic Temperature")
    axs[0].set_ylabel("Kinetic Temp")
    axs[0].legend()

    axs[1].plot(df["Simulation.timestep"], df["kinetic_energy"], label="Kinetic Energy", color="orange")
    axs[1].set_ylabel("Kinetic Energy")
    axs[1].legend()

    axs[2].plot(df["Simulation.timestep"], df["potential_energy"], label="Potential Energy", color="green")
    axs[2].set_ylabel("Potential Energy")
    axs[2].legend()

    axs[3].plot(df["Simulation.timestep"], df["pressure"], label="Pressure", color="red")
    axs[3].set_ylabel("Pressure")
    axs[3].legend()

    axs[4].plot(df["Simulation.timestep"], df["volume"], label="Volume", color="purple")
    axs[4].set_xlabel("Simulation Timestep")
    axs[4].set_ylabel("Volume")
    axs[4].legend()

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(output_image_path)
    print(f"Subplots saved to {output_image_path}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python plot_thermo_data.py <path_to_cool_thermo.txt>")
        sys.exit(1)

    input_file = sys.argv[1]
    plot_thermo_data(input_file)
