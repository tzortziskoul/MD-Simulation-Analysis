import numpy as np
import matplotlib.pyplot as plt
import gsd
import gsd.hoomd
import argparse
import os
import freud
from scipy.interpolate import UnivariateSpline

############################### PARSE ##################################

parser = argparse.ArgumentParser(description='Calculate pair correlation function')
non_opt = parser.add_argument_group('mandatory arguments')
non_opt.add_argument('-i', metavar='<gsd-file>', dest='infile', type=str,
                     required=True, help='input gsd file')
parser.add_argument('-o', metavar='<output-txt-file>', dest='outfile', type=str,
                    required=True, help='output txt file for paircorrelation function result')
parser.add_argument('--start-frame', type=int, default=None,
                    help='Index of first frame to analyze (inclusive)')
parser.add_argument('--end-frame', type=int, default=None,
                    help='Index of last frame to analyze (inclusive)')
args = parser.parse_args()

# Extract directory path and base filename
input_directory = os.path.dirname(args.infile)
gsd_basename = os.path.splitext(os.path.basename(args.infile))[0]

# Load trajectory
in_file = gsd.fl.GSDFile(name=args.infile, mode='r', application='hoomd', schema='hoomd', schema_version=[1, 0])
trajectory = gsd.hoomd.HOOMDTrajectory(in_file)
num_frames = len(trajectory)

# Determine frame range\start = args.start_frame if args.start_frame is not None else 0
end = args.end_frame if args.end_frame is not None else num_frames - 1
frames = trajectory[start:end+1]

# Construct output filenames
elem = f"{start}-{end}" if (args.start_frame is not None or args.end_frame is not None) else "all"
figure_name = f"rdf_{elem}_{gsd_basename}.png"
output_figure_path = os.path.join(input_directory, figure_name)
output_txt_path = os.path.join(input_directory, args.outfile)

# RDF calculation settings
nbins = 100
rmax = 5.0
rmin = 0.0
rdf_engine = freud.density.RDF(bins=nbins, r_max=rmax, r_min=rmin)

# Compute RDF over selected frames
a = []
for frame in frames:
    Box = frame.configuration.box[0:3]
    pos = frame.particles.position
    rdf_engine.compute(system=(Box, pos), reset=True)
    a.append(rdf_engine.rdf)

a = np.asarray(a)
avg_rdf = np.mean(a, axis=0)

# Save raw data
np.savetxt(output_txt_path, np.column_stack((rdf_engine.bin_centers, avg_rdf)), header="bincenter, RDF")

# Filter around expected minimum region (example: 1.0 to 1.8)
x = rdf_engine.bin_centers
y = avg_rdf
mask = (x > 1.0) & (x < 1.8)
xf, yf = x[mask], y[mask]

# Smooth via spline and find minimum
sp = UnivariateSpline(xf, yf, s=0)
xnew = np.linspace(xf.min(), xf.max(), 1001)
ynew = sp(xnew)
imin = np.argmin(ynew)\xmin = xnew[imin]

print(f"First local minimum in filtered range at r = {xmin}")

# Plot
plt.figure()
plt.plot(x, y, label='g(r)')
plt.plot(xnew, ynew, '--', label='smoothed')
plt.scatter(xmin, ynew[imin], c='k', label=f'min at {xmin:.3f}')
plt.xlabel('r')
plt.ylabel('g(r)')
plt.title(f'RDF: {gsd_basename} frames {start}-{end}')
# Reduced number of x-ticks
xticks = np.linspace(rmin, rmax, 6)
plt.xticks(xticks)
plt.tight_layout()
plt.savefig(output_figure_path)
plt.show()
