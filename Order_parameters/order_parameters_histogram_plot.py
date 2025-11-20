import numpy as np
import sys, re, os, gsd
import gsd.hoomd
import argparse
import math
from scipy.spatial import cKDTree as KDTree
import freud
from scipy import sparse
import warnings
import itertools
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from sklearn.neighbors import KernelDensity

warnings.filterwarnings("ignore")

############################### PARSE ##################################
parser = argparse.ArgumentParser(description='Calculate clusters on particles in gsd-file')

non_opt = parser.add_argument_group('mandatory arguments')

non_opt.add_argument('-i','--in',\
                metavar='<gsd-file>', dest='input_file',type=str,\
                required=True,help='input trajectory *.gsd file')

args = parser.parse_args()
input_file = args.input_file

# read gsd file
in_file = gsd.fl.GSDFile(name=input_file,   mode='rb', application='hoomd', schema='hoomd', schema_version=[1,0])
in_trajectory  = gsd.hoomd.HOOMDTrajectory(in_file)


colors = iter(cm.rainbow(np.linspace(0, 1, len(in_trajectory[1:10]))))

for i,frame in enumerate(in_trajectory[1:10]):

    vel = frame.particles.velocity
    q4_av = vel[:,0]
    padding = 0.02
    N = 50
    bins = np.linspace(
        np.min(q4_av) - padding,
        np.max(q4_av) + padding,
        N,
    )

    kde = KernelDensity(bandwidth=0.004)
    kde.fit(q4_av[:, np.newaxis])
    q4_av = np.exp(kde.score_samples(bins[:, np.newaxis]))
####NEED TO FIX THE PLOT TO INCORPORATE BOTH PLOTS of Q4, Q6
for i,frame in enumerate(in_trajectory[1:10]):

    vel = frame.particles.velocity
    q4 = vel[:,2]
     #if not kde:
            #ax.hist(q4, label=rf"$\sigma$ = {sigma}", density=True)
#else:
    padding = 0.02
    N = 50
    bins = np.linspace(
        np.min(q4) - padding,
        np.max(q4) + padding,
        N,
    )

    kde = KernelDensity(bandwidth=0.004)
    kde.fit(q4[:, np.newaxis])
    q4 = np.exp(kde.score_samples(bins[:, np.newaxis]))
####NEED TO FIX THE PLOT TO INCORPORATE BOTH PLOTS of Q4, Q6
plt.plot(bins,q4_av)
plt.plot(bins,q4,'--')
        #ax.set_title(title, fontsize=20)
        #ax.tick_params(axis="both", which="both", labelsize=14)
        #if j == 0:
            # Can choose any element, all are identical in the reference case
        #    ax.vlines(ref_val, 0, np.max(ax.get_ylim()[1]), label="Reference")
#fig.legend(*ax.get_legend_handles_labels(), fontsize=18)  # Only have one legend
#fig.subplots_adjust(right=0.78)

#vel = in_trajectory[-1].particles.velocity
#q4 = vel[:,0]
#q6 = vel[:,1]
#plt.scatter(q4,q6,c='black',s=2)

plt.show()
