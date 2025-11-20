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
from matplotlib import cm
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.ticker import FixedLocator, FixedFormatter
#import matplotlib.cm as cm
#from matplotlib.colors import ListedColormap, BoundaryNorm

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
in_file = gsd.fl.GSDFile(name=input_file,   mode='r', application='hoomd', schema='hoomd', schema_version=[1,0])
in_trajectory  = gsd.hoomd.HOOMDTrajectory(in_file)

colors = iter(cm.rainbow(np.linspace(0, 1, len(in_trajectory[1:10]))))
for i,frame in enumerate(in_trajectory[1:10]):

     vel = frame.particles.velocity
     q4 = vel[:,0]
     q6 = vel[:,1]
     plt.scatter(q4,q6,c=next(colors),s=2)
cmap = ListedColormap(['darkviolet', 'mediumslateblue', 'dodgerblue','darkturquoise','aquamarine','palegreen','yellowgreen','sandybrown','tomato','red','black'])

#cmap = cm.rainbow#(['black'])
#bounds = [ -9, -8, -7, -6, -5, -4, -3, -2, -1, 0]
#norm = cm.colors.BoundaryNorm(bounds, cmap.N, extend='both')
#colors =(['blueviolet', 'mediumslateblue', 'deepskyblue', 'darkturquoise','cyan','aquamarine','palegreen','yellowgreen','navajowhite','sandybrown','orangered','red','black'])

#sm = plt.cm.ScalarMappable(cmap='viridis',
                           #norm=plt.Normalize(vmin=df.index.min().value,
                            #                  vmax=df.index.max().value))
#sm._A = []

#df.plot(legend=False, colormap='viridis', figsize=(12,7));
#fig, ax = plt.subplots(1, 1)
#cbar = plt.colorbar(sm);
# Change the numeric ticks into ones that match the x-axis
#cbar.ax.set_yticklabels(pd.to_datetime(cbar.get_ticks()).strftime(date_format='%b %Y'))

vel = in_trajectory[-1].particles.velocity
q4 = vel[:,0]
q6 = vel[:,1]
cbar = plt.colorbar(cm.ScalarMappable(cmap=cmap))#norm=norm, cmap=cmap))
plt.scatter(q4,q6,c='black',s=2)
plt.xlim(0,0.2)
plt.ylim(0,0.6)

#plt.set_label_coords(-.2, .4)
#plt.xlabel("$\bar q_6$")

#ax = plt.axes()
#x_formatter = FixedFormatter(["0", "0.05", "0.1","0.15","0.2"])
#y_formatter = FixedFormatter(["0", "0.1", "0.2", "0.3", "0.4", "0.5"])
#x_locator = FixedLocator([0, 0.05, 0.1, 0.15, 0.2])
#y_locator = FixedLocator([0, 0.1, 0.2, 0.3, 0.4, 0.5])
#plt.set_major_formatter(x_formatter)
#plt.set_major_formatter(y_formatter)
#plt.set_major_locator(x_locator)
#plt.set_major_locator(y_locator)
#ax.set_xticks([0, 0.05, 0.1, 0.15, 0.2])
#ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
cbar.ax.tick_params(size=0)
cbar.ax.set_yticklabels([''])
#ax.set_xticklabels(['0','','0.05','','0.1','','0.15','','0.2'])
cbar.set_label('Time evolution\n\u2192',fontsize = 12,rotation=90)
plt.tick_params(axis="x", direction="in")
plt.tick_params(axis="y", direction="in")
plt.tick_params(bottom=True, top=True, left=True, right=True)
plt.tick_params(labelbottom=True, labeltop=False, labelleft=True, labelright=False)
plt.ylabel(r'$\bar{q_6}$',rotation=0,size = 12, loc = 'center')
plt.xlabel(r'$\bar{q_4}$', size = 12)

plt.show()
