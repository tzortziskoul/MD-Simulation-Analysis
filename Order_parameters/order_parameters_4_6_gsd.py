import numpy as np
import sys, re, os, gsd
import gsd.hoomd
import argparse
import math
from scipy.spatial import cKDTree as KDTree
import freud
from scipy import sparse
import warnings

warnings.filterwarnings("ignore")

############################### PARSE ##################################
parser = argparse.ArgumentParser(description='Calculate clusters on particles in gsd-file')

non_opt = parser.add_argument_group('mandatory arguments')

non_opt.add_argument('-o','--out',\
                metavar='<gsd-file>', dest='output_file',type=str,\
                required=False,help='Name for the  out .gsd file with q_6 and q_4 in the v_x,v_y components')

non_opt.add_argument('-i','--in',\
                metavar='<gsd-file>', dest='input_file',type=str,\
                required=True,help='input trajectory *.gsd file')
non_opt.add_argument('-r','--rmax',\
                metavar='<cutoff>', dest='rmax',type=float,\
                required=True,help='input rmax cutoff distance')

args = parser.parse_args()
input_file = args.input_file
output_file = args.output_file
rmax  = args.rmax
# read gsd file
in_file = gsd.fl.GSDFile(name=input_file,   mode='r', application='hoomd', schema='hoomd', schema_version=[1,0])
in_trajectory  = gsd.hoomd.HOOMDTrajectory(in_file)

# output gsd file
t = gsd.hoomd.open(name=output_file, mode='w')

for i,frame in enumerate(in_trajectory[:]):

     vel = frame.particles.velocity
     Box = frame.configuration.box[0:3]
     pos = frame.particles.position
     ids = frame.particles.typeid

     # calculation of Q4 parameter
     L = 4
     #ql = freud.order.Steinhardt(L)
     #q4 = ql.compute(system=(Box,pos), neighbors={"num_neighbors": L}).particle_order
     #mean_q4 = np.mean(q4)

     ql = freud.order.Steinhardt(L,average=True)
     q4 = ql.compute(system=(Box,pos), neighbors={"r_max": rmax}).particle_order

     ql1 = freud.order.Steinhardt(L,average=False)
     q4_non_av = ql.compute(system=(Box,pos), neighbors={"r_max": rmax}).particle_order

     L = 6
     #ql = freud.order.Steinhardt(6)
     #q6 = ql.compute(system=(Box,pos), neighbors={"num_neighbors": L}).particle_order
     #mean_q6 = np.mean(q6)

     ql = freud.order.Steinhardt(L,average=True)
     q6 = ql.compute(system=(Box,pos), neighbors={"r_max": rmax}).particle_order

     # save into new gsd for visual inspection vel.x component contain q4
     # vel.y component contain q6, vel.z doesn't contain anything.
     # make a new snapshot
     snapsot_new = gsd.hoomd.Frame()
     # copy information from old gsd frame into the new one
     snapsot_new = frame
     vel_new = np.vstack([q4,q6,q4_non_av]).T
     snapsot_new.particles.velocity = vel_new
     # append the new snapshot to the output gsd file
     t.append(snapsot_new)
     #a.append(vel_new)
#print (a)

#np.savetxt(args.output_file, np.c_[vel_new],header ="qav4,qav6,0")
sys.stdout.write("\nDONE\n")
sys.stdout.flush()
