
import numpy as np
import scipy.integrate as sc
import math
from sympy import *
import matplotlib.pyplot as plt

# 1D diffusion
def A1D(t,toff,res):
    return 1./np.sqrt(4.*np.pi*res*(t+toff))

# 2D diffusion
def A2D(t,toff,res):
    return 1./(4.*np.pi*res*(t+toff))

def g(x,t,xoff,toff,res):
    return A1D(t,toff,res)*np.exp(-((x-xoff)**2)/(4.*res*(t+toff)))

# add "image" sources to account for Neumann BC's
def gtot(x,t,xoff,toff,res):
#    return g(x,t,xoff,toff,res) + \
#           g(x,t,-xoff,toff,res) + \
#           g(x,t,3*xoff,toff,res) + \
#           g(x,t,-3*xoff,toff,res) + \
#           g(x,t,5*xoff,toff,res)
    return g(x,t,xoff,toff,res) + \
           g(x,t,xoff+np.sqrt(50),toff,res) + \
           g(x,t,xoff-np.sqrt(50),toff,res) + \
           g(x,t,xoff+2*np.sqrt(50),toff,res) + \
           g(x,t,xoff-2*np.sqrt(50),toff,res)

if __name__ == '__main__' :
    f = open("analytic.dat", "w")
    #xoff = 5.
    #xmax = 10.
    xoff = np.sqrt(50.)
    xmax = np.sqrt(200.)
    toff = 1.e-9
    tmax = 10.e-9
    res = 5.e7
    for i in range(1000):
        step = xmax/1000
        r = i*step
        f.write(str(r) + " " + str(gtot(r,tmax,xoff,toff,res)))
        f.write("\n")
    f.close()
