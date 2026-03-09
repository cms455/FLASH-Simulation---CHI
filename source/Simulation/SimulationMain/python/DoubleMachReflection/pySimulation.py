import flash.pyFlash4.Grid as grid
import flash.pyFlash4.Driver as dr
import flash.parm as p
from   flash.FlashH import *
from   flash.constantsH import *
from   flash.Simulation_base import pySimulation

from numba import jit
import numpy as np

class Simulation(pySimulation):
    xAngle = 60.*2.*np.pi/360.
    vmag = 8.25

    dL = 8.
    pL = 116.5
    uL = vmag*np.sin(xAngle)
    vL =-vmag*np.cos(xAngle)

    dR = 1.4
    pR = 1.
    uR = 0.
    vR = 0.

    posn = 1./6.

    shockX = 10./np.sin(xAngle)

    def init(self):
        gamma = p.gamma.getVal()
        UL = np.zeros(NUNK_VARS)
        UL[DENS_VAR] = self.dL
        UL[PRES_VAR] = self.pL
        UL[VELX_VAR] = self.uL
        UL[VELY_VAR] = self.vL
        UL[GAMC_VAR] = gamma
        UL[GAME_VAR] = gamma
        UL[EINT_VAR] = self.pL/(self.dL*(gamma-1.))
        UL[ENER_VAR] = UL[EINT_VAR] + 0.5*(self.uL**2 + self.vL**2)
        self.UL = UL

        UR = np.zeros(NUNK_VARS)
        UR[DENS_VAR] = self.dR
        UR[PRES_VAR] = self.pR
        UR[VELX_VAR] = self.uR
        UR[VELY_VAR] = self.vR
        UR[GAMC_VAR] = gamma
        UR[GAME_VAR] = gamma
        UR[EINT_VAR] = self.pR/(self.dR*(gamma-1.))
        UR[ENER_VAR] = UR[EINT_VAR] + 0.5*(self.uR**2 + self.vR**2)
        self.UR = UR
        
        self.ymaxRot = p.ymax.getVal()/np.tan(self.xAngle)

    def initBlock(self, blockID):
        block = grid.Block(blockID)
        solnVec = np.array(block, copy=False)
        xx, yy, zz = np.meshgrid(block.xCoord, block.yCoord, block.zCoord,  indexing='ij')

        # initial planar shock
        line = self.posn + 1./np.tan(self.xAngle) * yy

        # bool array of points inside the shock
        left  = xx + 0.5*block.delta[0] < line

        for var in range(len(self.UL)):
            solnVec[var, left] = self.UL[var]
            solnVec[var,~left] = self.UR[var]

    def bcILO(self,region):
        # inflow set to UL
        solnVec = np.array(region,copy=False)
        bcILO(region.nGuard, self.UL, solnVec)

    def bcJLO(self,region):
        # left of the initial shock position we maintain the inflow
        # reflecting everywhere else
        solnVec = np.array(region,copy=False)
        xx = np.array(region.coord2)
        bcJLO(solnVec,xx,self.posn,region.nGuard,self.UL)

    def bcJHI(self,region):
        time = dr.simTime()
        solnVec = np.array(region,copy=False)
        xx = np.array(region.coord2)
        bcJHI(time, solnVec, xx, self.posn, self.shockX, self.ymaxRot, self.UL, self.UR)


@jit(nopython=True)
def bcILO(nGuard, UL, solnVec):
    for (i,j,var) in np.ndindex(solnVec.shape[1:]):
        solnVec[:nGuard,i,j,var] = UL[var]


@jit(nopython=True)
def bcJLO(solnVec,xx,posn,nGuard,UL):

    for var in range(NUNK_VARS):
        ref = 1.
        if (var == VELY_VAR): 
            ref = -1.
        for (i,j,k) in np.ndindex(solnVec.shape[:3]):
            if xx[k] < posn:
                solnVec[i,j,k,var] = UL[var]
            else:
                solnVec[i,j,k,var] = ref*solnVec[2*nGuard-1-i,j,k,var]

@jit(nopython=True)
def bcJHI(time, solnVec, xx, posn, shockX, ymaxRot, UL, UR):

    left = posn + shockX*time + ymaxRot
    for (i,j,k,var) in np.ndindex(solnVec.shape):
        if xx[j] < left:
            solnVec[i,j,k,var] = UL[var]
        else:
            solnVec[i,j,k,var] = UR[var]
