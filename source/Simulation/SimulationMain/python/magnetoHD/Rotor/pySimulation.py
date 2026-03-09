import flash.pyFlash4.Grid as gr
import flash.parm as rp
from flash.FlashH import *
from flash.constantsH import *
from flash.Simulation_base import pySimulation

import numpy as np

class Simulation(pySimulation):
    pAmb = 1.e-5
    dAmb = 1.
    Enrg = 1.
    r0 = 0.1
    v0 = 2.
    radius = 0.115
    iTap = 1./(radius - r0)

    def init(self):
        xmin = rp.xmin.getVal()
        xmax = rp.xmax.getVal()
        self.xC = 0.5*(xmax-xmin)
        ymin = rp.ymin.getVal()
        ymax = rp.ymax.getVal()
        self.yC = 0.5*(ymax-ymin)
        self.gamma = rp.gamma.getVal()


    def initBlock(self, blockID):
        myBlock = gr.Block(blockID)
        self.dx = myBlock.xCoord[1]-myBlock.xCoord[0]
        self.dy = myBlock.yCoord[1]-myBlock.yCoord[0]

        # a straightforward python loop
        for k in range(myBlock.hiGC[2]):
            for j in range(myBlock.hiGC[1]):
                y = myBlock.yCoord[j] - self.yC
                for i in range(myBlock.hiGC[0]):
                    x = myBlock.xCoord[i] - self.xC
                    r = np.sqrt(x*x + y*y)
                    taper = (self.radius - r)*self.iTap

                    if (r < self.r0):
                        dens = 10.
                        velx = -self.v0*y*10.
                        vely =  self.v0*x*10.
                    elif (r > self.r0 and r < self.radius):
                        dens = 1. + 9.*taper
                        velx = -taper*self.v0*y/self.radius
                        vely =  taper*self.v0*x/self.radius
                    else :
                        dens = 1.
                        velx = 0.
                        vely = 0.

                    myBlock[DENS_VAR,i,j,k] = dens
                    myBlock[VELX_VAR,i,j,k] = velx
                    myBlock[VELY_VAR,i,j,k] = vely
                    myBlock[VELZ_VAR,i,j,k] = 0.
                    myBlock[PRES_VAR,i,j,k] = 1.
                    myBlock[EINT_VAR,i,j,k] = myBlock[PRES_VAR,i,j,k]/(self.gamma-1.)/dens
                    myBlock[DIVB_VAR,i,j,k] = 0.
                    myBlock[MAGX_VAR,i,j,k] = 5./np.sqrt(4.*np.pi)
                    myBlock[MAGY_VAR,i,j,k] = 0.
                    myBlock[MAGZ_VAR,i,j,k] = 0.

                    ekin = 0.5*(velx*velx + vely*vely)
                    myBlock[ENER_VAR,i,j,k] = ekin + myBlock[EINT_VAR,i,j,k]

        # use np.ndindex to get the iterator
        faceX = gr.Block(blockID, FACEX)
        solnX = np.array(faceX, copy=False)
        for (i,j,k) in np.ndindex(solnX.shape[1:]):
            solnX[MAG_FACE_VAR,i,j,k] = 5./np.sqrt(4.*np.pi)

        faceY = gr.Block(blockID, FACEY)
        # we can also cast block data to numpy array
        # copy=False is important to get pointer to block data
        npFaceY = np.array(faceY, copy=False) 
        npFaceY[MAG_FACE_VAR,:,:,:] = 0.
        testA = np.array(myBlock, copy=False)
        testA[TEST_VAR,:,:,:] = 1.


    def adjustEvolution(self):
        blockList = gr.BlockList(LEAF)
        for lb in range(blockList.nBlocks):
            myBlock = blockList(lb, CENTER)

            x = np.array(myBlock.xCoord)
            y = np.array(myBlock.yCoord)
            z = np.array(myBlock.zCoord)
            xx, yy, zz = np.meshgrid(x,y,z,indexing='ij')

            solnVec = np.array(myBlock, copy=False)
            testVar = solnVec[TEST_VAR,:,:,:]
            magpVar = solnVec[MAGP_VAR,:,:,:]

            testVar[xx<0.5] = magpVar[xx<0.5]




