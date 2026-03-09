import flash.pyFlash4.Grid as gr
import flash.parm as parm
from flash.FlashH import *
from flash.Simulation_base import pySimulation

class Simulation(pySimulation):
    posn = 0.5

    def init(self):
        xmin = parm.xmin.getVal()
        xmax = parm.xmax.getVal()
        self.posn = 0.5*(xmax-xmin)

    def initBlock(self, blockID):
        myBlock = gr.Block(blockID)
        for k in range(myBlock.hiGC[2]):
            for j in range(myBlock.hiGC[1]):
                for i in range(myBlock.hiGC[0]):
                    x = myBlock.xCoord[i]
                    if x < self.posn:
                        myBlock[DENS_VAR,i,j,k] = 1.
                        myBlock[PRES_VAR,i,j,k] = 1.
                    else:
                        myBlock[DENS_VAR,i,j,k] = 0.1
                        myBlock[PRES_VAR,i,j,k] = 0.125

