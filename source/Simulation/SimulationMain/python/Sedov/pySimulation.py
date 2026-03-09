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
    rIni = 0.013671875
    nQuad = 2

    def init(self):
        xmin = rp.xmin.getVal()
        xmax = rp.xmax.getVal()
        self.xC = 0.5*(xmax-xmin)
        ymin = rp.ymin.getVal()
        ymax = rp.ymax.getVal()
        self.yC = 0.5*(ymax-ymin)
        gamma = rp.gamma.getVal()
        self.Pexp = 3.*(gamma-1.)*self.Enrg/((NDIM+1)*np.pi*self.rIni*self.rIni)

    def myPres(self,x,y):
        r2 = x*x+y*y
        if np.sqrt(r2) < self.rIni: return self.Pexp
        return self.pAmb

    def quadrature(self,x,y):
        xx = [x-self.dx*.5,x+self.dx*.5]
        yy = [y-self.dy*.5,y+self.dy*.5]
        val = 0.
        for xq in xx:
            for yq in yy:
                val += 0.25*self.myPres(xq,yq)
        return val



    def initBlock(self, blockID):
        myBlock = gr.Block(blockID)
        self.dx = myBlock.xCoord[1]-myBlock.xCoord[0]
        self.dy = myBlock.yCoord[1]-myBlock.yCoord[0]
        for k in range(myBlock.hiGC[2]):
            for j in range(myBlock.hiGC[1]):
                y = myBlock.yCoord[j] - self.yC
                for i in range(myBlock.hiGC[0]):
                    x = myBlock.xCoord[i] - self.xC
                    myBlock[DENS_VAR,i,j,k] = self.dAmb
                    myBlock[PRES_VAR,i,j,k] = self.quadrature(x,y)

