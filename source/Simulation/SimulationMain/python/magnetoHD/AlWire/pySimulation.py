import numpy as np

import flash.pyFlash4.Grid as gr
import flash.parm as parm
from flash import FlashH
from flash.FlashH import *
from flash.Simulation_base import pySimulation

class Simulation(pySimulation):

    def init(self):
        self.rWire = parm.sim_rWire.getVal()
        self.densWire = parm.sim_densWire.getVal()
        self.densVac = parm.sim_densVac.getVal()
        self.is_3T = hasattr(FlashH, 'FLASH_3T')

    def initBlock(self, blockID):
        block = gr.Block(blockID)

        ###### extract some useful subarrays #####
        block_data = np.array(block, copy=False)
        r, z, _ = np.meshgrid(block.xCoord, block.yCoord, block.zCoord, indexing='ij')
        pressure = block_data[PRES_VAR]
        density = block_data[DENS_VAR]
        vel_vec = block_data[VELX_VAR:(VELZ_VAR + 1)]
        mag_vec = block_data[MAGX_VAR:(MAGZ_VAR + 1)]
        if self.is_3T:
            temperature = block_data[[TELE_VAR, TION_VAR]]
        else:
            temperature = block_data[TEMP_VAR]
        

        ###### initialize values #####
        in_wire = r < self.rWire
        density[in_wire] = self.densWire
        density[~in_wire] = self.densVac

        temperature[:] = 293

        vel_vec[:] = 0
        mag_vec[:] = 0
