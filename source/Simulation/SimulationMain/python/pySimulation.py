# import sys
# import os
# sys.path.insert(0,'%s' % os.getcwd())
from flash.Simulation_base import pySimulation


class Simulation(pySimulation):

    def init(self):
        pass

    def initBlock(self, blockID):
        pass

    def adjustEvolution(self):
        pass

    def finalize(self):
        pass

