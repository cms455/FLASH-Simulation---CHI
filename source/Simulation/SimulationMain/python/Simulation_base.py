class pySimulation:

    def __init__(self):
        pass

    def init(self):
        '''
        This function binds to `Simulation_init.F90` and is called
        durring FLASH's initialization as the last unit.
        '''
        pass

    def initBlock(self, blockID):
        '''
        This function is responsible for initializing all the grid data on the block `blockID`. The
        pyFlash4.Grid.Block API provides patterns for accessing the block data.

            Parameters:
                blockID (int): id of current block

            Returns:
                after return EoS will be called on the CENTER variables using mode given by the
                runtime parameter `eosModeInit`
        '''
        pass

    def adjustEvolution(self):
        '''
        This function is called at the very beginning of every time step. Can be used to modify the simulation.

        The pyFlash4.Grid.BlockList API provides patterns for accessing the block data
        '''
        pass

    def finalize(self):
        '''
        Called at the very end of the FLASH simulation. Use this for any final housekeeping.
        '''
        pass

    def bcILO(self, bcRegion):
        '''
        Implements the `USER` defined boundary condition on the ILO face.

        See the pyFlash4.Grid.bcRegion API
        '''
        raise RuntimeError("Error: user boundary condition not implemented for bcILO")

    def bcIHI(self, bcRegion):
        '''
        Implements the `USER` defined boundary condition on the IHI face.

        See the pyFlash4.Grid.bcRegion API
        '''
        raise RuntimeError("Error: user boundary condition not implemented for bcIHI")

    def bcJLO(self, bcRegion):
        '''
        Implements the `USER` defined boundary condition on the JLO face.

        See the pyFlash4.Grid.bcRegion API
        '''
        raise RuntimeError("Error: user boundary condition not implemented for bcJLO")

    def bcJHI(self, bcRegion):
        '''
        Implements the `USER` defined boundary condition on the JHI face.

        See the pyFlash4.Grid.bcRegion API
        '''
        raise RuntimeError("Error: user boundary condition not implemented for bcJHI")

    def bcKLO(self, bcRegion):
        '''
        Implements the `USER` defined boundary condition on the KLO face.

        See the pyFlash4.Grid.bcRegion API
        '''
        raise RuntimeError("Error: user boundary condition not implemented for bcKLO")

    def bcKHI(self, bcRegion):
        '''
        Implements the `USER` defined boundary condition on the KHI face.

        See the pyFlash4.Grid.bcRegion API
        '''
        raise RuntimeError("Error: user boundary condition not implemented for bcKHI")
