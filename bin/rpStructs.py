# data structues for generating runtime parameters in Config files

class RP:
    '''
    class to keep track of runtime parameters and produces a string to define them in a Config file

    PARAMETER parm rpType dfltVal allowedVals
    '''

    def __init__(self, name:str, parm: str, rpType: str, dfltVal='', allowedVals=''):

        types = ["REAL", "INTEGER", "BOOLEAN", "STRING"]

        self.parm = "%s_%s" % (name, parm)
        self.rpType = rpType.upper()
        if not self.rpType in types:
            raise ValueError("type %s not recognzied by setup" % self.rpType)
        self.dfltVal = dfltVal
        self.allowedVals = allowedVals

    def parmDef(self):
        pStr = "PARAMETER %s %s %s %s" % (self.parm, self.rpType, self.dfltVal, self.allowedVals)
        return pStr

class UHYPRE:
    '''
    class to hold relevant runtime parameters for the unified hypre API

        pde: 'LAPLACIAN' or 'CROSSDERIVS' to specify types of derivatives to expect
        nvars: number of variables to solve for in HYPRE
        **kwargs: key value pairs to replace the default value for the RP "key"
    '''

    def __init__(self, name:str, pde='LAPLACIAN', **kwargs):
        self.pde = pde
        self.name = "gr_hypre%s" % name
        self.iVar = 0

        pars = {}
        pars["SolverType"] = RP(self.name, "SolverType", 'STRING', '"HYPRE_PCG"', '[HYPRE_PCG,HYPRE_AMG,HYPRE_GMRES,HYPRE_BICGSTAB,HYPRE_SPLIT,hypre_pcg,hypre_amg,hypre_gmres,hypre_bicgstab,hypre_split]' )
        pars["PCType"]     = RP(self.name, "PCType", 'STRING', '"HYPRE_AMG"', '[HYPRE_NONE, HYPRE_ILU,HYPRE_AMG,HYPRE_PARASAILS,hypre_ilu,hypre_amg,hypre_parasails,hypre_none]' )
        pars["RelTol"]     = RP(self.name, "RelTol", 'REAL', '1.0e-8' )
        pars["AbsTol"]     = RP(self.name, "AbsTol", 'REAL',	'0.0' )
        pars["SolverAutoAbsTolFact"] = RP(self.name, "SolverAutoAbsTolFact", 'REAL',	'0.0' )
        pars["MinIter"] = RP(self.name, "MinIter", 'INTEGER', '0' )
        pars["MaxIter"] = RP(self.name, "MaxIter", 'INTEGER', '500' )
        pars["PrintSolveInfo"] = RP(self.name, "PrintSolveInfo", 'BOOLEAN', 'FALSE' )
        pars["InfoLevel"] = RP(self.name, "InfoLevel", 'INTEGER', '1' )
        pars["FloorType"] = RP(self.name, "FloorType", 'INTEGER', '0' )
        pars["Floor"] = RP(self.name, "Floor", 'REAL', '1.0e-12' )
        pars["Use2Norm"] = RP(self.name, "Use2Norm", 'BOOLEAN', 'FALSE' )
        pars["CfTol"] =	   RP(self.name, "CfTol", 'REAL',	       '0.0' )
        pars["RecomputeResidual"] =	RP(self.name, "RecomputeResidual", 'BOOLEAN',	'FALSE' )
        pars["RecomputeResidualP"] = RP(self.name, "RecomputeResidualP", 'INTEGER', '-1' )
        pars["RelChange"] =	RP(self.name, "RelChange", 'BOOLEAN',		'FALSE' )
        pars["SlopeLimType"] = RP(self.name, "SlopeLimType", 'STRING', '"HYPRESL_MC"', '[HYPRESL_MC,HYPRESL_MINMOD,HYPRESL_VANLEER,HYPRESL_NONE,hypresl_mc,hypresl_minmod,hypresl_vanleer,hypresl_none]' )

        for key, val in kwargs.items():
            if key in pars.keys():
                pars[key].dfltVal = val
            else:
                raise KeyError("")
        self.parms = pars

    def printParms(self):
        parms = []
        for parm, rp in self.parms.items():
            parms.append(rp.parmDef())
        return "\n".join(parms)


if __name__ == '__main__':
    test = UHYPRE('Mag', 'CROSSDERIVS', SolverType="'HYPRE_GMRES'")
    print(test.printParms())



