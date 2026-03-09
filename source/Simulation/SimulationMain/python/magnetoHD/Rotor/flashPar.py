def setupArgs():
    args =  [
                   '-2d',
                   '-auto',
                   '+usm',
                   '+pm4dev',
                   '+python'
                   ]
    return args

def parms():
    import flash.parm as parm
#	Runtime parameters for the MHD Rotor problem.
#	Please also look at default.par for more runtime parameters in the object directory

#	Specific heats ratio
    parm.gamma(1.4) 


#       Grid dimensionality and geometry
    parm.geometry("cartesian") 


#       Size of computational volume
    parm.xmin(0.) 
    parm.xmax(1.) 
    parm.ymin(0.) 
    parm.ymax(1.) 
    parm.xCtr(0.5) 
    parm.yCtr(0.5) 
    parm.zCtr(0.) 
    parm.Radius(0.115) 


##       Boundary conditions
    parm.xl_boundary_type("periodic") 
    parm.xr_boundary_type("periodic") 
    parm.yl_boundary_type("periodic") 
    parm.yr_boundary_type("periodic") 


#       Simulation (grid, time, I/O) parameters
    parm.run_comment("2D MHD Rotor problem") 
    parm.log_file("rotor_mhd_2d.log") 
    parm.basenm("rotor_mhd_2d_") 
    # parm.restart(False) 
    # parm.useHydro(True)
#parm.checkPointFileNumber(1) 
#parm.plotFileNumber(1) 
#parm.particleFileNumber(0) 
    parm.nend(10000) 
    parm.tmax(0.15) 
    parm.cfl(0.8) 
    parm.plot_var_1("dens") 

    parm.convertToConsvdInMeshInterp(True) 
    parm.checkpointFileIntervalTime(0.05) 
#parm.checkpointFileIntervalStep(10) 
#parm.particleFileIntervalTime(0.05) 
#parm.particleFileIntervalStep(0) 

#	Particles
    parm.pt_numX(5) 
    parm.pt_numY(5) 
    parm.pt_numZ(5) 
    parm.pt_maxPerProc(1000) 


#	AMR parameters
#parm.nblockx(1) 
#parm.nblocky(1) 
    parm.lrefine_min(1) 
    parm.lrefine_max(3) 
    parm.nrefs(2) 
    parm.refine_var_1("dens") 
    parm.refine_var_2("pres") 
    parm.eintSwitch(1.e-6) 


#	DivB control switch
    parm.killdivb(True) 

#	Flux Conservation for AMR
    parm.flux_correct(True) 


## -------------------------------------------------------------##
##  SWITCHES SPECIFIC TO THE UNSPLIT STAGGERED MESH MHD SOLVER  ##
#	I. INTERPOLATION SCHEME:
    parm.order(3) # Data reconstruction order[1st(1st order Godunov),2nd(MUSCL-Hancock),3rd(PPM),5th(WENO)]
    parm.slopeLimiter("mc") # Slope limiters (minmod, mc, vanLeer, hybrid, limited)
    parm.LimitedSlopeBeta(1.) # Slope parameter for the "limited" slope by Toro
    parm.charLimiting(True) # Characteristic limiting vs. Primitive limiting

    parm.use_avisc(False) # use artificial viscosity (originally for PPM)
    parm.cvisc(0.1) # coefficient for artificial viscosity
    parm.use_flattening(False) # use flattening (dissipative) (originally for PPM)
    parm.use_steepening(False) # use contact steepening (originally for PPM)
    parm.use_upwindTVD(False) # use upwind biased TVD slope for PPM (need nguard=6)

#	II. MAGNETIC(B) AND ELECTRIC(E) FIELDS:
    parm.E_modification(True) # High order algorithm for E-field construction
    parm.energyFix(True) # Update magnetic energy using staggered B-fields
    parm.ForceHydroLimit(False) # Pure Hydro Limit (B=0)
    parm.prolMethod("injection_prol") # Prolongation method (injecton_prol, balsara_prol)


#	III. RIEMANN SOLVERS:
    parm.RiemannSolver("Roe") # Roe, HLL, HLLC, HLLD, LLF, Marquina
    parm.entropy(False) # Entropy fix for the Roe solver
    parm.EOSforRiemann(False) # Call EOS in Riemann flux calculations

#	IV. STRONG SHOCK HANDELING SCHEME:
    parm.shockDetect(False) # Shock Detect for numerical stability
## -------------------------------------------------------------##

## ---------------------------------------------------------------##
##  SWITCHES SPECIFIC TO THE SUPER-TIME-STEPPING (STS) ALGORITHM  ##
##  NOTE: For details on using STS runtime parameters, please     ##
##        refer to user's guide (Driver chapter).                 ##
    parm.useSTS(False) 
    parm.nstepTotalSTS(5) 
    parm.nuSTS(0.2) 
## ---------------------------------------------------------------##

#	The parameters below are only necessary for the Uniform Grid

#parm.iGridSize(100) #defined as nxb * iprocs
#parm.jGridSize(100) #defined as nyb * jprocs
#parm.kGridSize(1) #defined as nzb * kprocs
    parm.iProcs(1) #num procs in i direction
    parm.jProcs(1) #num procs in j direction
    parm.kProcs(1) #num procs in k direction

# When using UG, iProcs, jProcs and kProcs must be specified.
# These are the processors along each of the dimensions
# FIXEDBLOCKSIZE mode ::
#	When using fixed blocksize, iGridSize etc are redundant in
#	runtime parameters. These quantities are calculated as 
#	parm.iGridSize(NXB*iprocs) 
#	parm.jGridSize(NYB*jprocs) 
#	parm.kGridSize(NZB*kprocs) 
# NONFIXEDBLOCKSIZE mode ::
#	iGridSize etc must be specified. They constitute the global
#	number of grid points in the physical domain without taking 
#	the guard cell into account. The local blocksize is calculated
#	as iGridSize/iprocs  etc.

