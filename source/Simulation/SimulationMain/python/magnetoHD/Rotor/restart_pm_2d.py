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
    import flash.parm as p
#	Runtime parameters for the MHD Rotor problem.
#	Please also look at default.par for more runtime parameters in the object directory

#	Specific heats ratio
    p.gamma(1.4) 


#       Grid dimensionality and geometry
    p.geometry("cartesian") 


#       Size of computational volume
    p.xmin(0.) 
    p.xmax(1.) 
    p.ymin(0.) 
    p.ymax(1.) 
    p.xCtr(0.5) 
    p.yCtr(0.5) 
    p.zCtr(0.) 
    p.Radius(0.115) 


#       Boundary conditions
    p.xl_boundary_type("periodic") 
    p.xr_boundary_type("periodic") 
    p.yl_boundary_type("periodic") 
    p.yr_boundary_type("periodic") 


#       Simulation (grid, time, I/O) parameters
    p.run_comment("2D MHD Rotor problem") 
    p.log_file("rotor_mhd_2d.log") 
    p.basenm("rotor_mhd_2d_") 
    p.restart(True) 
    p.checkPointFileNumber(3) 
#p.plotFileNumber(1) 
    p.nend(1000000) 
    p.tmax(0.2) 
    p.cfl(0.8) 
    p.plot_var_1("dens") 

    p.convertToConsvdInMeshInterp(True) 
    p.checkpointFileIntervalTime(0.05) 
#p.checkpointFileIntervalStep(10) 



#	AMR parameters
#p.nblockx(1) 
#p.nblocky(1) 
    p.lrefine_min(1) 
    p.lrefine_max(6) 
    p.nrefs(2) 
    p.refine_var_1("dens") 
    p.refine_var_2("pres") 
    p.eintSwitch(1.e-6) 


#	DivB control switch
    p.killdivb(True) 

#	Flux Conservation for AMR
    p.flux_correct(True) 

## -------------------------------------------------------------##
##  SWITCHES SPECIFIC TO THE UNSPLIT STAGGERED MESH MHD SOLVER  ##
#	I. INTERPOLATION SCHEME:
    p.order(3) # Interpolation order (First/Second order)
    p.slopeLimiter("mc") # Slope limiters (minmod, mc, vanLeer, hybrid, limited)
    p.LimitedSlopeBeta(1.) # Slope parameter for the "limited" slope by Toro
    p.charLimiting(True) # Characteristic limiting vs. Primitive limiting
    p.use_steepening(True) 


#	II. MAGNETIC(B) AND ELECTRIC(E) FIELDS:
    p.E_modification(True) # High order algorithm for E-field construction
    p.energyFix(True) # Update magnetic energy using staggered B-fields
    p.ForceHydroLimit(False) # Pure Hydro Limit (B=0)
    p.prolMethod("balsara_prol") # Prolongation method (injecton_prol, balsara_prol)


#	III. RIEMANN SOLVERS:
    p.RiemannSolver("ROE") # Roe, HLL, HLLC, HLLD, LF
    p.shockInstabilityFix(False) # Carbuncle instability fix for the Roe solver
    p.entropy(False) # Entropy fix for the Roe solver
    p.EOSforRiemann(True) 


#	IV. STRONG SHOCK HANDELING SCHEME:
    p.shockDetect(False) # Shock Detect for numerical stability
## -------------------------------------------------------------##


#	The parameters below are only necessary for the Uniform Grid

#p.iGridSize(100) #defined as nxb * iprocs
#p.jGridSize(100) #defined as nyb * jprocs
#p.kGridSize(1) #defined as nzb * kprocs
    p.iProcs(1) #num procs in i direction
    p.jProcs(1) #num procs in j direction
    p.kProcs(1) #num procs in k direction

# When using UG, iProcs, jProcs and kProcs must be specified.
# These are the processors along each of the dimensions
# FIXEDBLOCKSIZE mode ::
#	When using fixed blocksize, iGridSize etc are redundant in
#	runtime parameters. These quantities are calculated as 
#	p.iGridSize(NXB*iprocs) 
#	p.jGridSize(NYB*jprocs) 
#	p.kGridSize(NZB*kprocs) 
# NONFIXEDBLOCKSIZE mode ::
#	iGridSize etc must be specified. They constitute the global
#	number of grid points in the physical domain without taking 
#	the guard cell into account. The local blocksize is calculated
#	as iGridSize/iprocs  etc.
