def setupArgs():
    args = [
            '-auto',
            '-1d',
            '+uhd',
            '+pm4dev',
            '+python'
            ]
    return args


#	Runtime parameters for the Sod shock-tube problem.

#	Parameters for initial model

#		Density, pressure, and velocity on either side of interface

def parms():
    import flash.parm as p
    p.eosModeInit("dens_pres") 
#		Gas ratio of specific heats

    p.gamma(1.4) 

#	Computational volume parameters

#		Grid dimensionality and geometry

    p.geometry("cartesian") 

#		Size of computational volume

    p.xmin(0.) 
    p.xmax(1.) 
    p.ymin(0.) 
    p.ymax(1.) 

#		Boundary conditions

    p.xl_boundary_type("outflow") 
    p.xr_boundary_type("outflow") 

    p.yl_boundary_type("outflow") 
    p.yr_boundary_type("outflow") 


#	Simulation (grid, time, I/O) parameters

    p.cfl(0.8) 
    p.basenm("sod_") 
    p.restart(False) 

#	checkpoint file output parameters
    p.checkpointFileIntervalTime(0.2) 
    p.checkpointFileIntervalStep(0) 
    p.checkpointFileNumber(0) 

#	plotfile output parameters
    p.plotfileIntervalTime(0.) 
    p.plotfileIntervalStep(0) 
    p.plotfileNumber(0) 

    p.nend(1000) 
    p.tmax(.2) 

    p.run_comment("Sod problem, diagonal direction") 
    p.log_file("sod.log") 
    p.eintSwitch(1.e-4) 


    p.plot_var_1("dens") 
    p.plot_var_2("pres") 
    p.plot_var_3("temp") 

#    AMR refinement parameters  
    p.lrefine_max(6) 
    p.refine_var_1("dens") 

# These parameters are used only for the uniform grid


#p.iGridSize(8) #defined as nxb * iprocs
#p.jGridSize(8) 
#p.kGridSize(1) 
    p.iProcs(1) #number or procs in the i direction	
    p.jProcs(1) 
    p.kProcs(1) 

# When using UG, iProcs, jProcs and kProcs must be specified.
# These are the processors along each of the dimensions
#FIXEDBLOCKSIZE mode ::
# When using fixed blocksize, iGridSize etc are redundant in
# runtime parameters. These quantities are calculated as 
# p.iGridSize(NXB*iprocs) 
# p.jGridSize(NYB*jprocs) 
# p.kGridSize(NZB*kprocs) 
#NONFIXEDBLOCKSIZE mode ::
# iGridSize etc must be specified. They constitute the global
# number of grid points in the physical domain without taking 
# the guard cell into account. The local blocksize is calculated
# as iGridSize/iprocs  etc.
     

## -------------------------------------------------------------##
##  SWITCHES SPECIFIC TO THE UNSPLIT HYDRO SOLVER               ##
#	I. INTERPOLATION SCHEME:
    p.order(2) # Interpolation order (first/second/third/fifth order)
    p.slopeLimiter("mc") # Slope limiters (minmod, mc, vanLeer, hybrid, limited)
    p.LimitedSlopeBeta(1.) # Slope parameter for the "limited" slope by Toro
    p.charLimiting(True) # Characteristic limiting vs. Primitive limiting

    p.use_avisc(False) # use artificial viscosity (originally for PPM)
#p.cvisc(0.1) # coefficient for artificial viscosity
    p.use_flattening(False) # use flattening (dissipative) (originally for PPM)
    p.use_steepening(False) # use contact steepening (originally for PPM)
    p.use_upwindTVD(False) # use upwind biased TVD slope for PPM (need nguard=6)

#	II. RIEMANN SOLVERS:
    p.RiemannSolver("Roe") # Roe, HLL, HLLC, LLF, Marquina
    p.entropy(False) # Entropy fix for the Roe solver

    p.hy_fPresInMomFlux(1.0) # Part of pressure gradient term in momentum equation to include in momentum fluxes

#	III. STRONG SHOCK HANDELING SCHEME:
    p.shockDetect(False) # Shock Detect for numerical stability
## -------------------------------------------------------------##

## ---------------------------------------------------------------##
##  SWITCHES SPECIFIC TO THE SUPER-TIME-STEPPING (STS) ALGORITHM  ##
##  NOTE: For details on using STS runtime parameters, please     ##
##        refer to user's guide (Driver chapter).                 ##
    p.useSTS(False) 
    p.nstepTotalSTS(5) 
    p.nuSTS(0.2) 
## ---------------------------------------------------------------##
