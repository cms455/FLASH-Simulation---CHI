def setupArgs():
    args = [
            '-auto',
            '-2d',
            '+uhd',
            '+pm4dev',
            '+python'
            ]
    return args
#	Runtime parameters for the Sedov explosion problem.

#	Parameters for initial model

#		Ambient pressure and density, explosion energy, initial
#		radius of perturbation, and location of explosion center
def parms():
    import flash.parm as p

    p.sim_pAmbient(1.E-5) 
    p.sim_rhoAmbient(1.) 
    p.sim_expEnergy(1.) 
    p.sim_rInit(0.013671875) 
    p.sim_xctr(0.5) 
    p.sim_yctr(0.5) 
    p.sim_zctr(0.5) 

# Specify file from which to read initial / analytical profile, or "/dev/null" for none:
    p.sim_profFileName("/dev/null") 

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
    p.zmin(0.) 
    p.zmax(1.) 

#		Boundary conditions


    p.xl_boundary_type("outflow") 
    p.xr_boundary_type("outflow") 

    p.yl_boundary_type("outflow") 
    p.yr_boundary_type("outflow") 

    p.zl_boundary_type("outflow") 
    p.zr_boundary_type("outflow") 





#	Simulation time, I/O  parameters

    p.cfl(0.8) 
    p.basenm("sedov_") 
    p.restart(False) 


#	checkpoint file output parameters
    p.checkpointFileIntervalTime(0.01) 
    p.checkpointFileIntervalStep(0) 
    p.checkpointFileNumber(0) 

#	plotfile output parameters
    p.plotfileIntervalTime(0.) 
    p.plotfileIntervalStep(0) 
    p.plotfileNumber(0) 

    p.nend(10000) 
    p.tmax(0.05) 

    p.run_comment("Sedov explosion") 
    p.log_file("sedov.log") 
    p.eintSwitch(1.e-4) 

    p.plot_var_1("dens") 
    p.plot_var_2("pres") 
    p.plot_var_3("temp") 

#  Adaptive Grid refinement parameters

    p.lrefine_max(6) 
    p.refine_var_1("dens") 
    p.refine_var_2("pres") 


# Uniform Grid specific parameters 
# see note below for more explanation

#p.iGridSize(8) #global number of gridpoints along x, excluding gcells
#p.jGridSize(8) #global number of gridpoints along y, excluding gcells
#p.kGridSize(1) 
    p.iProcs(1) #num procs in i direction
    p.jProcs(1) #num procs in j direction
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
    p.order(3) # Interpolation order (first/second/third/fifth order)
    p.slopeLimiter("mc") # Slope limiters (minmod, mc, vanLeer, hybrid, limited)
    p.LimitedSlopeBeta(1.) # Slope parameter for the "limited" slope by Toro
    p.charLimiting(True) # Characteristic limiting vs. Primitive limiting

    p.use_avisc(True) # use artificial viscosity (originally for PPM)
    p.cvisc(0.1) # coefficient for artificial viscosity
    p.use_flattening(False) # use flattening (dissipative) (originally for PPM)
    p.use_steepening(False) # use contact steepening (originally for PPM)
    p.use_upwindTVD(False) # use upwind biased TVD slope for PPM (need nguard=6)

#	II. RIEMANN SOLVERS:
    p.RiemannSolver("Roe") # Roe, HLL, HLLC, LLF, Marquina
    p.entropy(False) # Entropy fix for the Roe solver

#	III. STRONG SHOCK HANDLING SCHEME:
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
