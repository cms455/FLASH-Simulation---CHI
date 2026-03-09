def setupArgs():
    args = [
                '-2d',
                '-auto',
                '+uhd',
                '+pm4dev',
                '+python'
            ]
    return args

def parms():
    import flash.parm as p
#	Runtime parameters for the Woodward-Colella Double Mach Reflection problem.
#		Gas ratio of specific heats
    p.gamma(1.4) 
    # p.eosModeInit("dens_pres")


#		Computational volume parameters
#		Grid dimensionality and geometry
    p.geometry("cartesian") 


#		Size of computational volume
    p.xmin(0.) 
    p.xmax(4.) 
    p.ymin(0.) 
    p.ymax(1.0) 


#		Boundary conditions
    p.xl_boundary_type("user") 
    p.xr_boundary_type("outflow") 
    p.yl_boundary_type("user") 
    p.yr_boundary_type("user") 


#	Simulation (grid, time, I/O) parameters
    p.cfl(0.8) 
    p.basenm("dmr_") 
    p.restart(False) 


#	checkpoint file output parameters
    p.checkpointFileIntervalTime(0.025) 
    p.checkpointFileIntervalStep(0) 
    p.checkpointFileNumber(0) 


#	plotfile output parameters
    p.plotfileIntervalTime(0.) 
    p.plotfileIntervalStep(0) 
    p.plotfileNumber(0) 

    p.nend(100000) 
    p.tmax(.25) 
    p.run_comment("Double Mach Reflection problem, diagonal direction") 
    p.log_file("DMR.log") 
    p.eintSwitch(1.e-4) 

    p.plot_var_1("dens") 
    p.plot_var_2("pres") 
    p.plot_var_3("temp") 


#    AMR refinement parameters  
    p.lrefine_max(5) 
    p.lrefine_min(4)
    p.refine_var_1("dens") 
    p.refine_var_2("pres") 
    p.nblockx(4) 
    p.nblocky(1) 

# These parameters are used only for the uniform grid
    p.iGridSize(400) #defined as nxb * iprocs
    p.jGridSize(100) 
#p.kGridSize(1) 
    p.iProcs(4) #number or procs in the i direction	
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
    p.order(2) # Interpolation order (First/Second/Third/Fifth order)
    p.use_steepening(False) # Contact steepening for the third order PPM
    p.slopeLimiter("mc") # Slope limiters (minmod, mc, vanLeer, hybrid, limited)
    p.LimitedSlopeBeta(1.) # Slope parameter for the "limited" slope by Toro
    p.charLimiting(True) # Characteristic limiting vs. Primitive limiting


#	II. RIEMANN SOLVERS:
    p.RiemannSolver("hllc") # Roe, HLL, HLLC, LF
    p.shockInstabilityFix(False) # Carbuncle instability fix for the Roe solver


#	III. STRONG SHOCK HANDELING SCHEME:
    p.shockDetect(False) # Shock Detect for numerical stability
## -------------------------------------------------------------##
