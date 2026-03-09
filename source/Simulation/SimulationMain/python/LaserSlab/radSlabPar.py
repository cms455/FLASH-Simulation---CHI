def setupArgs():
    args = [
            '-auto',
            '-2d',
            '+cylindrical',
            '-nxb=16',
            '-nyb=16',
            '+hdf5typeio',
            'species=cham,targ',
            '+mtmmmt',
            '+uhd3t',
            '+mgd',
            'mgd_meshgroups=6',
            '+python'
            ]
    return args


def parms():
    import flash.parm as p
    p.run_comment("3D RadSlab Example Simulation") 
    p.log_file("radslab.log") 
    p.basenm("radslab_") 
    p.sim_radSlab(True)
    p.useEnergyDeposition(False) 


# This particular parfile is used as an example parfile.

# Setup options for this example simulation are:
# ./setup -auto RadSlab -3d +pm4dev +hdf5typeio 
#         p.-nxb(16) -nyb=16 -nzb=16 +mtmmmt +mgd 
#         +uhd3t species=cham,targ mgd_meshgroups=6

#########################
#   OUTPUT PARAMETERS   #
#########################

### Checkpoint Options  ###
    p.checkpointFileIntervalTime(1.0) 
    p.checkpointFileIntervalStep(10) 

### Plot Options ###
    p.plotFileNumber(0) 
    p.plotFileIntervalStep(10) 
    p.plot_var_1("dens") 
    p.plot_var_2("tele") 
    p.plot_var_3("tion") 
    p.plot_var_4("trad") 
    p.plot_var_5("ye  ") 
    p.plot_var_6("sumy") 

### Restart Options ###
    p.restart(False) 
    p.checkpointFileNumber(0) 

########################################
#                                      #
#     RADIATION/OPACITY PARAMETERS     #
#                                      #
########################################
    p.rt_useMGD(True) 
    p.rt_mgdNumGroups(6) 
    p.rt_mgdBounds_1(1.0e-01) 
    p.rt_mgdBounds_2(1.0e+00) 
    p.rt_mgdBounds_3(1.0e+01) 
    p.rt_mgdBounds_4(1.0e+02) 
    p.rt_mgdBounds_5(1.0e+03) 
    p.rt_mgdBounds_6(1.0e+04) 
    p.rt_mgdBounds_7(1.0e+05) 
    p.rt_mgdFlMode("fl_harmonic") 
    p.rt_mgdFlCoef(1.0) 

    p.sim_radSourceType(0) # type of radiation source (0=constant, 1=Gaussian)
    p.sim_radSourceTMax(500.) # max radiation temperature of source at domain boundary (eV)
    p.sim_radSourceTMin(1.) # min radiation temperature of source at domain boundary (eV)
    p.sim_radSourceStart(0.) # time for radiation source to start
    p.sim_radSourceStop(1.e99) # time for radiation source to stop
    p.sim_radSourcePeak(1.e-12) # time at which radiation source Gaussian peaks
    p.sim_radSourceFWHM(10.e-12) # fwhm of radiation source Gaussian


    p.rt_mgdXlBoundaryType("reflecting") 
    p.rt_mgdXrBoundaryType("reflecting") 
    p.rt_mgdYlBoundaryType("dirichlet") 
    p.rt_mgdYrBoundaryType("reflecting") 
    p.rt_mgdZlBoundaryType("reflecting") 
    p.rt_mgdZrBoundaryType("reflecting") 

    p.useOpacity(True) 

### SET CHAMBER (HELIUM) OPACITY OPTIONS ###
    p.op_chamAbsorb("op_tabpa") 
    p.op_chamEmiss("op_tabpe") 
    p.op_chamTrans("op_tabro") 
    p.op_chamFileType("ionmix4") 
    p.op_chamFileName("he-imx-005.cn4") 

### SET TARGET (ALUMINUM) OPACITY OPTIONS ###
    p.op_targAbsorb("op_tabpa") 
    p.op_targEmiss("op_tabpe") 
    p.op_targTrans("op_tabro") 
    p.op_targFileType("ionmix4") 
    p.op_targFileName("al-imx-003.cn4") 


### Conduction parameters ###
    p.useDiffuse(True) 
    p.useConductivity(True) 
    p.diff_useEleCond(True) 
    p.diff_eleFlMode("fl_larsen") 
    p.diff_eleFlCoef(0.06) 
    p.diff_thetaImplct(1.0) 

    p.diff_eleXlBoundaryType("neumann") 
    p.diff_eleXrBoundaryType("neumann") 
    p.diff_eleYlBoundaryType("vacuum") 
    p.diff_eleYrBoundaryType("neumann") 
    p.diff_eleZlBoundaryType("neumann") 
    p.diff_eleZrBoundaryType("neumann") 

### Heat-Exchange parameters ###
    p.useHeatexchange(True) 

### Material and EOS parameters ###
    p.eosModeInit("dens_temp_gather") 
    p.eosMode("dens_ie_recal_gather") 
    p.smallt(1.0) 
    p.smallx(1.0e-99) 
    p.eos_useLogTables(False) 

############################
#                          #
#     HYDRO PARAMETERS     #
#                          #
############################

# Use second order hybrid solver with minmod slope limiter. This
# essentially eliminates any Carbuncle instability.
     
    p.order(3) # Interpolation order (first/second/third/fifth order)
    p.slopeLimiter("mc") # Slope limiters (minmod, mc, vanLeer, hybrid, limited)
    p.LimitedSlopeBeta(1.) # Slope parameter for the "limited" slope by Toro
    p.charLimiting(True) # Characteristic limiting vs. Primitive limiting
    p.use_avisc(True) # use artificial viscosity (originally for PPM)
    p.cvisc(0.1) # coefficient for artificial viscosity
    p.use_flattening(False) # use flattening (dissipative) (originally for PPM)
    p.use_steepening(False) # use contact steepening (originally for PPM)
    p.use_upwindTVD(False) # use upwind biased TVD slope for PPM (need nguard=6)
    p.RiemannSolver("hllc") # Roe, HLL, HLLC, LLF, Marquina, hybrid
    p.entropy(False) # Entropy fix for the Roe solver
    p.shockDetect(False) # Shock Detect for numerical stability

    p.gr_hypreSolverType("HYPRE_PCG") 

# Hydro boundary conditions:
    p.xl_boundary_type("reflect") 
    p.xr_boundary_type("reflect") 
    p.yl_boundary_type("outflow") 
    p.yr_boundary_type("outflow") 
    p.zl_boundary_type("reflect") 
    p.zr_boundary_type("reflect") 


##########################
#   INITIAL CONDITIONS   #
##########################

    p.sim_targetRadius(200.0e-04) 
    p.sim_targetHeight(40.0e-04) 
    p.sim_vacuumHeight(20.0e-04) 

# Target material defaults set for Aluminum at room temperature:
    p.sim_rhoTarg(2.7) 
    p.sim_teleTarg(290.11375) 
    p.sim_tionTarg(290.11375) 
    p.sim_tradTarg(290.11375) 
    p.ms_targA(26.9815386) 
    p.ms_targZ(13.0) 
    p.ms_targZMin(0.02) 
    p.eos_targEosType("eos_tab") 
    p.eos_targSubType("ionmix4") 
    p.eos_targTableFile("al-imx-003.cn4") 

# Chamber material defaults set for Helium at pressure 1.6 mbar:
    p.sim_rhoCham(1.0e-05) 
    p.sim_teleCham(290.11375) 
    p.sim_tionCham(290.11375) 
    p.sim_tradCham(290.11375) 
    p.ms_chamA(4.002602) 
    p.ms_chamZ(2.0) 
    p.eos_chamEosType("eos_tab") 
    p.eos_chamSubType("ionmix4") 
    p.eos_chamTableFile("he-imx-005.cn4") 

#######################
#   TIME PARAMETERS   #
#######################
    p.tstep_change_factor(1.10) 
    p.cfl(0.4) 
    p.dt_diff_factor(1.0e+100) # Disable diffusion dt
    p.rt_dtFactor(0.02) 
    p.hx_dtFactor(1.0e+100) 
    p.tmax(3.0e-09) 
    p.dtmin(1.0e-16) 
    p.dtinit(1.0e-15) 
    p.dtmax(3.0e-09) 
    p.nend(200) 


#######################
#   MESH PARAMETERS   #
#######################

    p.geometry("cartesian") 

# Domain size:
    p.xmin(-40.0e-04) 
    p.xmax(40.0e-04) 
    p.ymin(0.0e-04) 
    p.ymax(40.0e-04) 
    p.zmin(-40.0e-04) 
    p.zmax(40.0e-04) 

# NOFBS options:
    p.iProcs(1) 
    p.jProcs(1) 
    p.kProcs(1) 

# Total number of blocks:
    p.nblockx(2) 
    p.nblocky(1) 
    p.nblockz(2) 

    p.lrefine_max(1) 
    p.lrefine_min(1) 
    p.refine_var_1("dens") 
    p.refine_var_2("tele") 


