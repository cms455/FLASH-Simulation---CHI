############################################################
######            AL WIRE TEST PROBLEM                ######
######            Problem 1: Constant Resistivity     ######
######                                                ######
#  Author: Leland Ellison, Scott Davidson                  #
#                                                          #
#  Description:                                            #
#      Cylindrical MHD test problem with a conductor       #
#  on axis, constant resistivity, driven with a constant   #
#  current. Analytic solution for B(r, t) and T(r,t)       #
#  is available in terms of series of Bessel functions.    #
#  See python post-processing scripts.                     #
#                                                          #
#  Setup command:                                          #
#  ./setup magnetoHD/AlWire -auto -2d +cylindrical +pm4dev +usm
############################################################

def setupArgs():
    args = [
            '-auto',
            '-2d',
            '+cylindrical',
            '+pm4dev',
            '+usm',
            '+python'
            ]
    return args




def parms():
    import flash.parm as p

    p.run_comment("Testing mag diffusion + circuits")
    p.log_file("alwire.log")
    p.basenm("alwire_")
    p.unitsystem("none")

    ###########################
    #                         #
    #  USER SIM PARAMETERS    #
    #                         #
    ###########################
    def add_rp(name: str, val: int | float | bool):
        import flash.parm as p
        import flash.pyFlash4.RP as rp

        if hasattr(p, name):
            raise ValueError(f"Runtime parameter '{name}' already exists")

        if isinstance(val, int):
            rp_cls = rp.rpInt
        elif isinstance(val, float):
            rp_cls = rp.rpReal
        elif isinstance(val, bool):
            rp_cls = rp.rpLog
        else:
            raise ValueError(f"Cannot add runtime parameter with type {type(val)}")

        # add it to the runtime params linked list
        print(f'Adding: {name} = {val}')
        rp.add(name, val)
        print(f'Adding: {name} to flash.parm')
        # add to the flash.parm namespace
        setattr(p, name, rp_cls(name))

    # InitBlock params
    add_rp("probType", 1)
    add_rp("sim_rWire", 0.1)
    add_rp("sim_densWire", 2.7)
    add_rp("sim_densVac", 1e-6)

    ###########################
    #                         #
    #     TIME PARAMETERS     #
    #                         #
    ###########################
    p.tmax(5e-6) # stop time in s
    p.dtmin(1.0e-15) # minimum timestep in s
    p.dtinit(1.0e-13) # Initial timestep in s
    p.dtmax(5e-8) # Maximum allowable timestep in us
    p.nend(1000000) # Maximum number of steps to take
    p.tstep_change_factor(2.0) # Maximum timestep changes
    p.cfl(0.3) # dt_hydro multiplier
    ## Timestep multipliers
    p.dt_diff_factor(1.e20) # Set large for implicit

    ##########################
    #                        #
    #     I/O PARAMETERS     #
    #                        #
    ##########################

    ### Checkpoint Options  ###
    p.checkpointFileIntervalTime(1e-6)
    #p.checkpointFileIntervalStep(1)

    ### Plot Options ###
    p.plotFileNumber(0)
    #p.plotFileIntervalStep(100)
    p.plotFileIntervalTime(1e-6)
    p.plot_var_1("dens")
    p.plot_var_2("magz")
    p.plot_var_3("temp")
    p.plot_var_4("pres")
    p.plot_var_5("cury")

    ### Restart Options ###
    p.restart(False)
    #p.checkpointFileNumber(0)

    ###########################
    #                         #
    #     MESH PARAMETERS     #
    #                         #
    ###########################
    p.geometry("cylindrical")

    # Domain size:
    p.xmin(0.0) # radial direction
    p.xmax(0.15)
    p.ymin(0.0) # axial direction
    p.ymax(0.1)

    # AMR settings
    p.nblockx(16) # total blocks in x direction - Level 1
    p.nblocky(16) # total blocks in y direction - Level 1
    p.lrefine_min(1)
    p.lrefine_max(1)
    p.nrefs(100) # Evaluate refinement criteria every nrefs cycles
    p.refine_var_1("magz")
    p.eintSwitch(0.0)
    p.flux_correct(True) # AMR Flux conservation

    ############################
    #                          #
    #     HYDRO PARAMETERS     #
    #                          #
    ############################
    p.useHydro(False) # false to turn off hydro motion

    # Hydro boundary conditions:
    p.xl_boundary_type("axisymmetric")
    p.xr_boundary_type("circuit")
    p.yl_boundary_type("periodic")
    p.yr_boundary_type("periodic")
    p.zl_boundary_type("outflow")
    p.zr_boundary_type("outflow")

    ##########################
    #                        #
    #     EOS PARAMETERS     #
    #                        #
    ##########################
    p.eosModeInit("dens_temp")
    p.hy_eosModeGc("dens_temp")
    p.eos_singlespeciesa(1.0)
    p.eos_singlespeciesz(1.0)
    p.smallt(1.E-10)
    p.smallx(1.E-10)
    p.smlrho(1.E-7)
    #	Specific heats ratio
    p.gamma(1.66666666666666667)

    p.vacu_minTemp(273.)
    p.vacu_maxTemp(11606.)

    ##########################
    #                        #
    #     MHD PARAMETERS     #
    #                        #
    ##########################

    #	DivB control switch
    p.killdivb(True)
    # Resistivity
    p.useDiffuse(True)
    p.useMagneticResistivity(True)
    p.useMagHarmonicAvg(True)
    p.resistivitySolver("implicit")
    p.resistivityForm("perpendicular")
    p.res_useVac(True)
    p.res_vacuumModel("dens")
    p.res_vacDens(1.E-3)
    p.res_vacRes(1.E8)
    p.resistivity(222.5)
    p.res_mt_materialModel("Constant")
    p.diff_useQOhmEdgeMethod(True)
    p.diff_magThetaImplct(1.0)
    p.diff_magFlMode("fl_none")
    p.diff_magFlCoef(1.0)
    p.diff_magzXlBoundaryType("neumann")
    p.diff_magzXrBoundaryType("circuit")
    p.diff_magzYlBoundaryType("neumann")
    p.diff_magzYrBoundaryType("neumann")
    p.diff_magzZlBoundaryType("neumann")
    p.diff_magzZrBoundaryType("neumann")

    p.gr_hypreMag_SolverType("HYPRE_GMRES")
    p.gr_hypreMag_MaxIter(1000)
    p.gr_hypreMag_reltol(1.e-10)
    p.gr_hypreMag_Floor(0.0)

    p.conserveAngField(True) # Required for hy_fullSpecMsFluxHandling+MHD
    p.conserveAngMom(False)

    p.circ_currFile("current_prob1.dat")
