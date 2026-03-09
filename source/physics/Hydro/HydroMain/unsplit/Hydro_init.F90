!!****if* source/physics/Hydro/HydroMain/unsplit/Hydro_init
!!
!! NAME
!!
!!  Hydro_init
!!
!!
!! SYNOPSIS
!!
!!  Hydro_init()
!!  
!!
!! DESCRIPTION
!! 
!!  This routine initializes unit scope variables which are typically the runtime parameters.
!!  The routine must be called once by Driver_initFlash.F90 first. Calling multiple
!!  times will not cause any harm but is unnecessary.
!!
!! ARGUMENTS
!!
!!
!!***

Subroutine Hydro_init()

#include "constants.h"
#include "Flash.h"
#include "UHD.h"

  use Hydro_data
  use Driver_interface,            ONLY : Driver_abortFlash, Driver_getMype, &
                                          Driver_getNumProcs,    &
                                          Driver_getComm
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get, &
                                          RuntimeParameters_mapStrToInt
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Logfile_interface,           ONLY : Logfile_stampMessage, &
                                          Logfile_stampVarMask, &
                                          Logfile_stamp
  use Grid_interface,              ONLY : Grid_setFluxHandling, &
                                          Grid_getBlkIndexLimits
  use IO_interface,                ONLY : io_getScalar
  use hy_memInterface,             ONLY :  hy_memScratchInitialize
  use hy_uhd_interface,            ONLY : hy_uhd_initGP !, hy_uhd_counterGP_init

#ifdef MAGNETIC_RESISTIVITY
  use MagneticResistivity_data, ONLY : res_onlySHZ
#endif

  implicit none

  character(len=MAX_STRING_LENGTH) :: str
  character(len=MAX_STRING_LENGTH) :: flmode_str
  character(len=MAX_STRING_LENGTH) :: resString
  integer :: i
  logical :: threadBlockListBuild, threadWithinBlockBuild
  integer, dimension(LOW:HIGH,MDIM) :: blkLimits,blkLimitsGC
  logical :: useViscosity, useExplicitViscosity, useConductivity
  

  ! Everybody should know these
  call Driver_getMype(MESH_COMM,hy_meshMe)
  call Driver_getNumProcs(MESH_COMM,hy_meshNumProcs)
  call Driver_getComm(GLOBAL_COMM,hy_globalComm)

  call RuntimeParameters_get("useHydro",hy_useHydro) !!DEV: not yet systematically honored

  call RuntimeParameters_get("cfl", hy_cfl)
  hy_cfl_original = hy_cfl

  call RuntimeParameters_get("restart", hy_restart)
  if (hy_restart) then
     call IO_getScalar("dt", hy_dt)
     hy_dtmin = hy_dt
  else
     hy_dtmin = HUGE(1.0)
  endif


  call RuntimeParameters_get("UnitSystem",          hy_units)
  call RuntimeParameters_get("order",               hy_order)
  if (hy_order == 4 .or. hy_order == 5) then
     call RuntimeParameters_get("wenoMethod",       hy_wenoMethod_str)
     if(trim(hy_wenoMethod_str) == "weno5" .or. &
          trim(hy_wenoMethod_str) == "WENO5") then
        hy_wenoMethod = WENO5
     elseif(trim(hy_wenoMethod_str) == "wenoz" .or. &
          trim(hy_wenoMethod_str) == "WENOZ") then
        hy_wenoMethod = WENOZ
     endif
  endif

  call RuntimeParameters_get("hy_3Torder",          hy_3Torder)
  if (hy_3Torder == -1) hy_3Torder = hy_order
  call RuntimeParameters_get("transOrder",          hy_transOrder)
  hy_useVaryingCFL = .false.
  call RuntimeParameters_get("use_hybridOrder",     hy_useHybridOrder)
  if (hy_useHybridOrder) hy_useVaryingCFL = .true.
  call RuntimeParameters_get("hybridOrderKappa",    hy_hybridOrderKappa)
  call RuntimeParameters_get("PosKappa1",    hy_PosKappa1)
  call RuntimeParameters_get("PosKappa2",    hy_PosKappa2)

#ifdef BDRY_VAR
  if (.not. hy_useVaryingCFL) hy_useVaryingCFL = .true.
#endif

#ifdef FLASH_GRID_PARAMESH
  if ((NGUARD > 4) .and. (NXB < 2*NGUARD)) then
     call Driver_abortFlash&
          ("[Hydro_init]: Hydro requires larger NXB, etc. for the given number of guardcells.")
  endif
#endif

  call RuntimeParameters_get("entropy",             hy_entropy)
  call RuntimeParameters_get('entropyFixMethod',    hy_entropyFixMethod_str)
  call RuntimeParameters_get("charLimiting",        hy_charLimiting)
  call RuntimeParameters_get("eintSwitch",          hy_eswitch)
  call RuntimeParameters_get("slopeLimiter",        hy_limiter_str)
  call RuntimeParameters_get("smlrho",              hy_smalldens)
  call RuntimeParameters_get("smallp",              hy_smallpres)
  call RuntimeParameters_get("smallE",              hy_smallE)
  call RuntimeParameters_get('irenorm',             hy_irenorm)
  call RuntimeParameters_get('RiemannSolver',       hy_RiemannSolver_str)
  call RuntimeParameters_get('shockDetect',         hy_shockDetectOn)
  call RuntimeParameters_get('shockLowerCFL',       hy_shockLowerCFL)
  if (hy_shockLowerCFL .AND. .NOT. hy_shockDetectOn) then
     if (hy_meshMe .EQ. MASTER_PE) print*, &
               "[Hydro_init] INFO: Turning shockDetect on because shockLowerCFL is TRUE."
     hy_shockDetectOn = .TRUE.
  end if
  if (hy_shockLowerCFL) hy_useVaryingCFL = .true.

  call RuntimeParameters_get('hy_fallbackLowerCFL',       hy_fallbackLowerCFL)
  call RuntimeParameters_get('hy_cflFallbackFactor',       hy_cflFallbackFactor)
  if (hy_fallbackLowerCFL) then
     if (hy_order > 1) then
        hy_useVaryingCFL = .true.
     end if
  end if

  call RuntimeParameters_get("use_steepening",      hy_ContactSteepening)
  call RuntimeParameters_get("use_flattening",      hy_flattening)
  call RuntimeParameters_get("use_PosPreserv",      hy_PosPreserv)
  call RuntimeParameters_get("use_upwindTVD",       hy_upwindTVD)
  if (NGUARD <= 4) then
     if (hy_upwindTVD) then
        if (hy_meshMe .EQ. MASTER_PE) print*, &
          "[Hydro_init] WARNING: Turning hy_upwindTVD off because NGUARD is too small."
        call Logfile_stampMessage &
           ('[Hydro_init] Ignoring use_upwindTVD by forcing hy_upwindTVD OFF!')
        hy_upwindTVD = .FALSE.
     end if
  end if
  hy_upwindTVD = .false.
  call RuntimeParameters_get("use_auxEintEqn",      hy_useAuxEintEqn)
  call RuntimeParameters_get("EOSforRiemann",       hy_EOSforRiemann)
  call RuntimeParameters_get("hydroComputeDtOption",hy_hydroComputeDtOption)
  call RuntimeParameters_get("use_avisc",           hy_use_avisc)
  call RuntimeParameters_get("cvisc",               hy_cvisc)
  call RuntimeParameters_get("updateHydroFluxes",   hy_updateHydrofluxes)
  call RuntimeParameters_get("hy_fullSpecMsFluxHandling", hy_fullSpecMsFluxHandling)
  call RuntimeParameters_get("hy_fPresInMomFlux",   hy_fPresInMomFlux)    
  call RuntimeParameters_get("conserveAngMom",      hy_conserveAngMom) 

  call RuntimeParameters_get("geometry", str)
  call RuntimeParameters_mapStrToInt(str, hy_geometry)

  if (NDIM == 3) then
     call RuntimeParameters_get("use_3dFullCTU",    hy_use3dFullCTU)
  else
     hy_use3dFullCTU = .false.
  endif
  if (hy_use3dFullCTU .AND. (hy_geometry .NE. CARTESIAN)) then
     if (hy_meshMe .EQ. MASTER_PE) print*, &
          "[Hydro_init] ERROR: use_3dFullCTU is ", hy_use3dFullCTU, " and geometry is", hy_geometry
     call Logfile_stampMessage &
          ('[Hydro_init] Set use_3dFullCTU=.FALSE. (and choose a CFL factor <= 0.5)&
          & in order to use this geometry in 3D.')
     call Driver_abortFlash("[Hydro_init] use_3dFullCTU is only implemented for Cartesian geometry!")
  endif

  !! Extra definitions for MHD
#ifdef FLASH_USM_MHD
  call RuntimeParameters_get("killdivb",            hy_killdivb)
  call RuntimeParameters_get("killdivb8w",          hy_killdivb8w)
  call RuntimeParameters_get("E_modification",      hy_E_modification)
  call RuntimeParameters_get("E_upwind",            hy_E_upwind)
  call RuntimeParameters_get("energyFix",           hy_energyFixSwitch)
  call RuntimeParameters_get('prolMethod',          hy_prol_method_str)
  call RuntimeParameters_get('ForceHydroLimit',     hy_forceHydroLimit)

  !! Hydro limit B=0 -----------------------------------------------------------
  if (hy_forceHydroLimit) then
     if (hy_killdivb) then
        hy_killdivb = .false.
        if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] Pure hydro mode is chosen and hy_killdivb is turned off."
        call Logfile_stampMessage &
             ('[Hydro_init] Pure hydro mode: hy_killdivb is turned off.')
     endif
  endif

  !! DivB=0 constraint ---------------------------------------------------------
  if ((NDIM == 1) .OR. (hy_order == 1)) then
     hy_killdivb = .false.
     hy_energyFixSwitch = .false.
     if (hy_meshMe .EQ. MASTER_PE) print*, &
          "[Hydro_init] Parameters killdivb, and energyFix are not "// &
          "required and now they are turned off."
     call Logfile_stampMessage &
          ('[Hydro_init] Parameters killdivb, and energyFix are now turned off')
  endif


  !! Prolongation Method for divergence-free face-centered B fields ------------
  if(trim(hy_prol_method_str) == "injection_prol" .or. &
     trim(hy_prol_method_str) == "INJECTION_PROL" ) then
     hy_prol_method = INJECTION_PROL
  elseif (trim(hy_prol_method_str) == "balsara_prol" .or. &
          trim(hy_prol_method_str) == "BALSARA_PROL" ) then
     hy_prol_method = BALSARA_PROL
  else
     call Driver_abortFlash&
          ("[Hydro_init]: The prolongation method is of unknown type: " // &
           "Please choose one of 'injection_prol(2D & 3D)' or 'balsara_prol(3D)'.")
  endif
  
  ! In cylindrical, injection  prolongation is not correct use modified Balsara instead
  if ((hy_geometry == CYLINDRICAL) .and. (hy_prol_method .ne. BALSARA_PROL)) then
     hy_prol_method = BALSARA_PROL
     call Logfile_stampMessage &
          ('[Hydro_init] Balsara prolongation method is required for cylindrical AMR.')
  endif

#endif /* For USM-MHD */

#ifdef FLASH_UGLM_MHD
  call RuntimeParameters_get('ForceHydroLimit',    hy_forceHydroLimit)
  call RuntimeParameters_get("C_hyperbolic",       hy_C_hyp)
  call RuntimeParameters_get("C_parabolic",        hy_C_par)
print*,'C_hyp & C_par=',hy_C_hyp,hy_C_par
#endif

  call RuntimeParameters_get("useParticles",    hy_useParticles)
  call RuntimeParameters_get("useCosmology",    hy_useCosmology)

  !! Gravity -------------------------------------------------------------------
  hy_useGravity = .false.
#ifdef GRAVITY
  call RuntimeParameters_get("useGravity", hy_useGravity)
  if (hy_useGravity) then
     call RuntimeParameters_get("use_gravHalfUpdate", hy_useGravHalfUpdate)
  endif
#endif

  hy_okToUpdateGpot = .FALSE.
  hy_gpotAlreadyUpToDate = .FALSE.

#if defined(GRAVITY) && defined(GPOT_VAR)

  hy_okToUpdateGpot = .TRUE.
  hy_gpotVar = 0

#if defined(FLASH_PARTICLES)
#if NPART_TYPES != 1 || !defined (PASSIVE_PART_TYPE) ||  defined(SINK_PART_TYPE)
#if defined(FLASH_GRAVITY_TIMEDEP)

  if (hy_useParticles .AND. hy_useGravity) then
     hy_okToUpdateGpot = .FALSE.
  end if


  if (.NOT. hy_okToUpdateGpot) then

#ifdef GPOH_VAR

     hy_gpotVar = GPOH_VAR

     if (hy_useCosmology) then

#if defined(SGHX_VAR) && defined(SGHY_VAR) && defined(SGHZ_VAR)
        hy_extraAccelVars = (/SGHX_VAR, SGHY_VAR, SGHZ_VAR/)
#elif defined(SGXO_VAR) && defined(SGYO_VAR) && defined(SGZO_VAR)
        hy_extraAccelVars = (/SGXO_VAR, SGYO_VAR, SGZO_VAR/)
#endif

     else

#if defined(SGAX_VAR) && defined(SGAY_VAR) && defined(SGAZ_VAR)
        hy_extraAccelVars = (/SGAX_VAR, SGAY_VAR, SGAZ_VAR/)
#endif

     end if

#else

     hy_gpotVar = GPOL_VAR

     if (hy_useCosmology) then

#if defined(SGHX_VAR) && defined(SGHY_VAR) && defined(SGHZ_VAR)
        hy_extraAccelVars = (/SGHX_VAR, SGHY_VAR, SGHZ_VAR/)
#elif defined(SGXO_VAR) && defined(SGYO_VAR) && defined(SGZO_VAR)
        hy_extraAccelVars = (/SGXO_VAR, SGYO_VAR, SGZO_VAR/)
#endif

     else

#if defined(SGAX_VAR) && defined(SGAY_VAR) && defined(SGAZ_VAR)
        hy_extraAccelVars = (/SGAX_VAR, SGAY_VAR, SGAZ_VAR/)
#endif

     end if

#endif

  end if

#endif
#endif
#endif

#endif


  !! Non-ideal diffusions ------------------------------------------------------
  call RuntimeParameters_get("useExplicitViscosity",    useExplicitViscosity)
  call RuntimeParameters_get("useViscosity",    useViscosity)
  call RuntimeParameters_get("addThermalFlux",      hy_addThermalFlux)
  call RuntimeParameters_get("useConductivity", useConductivity)
  hy_useViscosity=useViscosity .and. useExplicitViscosity
  hy_useConductivity=useConductivity .and. hy_addThermalFlux
  hy_useDiffuse = .false.
  if (hy_useViscosity .or. hy_useConductivity) then
     hy_useDiffuse = .true.
  endif
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
  call RuntimeParameters_get("useMagneticResistivity", hy_useMagneticResistivity)
  call RuntimeParameters_get("useCrossMagRes", hy_useCrossMagRes)
  call RuntimeParameters_get('useResistive_limMode', hy_useResistive_limMode)
  call RuntimeParameters_get('VresistMax',      hy_VresistMax)

  if (hy_useMagneticResistivity) then
     call RuntimeParameters_get("resistivitySolver", resString)
     call RuntimeParameters_mapStrToInt(resString, hy_resistivitySolver)

     call RuntimeParameters_get("resistivityForm", resString)
     call RuntimeParameters_mapStrToInt(resString, hy_resistivityForm)

     !! It only makes sense to use hybrid solver with full anisotropic form
     !! Revert to implicit solver if different form was chosen
     if (hy_resistivitySolver == RES_HYBRID .and. hy_resistivityForm /= FULLANISO) &
        hy_resistivitySolver = IMPLCT

     !! Controls when anisotropic term is included in explicit solver
     hy_useAnisoMagRes = .false.
     if (hy_useMagneticResistivity .and. hy_resistivitySolver /= IMPLCT .and. &
         hy_resistivityForm == FULLANISO) hy_useAnisoMagRes = .true.
  endif


#ifdef RES_MULTITYPE
  hy_onlySHZRes = res_onlySHZ
#else
  hy_onlySHZRes = .false.
#endif


#ifdef FLASH_USM_MHD
  if (hy_useMagneticResistivity) then
     hy_useDiffuse = .true.
     if (hy_E_upwind) then
        hy_E_upwind   = .false.
        if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] Upwind electric field construction is NOT allowed for diffusion."
     end if
  endif
#endif
#endif


  !! Entropy Fix ---------------------------------------------------------------
  if (hy_entropy) then
     if(trim(hy_entropyFixMethod_str) == "HartenHyman" .or. &
        trim(hy_limiter_str) == "hartenhyman") then
        hy_entropyFixMethod = HARTENHYMAN
     elseif(trim(hy_entropyFixMethod_str) == "Harten" .or. &
            trim(hy_limiter_str) == "harten") then
        hy_entropyFixMethod = HARTEN
     endif
  endif


  !! Slope Limiter -------------------------------------------------------------
  if(trim(hy_limiter_str) == "minmod" .or. &
     trim(hy_limiter_str) == "MINMOD") then
     hy_limiter = MINMOD
  else if(trim(hy_limiter_str) == "mc" .or. &
          trim(hy_limiter_str) == "MC" ) then
     hy_limiter = MC
  else if (trim(hy_limiter_str) == "hybrid" .or. &
           trim(hy_limiter_str) == "HYBRID" ) then
     hy_limiter = HYBRID
  else if (trim(hy_limiter_str) == "vanLeer" .or. &
           trim(hy_limiter_str) == "VANLEER") then
     hy_limiter = VANLEER
  else if (trim(hy_limiter_str) == "vanLeer1.5" .or. &
           trim(hy_limiter_str) == "VANLEER1.5") then
     hy_limiter = VANLEER15
  else if (trim(hy_limiter_str) == "limited" .or. &
           trim(hy_limiter_str) == "LIMITED") then
     hy_limiter = LIMITED
     call RuntimeParameters_get('LimitedSlopeBeta', hy_LimitedSlopeBeta)
  else
     call Driver_abortFlash&
          ("[Hydro_init]: The hy_limiter has unknown type! It should be one of" // &
           "'minmod','mc', 'vanLeer, 'vanLeer1.5', 'hybrid' or 'limited'.")
  end if

  if (hy_upwindTVD) then
     select case (hy_limiter)
     case(MINMOD,MC,HYBRID,VANLEER)
        ! ok
     case default
        call Driver_abortFlash&
          ("[Hydro_init]: The hy_limiter is not supported with hy_upwindTVD! Choose one of" // &
           "'minmod', 'mc', 'vanLeer', or 'hybrid' as slope limiter, or turn use_upwindTVD off.")
     end select
  end if


  !! Riemann Solver ------------------------------------------------------------

  if(trim(hy_RiemannSolver_str) == "zero" .or. &
     trim(hy_RiemannSolver_str) == "ZERO" ) then
     hy_RiemannSolver = ZERO
  elseif(trim(hy_RiemannSolver_str) == "Roe" .or. &
         trim(hy_RiemannSolver_str) == "roe" .or. &
         trim(hy_RiemannSolver_str) == "ROE" ) then
     hy_RiemannSolver = ROE
  elseif (trim(hy_RiemannSolver_str) == "hll" .or. &
          trim(hy_RiemannSolver_str) == "HLL" ) then
     hy_RiemannSolver = HLL
  elseif (trim(hy_RiemannSolver_str) == "hllc" .or. &
          trim(hy_RiemannSolver_str) == "HLLC" ) then
     hy_RiemannSolver = HLLC
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
  elseif (trim(hy_RiemannSolver_str) == "hlld" .or. &
          trim(hy_RiemannSolver_str) == "HLLD" ) then
     hy_RiemannSolver = HLLD
#endif
  elseif (trim(hy_RiemannSolver_str) == "marquina" .or. &
          trim(hy_RiemannSolver_str) == "Marquina" ) then
     hy_RiemannSolver = MARQ
  elseif (trim(hy_RiemannSolver_str) == "marquinaModified" .or. &
          trim(hy_RiemannSolver_str) == "marquinamodified" .or. &
          trim(hy_RiemannSolver_str) == "MarquinaModified" ) then
     hy_RiemannSolver = MARM
  elseif (trim(hy_RiemannSolver_str) == "LocalLaxFriedrichs" .or. &
          trim(hy_RiemannSolver_str) == "llf"  .or. &
          trim(hy_RiemannSolver_str) == "LLF" ) then
     hy_RiemannSolver = LLF
  elseif (trim(hy_RiemannSolver_str) == "HYBRID" .or. &
          trim(hy_RiemannSolver_str) == "hybrid"  .or. &
          trim(hy_RiemannSolver_str) == "Hybrid" ) then
     hy_RiemannSolver = HYBR
     if (.not.hy_shockDetectOn) then
999     format("[Hydro_init] INFO: Turning shockDetect on because RiemannSolver is ",A6,".")
        if (hy_meshMe .EQ. MASTER_PE) print 999, hy_RiemannSolver_str
        hy_shockDetectOn = .true.
     endif
  else
     call Driver_abortFlash&
          ("[Hydro_init]: The Riemann Solver is of unknown type: " // &
           "Options are LLF, HLL, HLLC, HLLD (only for MHD), Roe, "//& 
           "hybrid, Marquina, or MarquinaModified.")
  endif

  ! Do Loop 0 in hy_uhd_unsplit if hy_shockDetectOn is true or if certain UNK variables exist
  hy_doUnsplitLoop0 = hy_shockDetectOn
#if defined(GPRO_VAR)||defined(VOLX_VAR)||defined(VOLY_VAR)||defined(VOLZ_VAR)
  if (hy_updateHydrofluxes) hy_doUnsplitLoop0 = .TRUE.
#endif
#if defined(CFL_VAR)
  if (hy_updateHydrofluxes .AND. hy_useVaryingCFL) hy_doUnsplitLoop0 = .TRUE.
#endif
  ! ... or if unit conversion is requested.
  if (.NOT. hy_doUnsplitLoop0) then
     if ( hy_units .NE. "NONE" .and. hy_units .NE. "none" ) hy_doUnsplitLoop0 = .TRUE.
  end if


  !! Geometry ------------------------------------------------------------------
  if (hy_geometry .NE. CARTESIAN .AND. hy_meshME == MASTER_PE )  then
     print *, "[Hydro_init]: Using non-Cartesian Geometry!"
  endif
  call RuntimeParameters_get("flux_correct", hy_fluxCorrect)
  if (NDIM > 1) then
     if (hy_fluxCorrect) then
        if (hy_geometry == CARTESIAN) then
           call Grid_setFluxHandling('consv_flux_densities')
        else
           call Grid_setFluxHandling('consv_fluxes')
        endif
     end if
  end if
  select case(hy_geometry) ! First, select whether y or z is phi-direction
  case(CYLINDRICAL)
     hy_MOM_PHI = HY_ZMOM
     hy_MOM_PHI_FLUX = HY_ZMOM_FLUX
     hy_MOM_ZI       = HY_YMOM
     hy_MOM_ZI_FLUX  = HY_YMOM_FLUX
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
     hy_MAG_PHI      = HY_MAGZ
     hy_MAG_PHI_FLUX = HY_MAGZ_FLUX
     hy_MAG_ZI       = HY_MAGY
     hy_MAG_ZI_FLUX  = HY_MAGY_FLUX
#endif
  case(POLAR)
     hy_MOM_PHI      = HY_YMOM
     hy_MOM_PHI_FLUX = HY_YMOM_FLUX
     hy_MOM_ZI       = HY_ZMOM
     hy_MOM_ZI_FLUX  = HY_ZMOM_FLUX
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
     hy_MAG_PHI      = HY_MAGY
     hy_MAG_PHI_FLUX = HY_MAGY_FLUX
     hy_MAG_ZI       = HY_MAGZ
     hy_MAG_ZI_FLUX  = HY_MAGZ_FLUX
#endif
  case(SPHERICAL)
     hy_MOM_PHI      = HY_ZMOM
     hy_MOM_PHI_FLUX = HY_ZMOM_FLUX
     hy_MOM_THT      = HY_YMOM
     hy_MOM_THT_FLUX = HY_YMOM_FLUX
  end select

  call PhysicalConstants_get("ideal gas constant", hy_Rconst)
  call PhysicalConstants_get("Boltzmann",hy_boltz)
  !! Needed for Nernst and Cross-Field implementations:
  call PhysicalConstants_get("electron mass",hy_mele)
  call PhysicalConstants_get("Planck",hy_hbar)
  hy_hbar = hy_hbar/(2.0*PI)

  !! For correct flux correction in non-Cartesian geometry----------------------
  do i = 1, NFLUXES
     hy_fluxCorVars(i) = i
  enddo
     

  !! System units --------------------------------------------------------------
  hy_xref = 1.0
  hy_vref = 1.0
  hy_dref = 1.0

  hy_mref = hy_xref*hy_vref
  hy_tref = hy_xref/hy_vref
  hy_eref = hy_vref*hy_vref
  hy_nref = hy_dref*hy_vref*hy_xref
  hy_pref = hy_dref*hy_vref*hy_vref
  hy_gref = hy_vref*hy_vref/hy_xref

  hy_qref = hy_vref*hy_vref/hy_Rconst
  hy_kref = hy_dref*hy_vref*hy_xref*hy_Rconst


#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
  if ( hy_units == "SI" .or. hy_units == "si" ) then
     hy_bref = hy_vref*sqrt(4.0*PI*hy_dref*1.e-7)
  else if ( hy_units == "CGS" .or. hy_units == "cgs" ) then
     hy_bref = hy_vref*sqrt(4.0*PI*hy_dref)
  else
     hy_bref = hy_vref*sqrt(hy_dref)
  end if
#endif

  !! Allow selective guardcell fill calls ---------------------------------------
  hy_gcMaskSize = NUNK_VARS
  hy_gcMask = .TRUE.

#ifdef PWIN_VAR
  hy_gcMask(PWIN_VAR) = .FALSE.
#endif
#ifdef PWIA_VAR
  hy_gcMask(PWIA_VAR) = .FALSE.
#endif
#ifdef PWDE_VAR
  hy_gcMask(PWDE_VAR) = .FALSE.
#endif
#ifdef PWDA_VAR
  hy_gcMask(PWDA_VAR) = .FALSE.
#endif
#ifdef PWI1_VAR
  hy_gcMask(PWI1_VAR) = .FALSE.
#endif
#ifdef PWD1_VAR
  hy_gcMask(PWD1_VAR) = .FALSE.
#endif
#ifdef ABSR_VAR
  hy_gcMask(ABSR_VAR) = .FALSE.
#endif
#ifdef COND_VAR
  hy_gcMask(COND_VAR) = .FALSE.
#endif
#ifdef DBGS_VAR
  hy_gcMask(DBGS_VAR) = .FALSE.
#endif
#ifdef DEPO_VAR
  hy_gcMask(DEPO_VAR) = .FALSE.
#endif
#ifdef DFCF_VAR
  hy_gcMask(DFCF_VAR) = .FALSE.
#endif
#ifdef EMIS_VAR
  hy_gcMask(EMIS_VAR) = .FALSE.
#endif
#ifdef LASE_VAR
  hy_gcMask(LASE_VAR) = .FALSE.
#endif
#ifdef MGDC_VAR
  hy_gcMask(MGDC_VAR) = .FALSE.
#endif
#ifdef PIPE_VAR
  hy_gcMask(PIPE_VAR) = .FALSE.
#endif
#ifdef PRPE_VAR
  hy_gcMask(PRPE_VAR) = .FALSE.
#endif
#ifdef SHKS_VAR
  hy_gcMask(SHKS_VAR) = .FALSE.
#endif
#ifdef TITE_VAR
  hy_gcMask(TITE_VAR) = .FALSE.
#endif
#ifdef TRTE_VAR
  hy_gcMask(TRTE_VAR) = .FALSE.
#endif
#ifdef VOLX_VAR
  hy_gcMask(VOLX_VAR) = .FALSE.
#endif
#ifdef VOLY_VAR
  hy_gcMask(VOLY_VAR) = .FALSE.
#endif
#ifdef VOLZ_VAR
  hy_gcMask(VOLZ_VAR) = .FALSE.
#endif

  ! Begin extra definitions for MHD
#ifdef FLASH_USM_MHD /* Extra setups for MHD */
  hy_gcMaskSize = NUNK_VARS+NDIM*NFACE_VARS

#ifdef DIVB_VAR
  hy_gcMask(DIVB_VAR) = .FALSE.
#endif
#ifdef MAGP_VAR
  hy_gcMask(MAGP_VAR) = .FALSE.
#endif
#ifdef TOTP_VAR
  hy_gcMask(TOTP_VAR) = .FALSE.
#endif
#ifdef BETA_VAR
  hy_gcMask(BETA_VAR) = .FALSE.
#endif
#ifdef VECZ_VAR
  hy_gcMask(VECZ_VAR) = .FALSE.
#endif
#ifdef CURX_VAR
  hy_gcMask(CURX_VAR) = .FALSE.
#endif
#ifdef CURY_VAR
  hy_gcMask(CURY_VAR) = .FALSE.
#endif
#ifdef CURZ_VAR
  hy_gcMask(CURZ_VAR) = .FALSE.
#endif
#endif /* for MHD */

#if NSPECIES == 1
#ifdef SPECIES_BEGIN
  hy_gcMask(SPECIES_BEGIN) = .FALSE.
#endif
#endif


#ifdef FLASH_UHD_3T
  call hy_uhd_MultiTempInit()
#endif

  call Logfile_stampVarMask(hy_gcMask, .FALSE., '[Hydro_init]', 'gcNeed')

  call RuntimeParameters_get ("reduceGcellFills", hy_reduceGcellFills)

!#ifdef FLASH_UHD_3T
  call PhysicalConstants_get('Avogadro',        hy_avogadro)
  call PhysicalConstants_get('electron charge', hy_qele)
  call PhysicalConstants_get('speed of light',  hy_speedOfLight)
  hy_qele = hy_qele * sqrt(4*PI)/hy_speedOfLight !this is the correct charge

#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
  call RuntimeParameters_get('use_Biermann',      hy_useBiermann)
  call RuntimeParameters_get('use_Biermann1T',    hy_useBiermann1T)
  call RuntimeParameters_get('hy_biermannSource', hy_biermannSource)
  call RuntimeParameters_get('hy_bier1TZ',        hy_bier1TZ)
  call RuntimeParameters_get('hy_bier1TA',        hy_bier1TA)
  call RuntimeParameters_get('hy_biermannCoef',   hy_biermannCoef)
  call RuntimeParameters_get('hallVelocity',      hy_hallVelocity)
  call RuntimeParameters_get("conserveAngField",  hy_conserveAngField) 

  ! For 3T Biermann implementation
  call RuntimeParameters_get('use_Biermann3T',      hy_useBiermann3T)
  
  ! For Hall implementation
  call RuntimeParameters_get('use_Hall',      hy_useHall)  
  call RuntimeParameters_get('useHall_limMode', hy_useHall_limMode)
  call RuntimeParameters_get('currFlMode', flmode_str)
  call makeLowercase(flmode_str)
  call RuntimeParameters_mapStrToInt(flmode_str, hy_currFlMode)
  call RuntimeParameters_get('currFlCoef', hy_currFlCoef)

  ! For Nernst implementation
  call RuntimeParameters_get('use_Nernst',      hy_useNernst)
  call RuntimeParameters_get('useNernst_limMode', hy_useNernst_limMode)
  call RuntimeParameters_get('nernstFlMode', flmode_str)
  call makeLowercase(flmode_str)
  call RuntimeParameters_mapStrToInt(flmode_str, hy_nernstFlMode)
  call RuntimeParameters_get('nernstFlCoef', hy_nernstFlCoef)

  ! For thermoelectric cross-field implementation
  call RuntimeParameters_get('use_CrossField',      hy_useCrossField)
  call RuntimeParameters_get('useCrossField_limMode', hy_useCrossField_limMode)
  call RuntimeParameters_get('crossFieldFlMode', flmode_str)
  call makeLowercase(flmode_str)
  call RuntimeParameters_mapStrToInt(flmode_str, hy_crossFieldFlMode)
  call RuntimeParameters_get('crossFieldFlCoef', hy_crossFieldFlCoef)

  call RuntimeParameters_get('use_Seebeck',      hy_useSeebeck)

  if (hy_geometry == CYLINDRICAL .and. hy_useBiermann &
      .and. hy_useBiermann3T .and. .NOT.hy_conserveAngField) then
    hy_conserveAngField = .TRUE.
    if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] WARNING: useBiermann3T requires conserveAngField=.TRUE."
    call Logfile_stampMessage &
             ('[Hydro_init] useBiermann3T mode: forcing conserveAngField ON!')  
  end if

  if (hy_useBiermann) then
    if (hy_biermannSource .and. hy_useBiermann3T) then
      hy_useBiermann3T = .FALSE.
    if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] WARNING: biermannSource and Biermann3T can't be both ON"
    call Logfile_stampMessage &
             ('[Hydro_init] Biermann: forcing useBiermann3T OFF! (choosing safest mode)')        
    end if
  end if

  if (hy_biermannSource .or. hy_useBiermann3T) then
    if (.NOT. hy_useBiermann) then
      hy_biermannSource = .FALSE.
      hy_useBiermann3T  = .FALSE.
    if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] WARNING: biermannSource or Biermann3T TRUE but use_Biermann FALSE"
    call Logfile_stampMessage &
             ('[Hydro_init] Biermann: Turning off Biermann (use_Biermann should be TRUE)!')         
    end if
  end if

  if (hy_useBiermann3T .and. (.not. hy_useHall)) then
     hy_useHall = .true.
     if (hy_meshMe .EQ. MASTER_PE) print*, &
        "[Hydro_init] WARNING: Biermann3T should only be used when Hall term is on."
     call Logfile_stampMessage &
        ('[Hydro_init] useBiermann3T mode: forcing useHall ON!')
  end if

  if (hy_useCrossMagRes .and. (.not. hy_useHall)) then
     hy_useCrossMagRes = .false.
     if (hy_meshMe .EQ. MASTER_PE) print*, &
        "[Hydro_init] WARNING: Cross magnetic resistivity should only be used when Hall term is on."
     call Logfile_stampMessage &
        ('[Hydro_init] useHall is off: forcing useCrossMagRes OFF!')
  end if

  if ((hy_useBiermann .or. hy_useBiermann1T) .AND. hy_biermannSource) then !Do we really need to check hy_useBiermann1T here?
     if (NDIM==3) call Driver_abortFlash("[Hydro_init] hy_biermannSource should not be used for 3D!")
     allocate(hy_gcBiermannSourceMask(NUNK_VARS))
     hy_gcBiermannSourceMask(:) = .FALSE.
     hy_gcBiermannSourceMask(DENS_VAR) = .TRUE.
#ifdef PELE_VAR
     hy_gcBiermannSourceMask(PELE_VAR) = .TRUE.
#endif
#ifdef YE_MSCALAR
     hy_gcBiermannSourceMask(SUMY_MSCALAR) = .TRUE.
#endif
     hy_gcBiermannSourceMask(SPECIES_BEGIN:SPECIES_END) = .TRUE.
       call Logfile_stampVarMask(hy_gcBiermannSourceMask, .FALSE., '[Hydro_init]', 'gcBier')
  end if

#endif
!#endif


  call RuntimeParameters_get("threadBlockListBuild", threadBlockListBuild)
  call RuntimeParameters_get("threadHydroBlockList", hy_threadBlockList)

  call RuntimeParameters_get("threadWithinBlockBuild", threadWithinBlockBuild)
  call RuntimeParameters_get("threadHydroWithinBlock", hy_threadWithinBlock)

  if (hy_threadBlockList .and. .not. threadBlockListBuild) then
     call Logfile_stamp('WARNING! Turning off block list threading '//&
          'because FLASH is not built appropriately','[Hydro_init]')
     hy_threadBlockList = .false.
  end if
  if (hy_threadWithinBlock .and. .not. threadWithinBlockBuild) then
     call Logfile_stamp('WARNING! Turning off within block threading '//&
          'because FLASH is not built appropriately','[Hydro_init]')
     hy_threadWithinBlock = .false.
  end if


  hy_fullRiemannStateArrays = .false.

#ifdef FLASH_USM_MHD
#  ifdef FLASH_UHD_NEED_SCRATCHVARS
     hy_fullRiemannStateArrays = .true.
#  elif (NFACE_VARS > 0) && ( NDIM > 1)
     hy_fullRiemannStateArrays = .true.
     if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] WARNING: MHD_StaggeredMesh mode requires hy_fullRiemannStateArrays=.TRUE."
     call Logfile_stampMessage &
             ('[Hydro_init] MHD_StaggeredMesh mode: forcing hy_fullRiemannStateArrays ON!')
#  else
     if (hy_E_upwind) then
        hy_fullRiemannStateArrays = .true.
        if (hy_meshMe .EQ. MASTER_PE) print*, &
             "[Hydro_init] WARNING: E_upwind requires hy_fullRiemannStateArrays=.TRUE."
        call Logfile_stampMessage &
             ('[Hydro_init] MHD_StaggeredMesh with E_upwind: forcing hy_fullRiemannStateArrays ON!')
     endif
#  endif
#else
#  ifdef FLASH_UHD_NEED_SCRATCHVARS
      hy_fullRiemannStateArrays = .true.
#  endif
#endif

#ifdef FLASH_USM_MHD
  if (hy_fullRiemannStateArrays) then
     if ((NSPECIES+NMASS_SCALARS) > 0) then
        if (hy_fullSpecMsFluxHandling) then
           if (hy_meshMe .EQ. MASTER_PE) print*, &
                "[Hydro_init] NOTE: hy_fullRiemannStateArrays and hy_fullSpecMsFluxHandling are both true for MHD!"
           call Logfile_stampMessage &
                ('[Hydro_init] MHD: hy_fullRiemannStateArrays and hy_fullSpecMsFluxHandling are both turned on!')
        end if
     end if
  end if
!!$#else
!!$  if (hy_fullRiemannStateArrays) then
!!$     hy_fullSpecMsFluxHandling = .FALSE.
!!$  else
!!$     hy_fullSpecMsFluxHandling = .TRUE.
!!$  end if
#endif

#ifdef FLASH_USM_MHD
  if (hy_geometry == CYLINDRICAL .and. hy_useMagneticResistivity) then
     if (hy_useHydro .AND. hy_fluxCorrect .AND. .NOT.hy_conserveAngField) then
        if (hy_meshMe .EQ. MASTER_PE) print*,'[Hydro_init] ', &
             'hy_geometry,hy_useMagneticResistivity,hy_useHydro,hy_fluxCorrect,hy_conserveAngField,hy_fullSpecMsFluxHandling=',&
              hy_geometry,hy_useMagneticResistivity,hy_useHydro,hy_fluxCorrect,hy_conserveAngField,hy_fullSpecMsFluxHandling
        if (hy_fullSpecMsFluxHandling) then
           call Driver_abortFlash&
                ("[Hydro_init] Cannot use useMagneticResistivity and hy_fullSpecMsFluxHandling without conserveAngField&
                & for staggered mesh MHD!")
        else
           call Logfile_stampMessage&
                ("[Hydro_init] MHD in cylindrical geometry with useMagneticResistivity without hy_conserveAngField&
                 & can give wrong results with artificial grid block effects!")
           call Driver_abortFlash&
                ("[Hydro_init] Cannot use useMagneticResistivity without conserveAngField with flux correction&
                & for staggered mesh MHD in cylindrical coordinates!")
        end if
     end if
  end if
#endif


  call RuntimeParameters_get("hy_eosModeGc", str)
  call makeLowercase(str)
  if (str == "see eosmode") then
     call RuntimeParameters_get("eosMode", str)
  end if
  call RuntimeParameters_mapStrToInt(str, hy_eosModeGc)



  call hy_memScratchInitialize

  !! GP initialization
  if (hy_order == 6) then

     
     !get runtime parameters
     
     call RuntimeParameters_get("gp_elldel", hy_gp_elldel)
     call RuntimeParameters_get("gp_sigdel", hy_gp_sigdel)
     call RuntimeParameters_get("gp_radius", hy_gp_radius)
     !allocate the GP variables
     allocate(hy_gp_Zk(hy_gp_radius+1,2,hy_gp_radius+1)); hy_gp_Zk = 1.
     allocate(hy_gp_Wk(hy_gp_radius+1,               2)); hy_gp_Wk = 1.
     allocate(hy_gp_Pk(hy_gp_radius+1,hy_gp_radius+1  )); hy_gp_Pk = 1.

     !get the GP variables
     call hy_uhd_initializeGP(hy_gp_Zk, hy_gp_Wk, hy_gp_Pk)
     
     
  endif

  !! VOF GP initialization
#ifdef FLASH_GP
#ifdef FLASH_UHD_VOF
  allocate(hy_vof_gpZ(3**NDIM,NDIM))
  call hy_vof_initializeGP(hy_vof_gpZ)
#endif
#endif

End Subroutine Hydro_init
