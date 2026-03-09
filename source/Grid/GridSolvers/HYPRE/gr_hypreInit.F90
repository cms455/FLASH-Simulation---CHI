!!****if* source/Grid/GridSolvers/HYPRE/gr_hypreInit
!!
!! NAME
!!
!!  gr_hypreInit
!!
!!
!! SYNOPSIS
!!
!!  call gr_hypreInit()
!!
!! Description
!!
!!  Initializes local data for Unit HYPRE defined in Module gr_hypreData.
!!  All the variables here are initialized by calling the
!!  RuntimeParameters_get subroutine. These data variables are for
!!  Unit Scope ->  HYPRE.
!!
!! ARGUMENTS
!!
!!  none  
!!***

subroutine gr_hypreInit()
  
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get, &
                                          RuntimeParameters_mapStrToInt
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Logfile_interface,           ONLY : Logfile_stamp
  use gr_hypreData, ONLY : gr_asol, gr_speedlt, gr_hypreSolverType,            &
                           gr_hypreNStep, gr_hypreSlopeLimType,                &
                           gr_hypreResistivityForm,                            & 
                           gr_hyprePcType, gr_hypreRelTol, gr_hypreMaxIter,    & 
                           gr_hypreRelTolMag, gr_hypreMaxIterMag,    & 
                           gr_hypreGridIsSetUp, gr_hypreGridIsForAniso,        &
                           gr_hypreGridIsForMag,                               &
                           gr_hyprePrintSolveInfo,                             &
                           gr_hypreInfoLevel, gr_hypreUseFloor, gr_hypreFloor, &
                           gr_hypreUseMagFloor, gr_hypreMagFloor, &
                           gr_hypreUse2Norm, gr_hypreRecomputeResidualP,       &
                           gr_hypreAbsTol, gr_hypreRecomputeResidual,          &
                           gr_hypreCfTol, gr_hypreRelChange,                   &
                           gr_hypreSolverAutoAbsTolFact,                       &
                           gr_hypreSolverAbsTolEff, gr_hypreMagHarmonicAvg 
  
  implicit none 

#include "Flash.h"
#include "constants.h"
#include "gr_hypre_fortran_message.h"
#include "HYPRE_config.h"
#include "HYPREf.h"  
 
  character(len=MAX_STRING_LENGTH) :: solver
  character(len=MAX_STRING_LENGTH) :: pc
  character(len=MAX_STRING_LENGTH) :: slopelim
  character(len=MAX_STRING_LENGTH) :: resString
  character(len=22) :: msgBuf(3,4)
  character(len=HYPRE_MSG_LEN) :: hypreMsg
  integer :: i,j,ierr
  
  real :: ssol

  logical :: hypreUseMagneticResistivity
  integer :: hypreResistivitySolver 
 
  call PhysicalConstants_get("speed of light",gr_speedlt)
  call PhysicalConstants_get("Stefan-Boltzmann",ssol)
  
  gr_asol    = 4.0 * ssol / gr_speedlt
  
#ifdef FLASH_DIFFU_SUPPORTANISO
  gr_hypreSolverType   = HYPRE_GMRES
#else
  gr_hypreSolverType   = HYPRE_PCG
#endif
  gr_hyprePcType       = HYPRE_AMG
  gr_hypreSlopeLimType = HYPRESL_MC 
  gr_hypreRelTol       = 1.0E-12
  gr_hypreMaxIter      = 10000
  gr_hypreRelTolMag       = 1.0E-12
  gr_hypreMaxIterMag      = 10000
 
  call RuntimeParameters_get("gr_hypreSolverType", solver)
  call RuntimeParameters_get("gr_hyprePcType", pc)
  call RuntimeParameters_get("gr_hypreSlopeLimType", slopelim)
  
  call RuntimeParameters_mapStrToInt(solver,gr_hypreSolverType)
  call RuntimeParameters_mapStrToInt(pc,gr_hyprePcType)
  call RuntimeParameters_mapStrToInt(slopelim,gr_hypreSlopeLimType)

  call RuntimeParameters_get('useMagneticResistivity', hypreUseMagneticResistivity)
  
  if (hypreUseMagneticResistivity) then
     call RuntimeParameters_get("resistivityForm", resString)
     call RuntimeParameters_mapStrToInt(resString, gr_hypreResistivityForm)

     call RuntimeParameters_get("resistivitySolver", resString)
     call RuntimeParameters_mapStrToInt(resString, hypreResistivitySolver)

     call RuntimeParameters_get("useMagHarmonicAvg", gr_hypreMagHarmonicAvg)

     !! The hybrid solver should force the implicit part to use parallel form 
     if (hypreResistivitySolver == RES_HYBRID) gr_hypreResistivityForm = PARALLEL
  endif

  call RuntimeParameters_get("gr_hypreRelTol",  gr_hypreRelTol)
  call RuntimeParameters_get("gr_hypreRelTolMag",  gr_hypreRelTolMag)
  call RuntimeParameters_get("gr_hypreAbsTol",  gr_hypreAbsTol)
  gr_hypreSolverAbsTolEff = gr_hypreAbsTol !may be changed by solver implementation
  call RuntimeParameters_get("gr_hypreSolverAutoAbsTolFact", gr_hypreSolverAutoAbsTolFact)
  if (gr_hypreSolverAutoAbsTolFact < 0.0) then
     gr_hypreSolverAutoAbsTolFact = abs(gr_hypreSolverAutoAbsTolFact) * gr_hypreRelTol
  end if
  call RuntimeParameters_get("gr_hypreCfTol",   gr_hypreCfTol)
  call RuntimeParameters_get("gr_hypreMaxIter", gr_hypreMaxIter)
  call RuntimeParameters_get("gr_hypreMaxIterMag", gr_hypreMaxIterMag)

  call RuntimeParameters_get("gr_hyprePrintSolveInfo", gr_hyprePrintSolveInfo)
  
  call RuntimeParameters_get("gr_hypreInfoLevel", gr_hypreInfoLevel)
  
  call RuntimeParameters_get("gr_hypreUseFloor", gr_hypreUseFloor)
  call RuntimeParameters_get("gr_hypreFloor",    gr_hypreFloor)
  call RuntimeParameters_get("gr_hypreUseMagFloor", gr_hypreUseMagFloor)
  call RuntimeParameters_get("gr_hypreMagFloor",    gr_hypreMagFloor)

  call RuntimeParameters_get("gr_hypreUse2Norm",    gr_hypreUse2Norm)
  call RuntimeParameters_get("gr_hypreRecomputeResidual",  gr_hypreRecomputeResidual)
  call RuntimeParameters_get("gr_hypreRecomputeResidualP", gr_hypreRecomputeResidualP)
  call RuntimeParameters_get("gr_hypreRelChange",   gr_hypreRelChange)
  
  ! Write version info about the HYPRE library used to the log file.
  call gr_hypre_fortran_message(hypreMsg, HYPRE_MSG_LEN)
  call Logfile_stamp(hypreMsg , '[gr_hypreInit]')

  gr_hypreGridIsSetUp = .FALSE.
  gr_hypreGridIsForAniso = .FALSE.
  gr_hypreGridIsForMag = .FALSE.
  call RuntimeParameters_get("nbegin", gr_hypreNStep)
  gr_hypreNStep = gr_hypreNStep - 1

  ! as of v2.29 *need* to call initialize/finalize
  ! this should have been called before as HYPRE_Init but was not a runtime error
#ifdef HYPRE_RELEASE_NUMBER
#if HYPRE_RELEASE_NUMBER > 22800
  call HYPRE_Initialize(ierr)
#else if HYPRE_RELEASE_NUMBER > 22300
  ! I think this was introduced in 2.23....
  call HYPRE_Init(ierr)  
#endif
#endif

#ifdef HYPRE_UNIFIED
  call gr_uhypreInit()
#endif

end subroutine gr_hypreInit
