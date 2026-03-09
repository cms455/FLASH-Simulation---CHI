!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreInit
!!
!! NAME
!!
!!  gr_uhypreInit
!!
!!
!! SYNOPSIS
!!
!!  call gr_uhypreInit()
!!
!! Description
!!
!!  Initializes local data for Unit HYPRE defined in Module gr_uhypreData.
!!  All the variables here are initialized by calling the
!!  RuntimeParameters_get subroutine. These data variables are for
!!  Unit Scope ->  HYPRE.
!!
!! ARGUMENTS
!!
!!  none  
!!***

subroutine gr_uhypreInit()
  
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get, &
                                          RuntimeParameters_mapStrToInt
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Logfile_interface,           ONLY : Logfile_stamp
  use gr_uhypreData
  
  implicit none 

#include "constants.h"
#include "gr_hypre_fortran_message.h"
#include "Flash.h"
 
  character(len=MAX_STRING_LENGTH) :: solver
  character(len=MAX_STRING_LENGTH) :: pc
  character(len=MAX_STRING_LENGTH) :: slopelim
  character(len=22) :: msgBuf(3,4)
  character(len=HYPRE_MSG_LEN) :: hypreMsg
  integer :: i,j
  
  real :: ssol
  
  call PhysicalConstants_get("speed of light",gr_speedlt)
  call PhysicalConstants_get("Stefan-Boltzmann",ssol)
  
  gr_asol    = 4.0 * ssol / gr_speedlt
  
#ifdef FLASH_DIFFU_SUPPORTANISO
  gr_uhypreSolverType   = HYPRE_GMRES
#else
  gr_uhypreSolverType   = HYPRE_PCG
#endif
  gr_hyprePcType       = HYPRE_AMG
  gr_hypreSlopeLimType = HYPRESL_MC 
  gr_hypreRelTol       = 1.0E-12
  gr_hypreMaxIter      = 10000
 
  call RuntimeParameters_get("gr_hypreSolverType", solver)
  call RuntimeParameters_get("gr_hyprePcType", pc)
  call RuntimeParameters_get("gr_hypreSlopeLimType", slopelim)
  
  call RuntimeParameters_mapStrToInt(solver,gr_uhypreSolverType)
  call RuntimeParameters_mapStrToInt(pc,gr_hyprePcType)
  call RuntimeParameters_mapStrToInt(slopelim,gr_hypreSlopeLimType)
  
  call RuntimeParameters_get("gr_hypreRelTol",  gr_hypreRelTol)
  call RuntimeParameters_get("gr_hypreAbsTol",  gr_hypreAbsTol)
  gr_uhypreSolverAbsTolEff = gr_hypreAbsTol !may be changed by solver implementation
  call RuntimeParameters_get("gr_hypreSolverAutoAbsTolFact", gr_uhypreSolverAutoAbsTolFact)
  if (gr_uhypreSolverAutoAbsTolFact < 0.0) then
     gr_uhypreSolverAutoAbsTolFact = abs(gr_uhypreSolverAutoAbsTolFact) * gr_hypreRelTol
  end if
  call RuntimeParameters_get("gr_hypreCfTol",   gr_hypreCfTol)
  call RuntimeParameters_get("gr_hypreMaxIter", gr_hypreMaxIter)

  call RuntimeParameters_get("gr_hyprePrintSolveInfo", gr_hyprePrintSolveInfo)
  
  call RuntimeParameters_get("gr_hypreInfoLevel", gr_hypreInfoLevel)
  
  call RuntimeParameters_get("gr_hypreUseFloor", gr_hypreUseFloor)
  call RuntimeParameters_get("gr_hypreFloor",    gr_hypreFloor)

  call RuntimeParameters_get("gr_hypreUse2Norm",    gr_hypreUse2Norm)
  call RuntimeParameters_get("gr_hypreRecomputeResidual",  gr_hypreRecomputeResidual)
  call RuntimeParameters_get("gr_hypreRecomputeResidualP", gr_hypreRecomputeResidualP)
  call RuntimeParameters_get("gr_hypreRelChange",   gr_hypreRelChange)
  
  ! Write version info about the HYPRE library used to the log file.
  call gr_hypre_fortran_message(hypreMsg, HYPRE_MSG_LEN)
  call Logfile_stamp(hypreMsg , '[gr_uhypreInit]')

  gr_hypreGridIsSetUp = .FALSE.
  gr_hypreGridIsForAniso = .FALSE.
  call RuntimeParameters_get("nbegin", gr_hypreNStep)
  gr_hypreNStep = gr_hypreNStep - 1

  %(hypreSolutions)s





  








end subroutine gr_uhypreInit
