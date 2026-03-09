!!****if* source/Grid/GridSolvers/HYPRE/gr_hypreFinalize
!!
!! NAME
!!
!!  gr_hypreFinalize
!!
!!
!! SYNOPSIS
!!
!!  call gr_hypreFinalize ()
!!
!! Description
!!  
!!  Release HYPRE objects and other temporary storage from memory.
!!
!! ARGUMENTS
!!
!!  none  
!!
!! PARAMETERS
!!
!!***

subroutine gr_hypreFinalize()
  

  implicit none
#include "HYPRE_config.h"
#include "HYPREf.h"  
  integer :: ierr
  
  call gr_hypreDestroyGrid()

  ! as of v2.29 *need* to call initialize/finalize, but finalize is older
  ! and could have been called as early as v2.19
#ifdef HYPRE_RELEASE_NUMBER
#if HYPRE_RELEASE_NUMBER >= 21900
  call HYPRE_Finalize(ierr)
#endif
#endif
  
end subroutine gr_hypreFinalize
