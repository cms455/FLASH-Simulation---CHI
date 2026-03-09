!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreFinalize
!!
!! NAME
!!
!!  gr_uhypreFinalize
!!
!!
!! SYNOPSIS
!!
!!  call gr_uhypreFinalize ()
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

subroutine gr_uhypreFinalize()
  
  implicit none
  
  !! Destroy the HYPRE grid object.
!  call gr_uhypreDestroyGrid()
  
end subroutine gr_uhypreFinalize
