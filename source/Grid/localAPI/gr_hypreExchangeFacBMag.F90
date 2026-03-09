!!****if* source/Grid/localAPI/gr_hypreExchangeFacBMag
!!
!!  NAME 
!!
!!  gr_hypreExchangeFacBMag
!!
!!  SYNOPSIS
!!
!!  call gr_hypreExchangeFacBMag (integer,intent(IN), dimension(:) :: iFactorsB(2),
!!                             integer,intent(IN) :: blockCount,
!!                             integer,intent(IN) :: blockList (blockCount))
!!
!!
!!  DESCRIPTION 
!!   This routine helps exchange iFactorsB at fine-coarse boundaries. If called
!!   in UG mode this rountine returns without any action. In AMR mode it uses (tricks) 
!!   Grid_conserveFluxes to succesfully communicate the values across processors. Doing
!!   this saves us from performing more complicated point-point communication.
!!
!!
!! ARGUMENTS
!!   iFactorsB   : Factors from the diffusion equation.
!!   blockCount : The number of blocks in the list.   
!!   blockList  : The list of blocks on which the solution must be updated.  
!!
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!   Stub implementation.
!!   
!!
!!***

!!REORDER(4): solnVec


subroutine gr_hypreExchangeFacBMag (iFactorsB, blockCount, blockList) 

  implicit none
  
  integer, intent(IN) :: iFactorsB(2)
  integer,intent(IN) :: blockCount
  integer,intent(IN) :: blockList (blockCount)
  
  
  return
  
end subroutine gr_hypreExchangeFacBMag
