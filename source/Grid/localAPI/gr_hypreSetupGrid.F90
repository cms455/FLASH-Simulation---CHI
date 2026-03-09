!!****if* source/Grid/localAPI/gr_hypreSetupGrid
!!
!!  NAME 
!!
!! gr_hypreSetupGrid
!!
!!  SYNOPSIS
!!
!!  call gr_hypreSetupGrid (integer(IN)  :: blockCount,
!!                          integer(IN), dimension(blockCount) :: blockList,
!!                 OPTIONAL,integer(IN)  :: nvars,
!!                  OPTIONAL,logical(IN)  :: doAniso,
!!                  OPTIONAL,logical(IN)  :: doMag)
!!
!!  DESCRIPTION 
!! This routine sets up the HYPRE Grid. 
!! Called only once in UG.
!! 
!!
!! ARGUMENTS
!!   blockCount     : The number of blocks in the list.   
!!   blockList      : The list of blocks on which the solution must be updated.
!!   nvars          : Number of variables, also number of equations, for a
!!                    system. Default is 1.
!!   doAniso        : Optional logical flag to set up the grid for anisotropic diffusion
!!   doMag          : Optional logical flag to set up the grid for magnetic diffusion
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!!
!!***

subroutine gr_hypreSetupGrid (blockCount, blockList, nvars, doAniso, doMag)
  
  implicit none 
  
  integer,                      intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  integer,OPTIONAL,             intent(IN) :: nvars
  logical, intent(IN),OPTIONAL :: doAniso
  logical, intent(IN),OPTIONAL :: doMag
  
  
end subroutine gr_hypreSetupGrid
