!!****if* source/Grid/GridSolvers/HYPRE/UG/gr_uhypreGridStatus
!!
!!  NAME 
!!
!!  gr_uhypreGridStatus
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreGridStatus (integer(IN)  :: blockCount,
!!                           integer(IN), dimension(blockCount) :: blockList,
!!                  OPTIONAL,integer(IN)  :: nvars,
!!                  OPTIONAL,logical(IN)  :: doAniso)
!!
!!  DESCRIPTION 
!!      With AMR mesh verifies if the grid has been modified, if
!!      modified it resets the HYPRE grid object. If called first time 
!!      it sets up the HYPRE grid. 
!!
!! ARGUMENTS
!!
!!   blockCount     : The number of blocks in the list.   
!!   blockList      : The list of blocks on which the solution must be updated.
!!   nvars          : Number of variables, also number of equations, for a
!!                    system. Default is 1.
!!   doAniso        : Optional logical flag to set up the grid for anisotropic diffusion
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!   HYPRE grid is setup only once in UG. 
!!
!!***

#include "Flash.h"

subroutine gr_uhypreGridStatus (blockCount, blockList, Solution)
  use Driver_data, ONLY : dr_gridChanged
  use gr_uhypreData, ONLY: HypreSolution

  implicit none
  



#include "constants.h" 
  
  integer, intent(IN):: blockCount  
  integer, dimension(blockCount),intent(IN):: blockList
  type(HypreSolution), intent(inout) :: Solution
    
  if (dr_gridChanged .or. .not. Solution%gridIsSetup) then
     call gr_uhypreDestroyGrid(Solution) !Safe to call if Solution's grid does not exist
     call gr_uhypreSetupGrid(blockCount, blockList, Solution)
  end if
  
end subroutine gr_uhypreGridStatus




