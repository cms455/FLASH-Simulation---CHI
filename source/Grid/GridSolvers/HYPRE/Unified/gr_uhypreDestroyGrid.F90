!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_uhypreDestroyGrid
!!
!!  NAME 
!!
!! gr_uhypreDestroyGrid
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreDestroyGrid()
!!
!!
!!  DESCRIPTION 
!! This routine destroys HYPRE Grid. 
!! 
!! 
!!
!! ARGUMENTS
!!
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES:
!!  
!! Uses HYPRE library.
!!
!!***

!!REORDER(4): solnVec


subroutine gr_uhypreDestroyGrid(Solution)
  use gr_uhypreData
  
  implicit none
  
#include "Flash.h"  
#include "HYPREf.h"     
  
  type(HypreSolution), intent(inout) :: Solution
  integer :: ierr, s
  if (Solution%grid /= 0) then !What about solvers?  They don't need to be reconstructed each time...
     
     !! HYPRE clean up
     call HYPRE_SStructGridDestroy(Solution%Grid, ierr)
     call HYPRE_SStructGraphDestroy(Solution%Graph, ierr)  
     call HYPRE_SStructMatrixDestroy(Solution%MatA, ierr)  
     call HYPRE_SStructVectorDestroy(Solution%VecB, ierr)
     call HYPRE_SStructVectorDestroy(Solution%VecX, ierr)         
     deallocate(Solution%blockBounds, Solution%neghLevels, Solution%part, Solution%lExternal, Solution%periodic_offset)
     Solution%Grid = 0
  end if
  
  
end subroutine gr_uhypreDestroyGrid
