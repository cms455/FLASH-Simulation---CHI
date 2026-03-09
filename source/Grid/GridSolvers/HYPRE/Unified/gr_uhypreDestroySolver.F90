!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreDestroySolver
!!
!!  NAME 
!!
!! gr_uhypreDestroySolver
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreDestroySolver ()
!!
!!
!!  DESCRIPTION 
!! This routine destroys the HYPRE solver object 
!! with it's associated PC. This routine is called only once.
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
!!
!!***

!!REORDER(4): solnVec

subroutine gr_uhypreDestroySolver (Solution)
  
!  use gr_uhypreData, ONLY : gr_uhypreSolver, gr_hyprePC, &
!                           gr_hyprePCType, gr_uhypreSolverType     
   use gr_uhypreData, ONLY : hypreSolution

  use Timers_interface, ONLY : Timers_start, Timers_stop  

  implicit none
  type(hypreSolution) :: Solution
  
#include "Flash.h"
#include "constants.h"   
#include "HYPREf.h" 

  integer :: ierr

  call Timers_start("gr_uhypreDestroySolver")    

  select case (Solution%SolverType)
  case (HYPRE_PCG)
     call HYPRE_ParCSRPCGDestroy(Solution%Solver, ierr)        
  case (HYPRE_BICGSTAB)
     call HYPRE_parCSRBiCGSTABDestroy(Solution%Solver, ierr)    
  case (HYPRE_AMG)
     call HYPRE_BoomerAMGDestroy(Solution%Solver, ierr)
  case (HYPRE_GMRES)
     call HYPRE_parCSRGMRESDestroy(Solution%Solver, ierr)    
  case (HYPRE_SPLIT)
     call HYPRE_SStructSplitDestroy(Solution%Solver, ierr)
  case (HYPRE_HYBRID)     
     call HYPRE_ParCSRHybridDestroy(Solution%Solver, ierr)
  end select
  
  select case (Solution%precondType)
  case (HYPRE_AMG)
     call HYPRE_BoomerAMGDestroy(Solution%precond, ierr)     
  case (HYPRE_ILU)
     call HYPRE_EuclidDestroy(Solution%precond, ierr)
  case (HYPRE_PARASAILS)
     call HYPRE_ParaSailsDestroy(Solution%precond, ierr)     
  end select
  
  call Timers_stop("gr_uhypreDestroySolver")    
  
  
end subroutine gr_uhypreDestroySolver
