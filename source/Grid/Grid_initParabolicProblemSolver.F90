!!****f* source/Grid/Grid_initParabolicProblemSolver
!!
!! NAME
!!
!! Grid_initParabolicProblemSolver
!!
!! SYNOPSIS
!!
!! call Grid_initParabolicProblemSolver(type(parabolicProblemParms)(IN) :: problem)
!!
!! DESCRIPTION
!!
!!  Initialize grid level data structures for a grid solver, typically HYPRE, for solving a generalized diffusion problem 
!!
!! ARGUMENTS
!!
!!   problem : defines a diffusion problem from the parabolicProblemParms interface
!!
!! NOTES
!!   
!!***

subroutine Grid_initParabolicProblemSolver(problem)
#include "constants.h"
#include "Flash.h"


  use Grid_parabolicProblem
  implicit none
  type(parabolicProblemParms), intent(in) :: problem
  
  return

end subroutine Grid_initParabolicProblemSolver

