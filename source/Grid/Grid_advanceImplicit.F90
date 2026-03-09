!!****if* source/Grid/Grid_advanceImplicit
!!
!! NAME
!!
!!  Grid_advanceImplicit
!!
!! SYNOPSIS
!!
!!
!!  DESCRIPTION 
!!
!!      This routine advances a generalized diffusion operator of the form
!!           A_i \frac{\partial U_i}{\partial t} =  C_{ij}U_j + \partial_k B_{ijkl} \partial_l U_j + D_i
!!      Where the various coefficients (ie A_i) is built using constant factors FactorA(i) and local coefficients 
!!      that have been stored in the solnvec(iFactorA(i))
!!          A_i = FactorA(i)*solnvec(iFactorA(i))
!!      And the same for B, C, and D
!!      And the variable to solve for
!!        U_i = solnvec(iVar(i))
!!      Bctypes and BCValues store the type of boundary condition at each of the possible 6 domain boundaries as well as values for the unknown variables - or potentially fluxes of quantities (usually energy) associated with the variable
!!      dt is the time step and theta allows for controlling the degree of implicitness
!!
!! ARGUMENTS
!!
!!   iVar(:)              : Indices in SolnVec for local value to solve for in U_i term
!!   iFactorA(:)          : Indices in SolnVec for local multiplier to use in A_i term
!!   FactorA(:)           : Constant coefficient to use in A_i term
!!   iFactorBMap(:)       : List of indices in solnvec for unique transport coefficients
!!   iFactorB(:,:,:,:)    : Indices in iFactorBMap for local multiplier to use in B_ijkl terms
!!   FactorB(:,:,:,:)     : Constant coefficient to use in B_ijkl terms
!!   iFactorC(:,:)        : Indices in SolnVec for local multiplier to use in C_ij terms
!!   FactorC(:,:)         : Constant coefficient to use in C_ij terms
!!   iFactorD(:)          : Indices in SolnVec for local multiplier to use in D_i term
!!   FactorD(:)           : Constant coefficient to use in D_i term
!!   bcTypes(:,:)         : Presently OUTFLOW, VACUUM, DIRICHLET are supported, with additional limited support for OUTSTREAM.
!!   bcValues(:,:)        : Values of iVar,iFactorB, or Flux on boundary depending on corresponding bcTypes
!!   dt                   : The time step.
!!   theta                : varies scheme (0-> Explicit, 1-> backward euler, 0.5 -> Crank Nicholson
!!
!! SIDE EFFECTS
!!
!!
!! NOTES
!!  This implementation should eventually...
!!    * supports: 
!!           1D, 2D, 3D Cartesian PARAMESH (with local refinement)
!!           1D, 2D, 3D Cartesian in UG (3D untested).
!!           1D Spherical in PARAMESH/UG
!!           1D, 2D Cylindrical in PARAMESH/UG (R-Z)
!!
!!    *  uses HYPRE library to solve AX = B
!!
!!
!!***

!!REORDER(4): solnVec

subroutine Grid_advanceImplicit (problem, dt)
  use Grid_parabolicProblem
  
  implicit none
  
  type(parabolicProblemParms), intent(IN) :: problem
  real, intent(IN)    :: dt 
  
end subroutine Grid_advanceImplicit
