!!****if* source/physics/Diffuse/Diffuse_fluxLimiter
!!
!!  NAME 
!!
!!  Diffuse_fluxLimiter
!!
!!  SYNOPSIS
!!
!! 
!!  call Diffuse_applyGenericFluxLimiter(integer(in) :: iVar(nVars),
!!                           real(in) :: FactorB(nVars,nVars,nDim,nDim)
!!                           integer(in) :: iFactorB(nVars,nVars,nDim,nDim), 
!!                           integer(in) :: iFactorBMap(nCoeffs),
!!                           real(in)    :: Flux(nVars),
!!                           integer(in) :: iFlux(nVars),
!!                           integer(in) :: mode)
!!  DESCRIPTION 
!!      This routine modifies the diffusion coefficient 
!!      and applies limiting.
!!
!! ARGUMENTS
!!
!!   iVar     : index into solution vector giving the quantity whose flux
!!              is to be limited.
!!   FactorB  : Tensor with numerical coefficients for contributions to fluxes              
!!   iFactorB : index into solution vector, indicating a variable that holds
!!              the coefficient for the corresponding flux
!!   iFlux    : index into solution vector giving flux limiter variable.
!!   mode     : Flux limiter mode.
!!
!! SIDE EFFECTS
!!
!! Modifies the transport coefficients in solnvec - and will replace the 
!! maximum flux variable with the value of the limiter used, provided
!! there is only one transport coefficient - and one maximum flux to consider
!!
!!
!! NOTES
!!
!!  Results for iFactorB and iFlux are returned for interior cells
!!  and additionally one layer of guard cells.
!!
!!  Valid input data in iVar is required in two layers of guard
!!  cells.  The caller is responsible for ensuring that this
!!  requirement is met, for example by calling Grid_fillGuardCells
!!  before calling this routine.
!!***


subroutine Diffuse_applyGenericFluxLimiter(blockCount, blockList, iVar, FactorB, iFactorB, iFactorBMap, Flux, iFlux, mode)
  
  ! Arguments:
  integer,intent(IN)                       :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  integer, dimension(:), intent(in) :: iVar
  real, dimension(:,:,:,:), intent(in) :: FactorB
  integer, dimension(:,:,:,:), intent(in) :: iFactorB
  integer, dimension(:), intent(in) :: iFactorBMap
  real, dimension(:), intent(in) :: Flux
  integer, dimension(:), intent(in) :: iFlux
  integer, dimension(:), intent(in) :: mode

  return
  

end subroutine Diffuse_applyGenericFluxLimiter
