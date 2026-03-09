 !!****if* source/physics/Diffuse/Diffuse_fluxLimiter
!!
!!  NAME 
!!
!!  Diffuse_fluxLimiter
!!
!!  SYNOPSIS
!!
!! 
!!  call Diffuse_doEnergyFluxes(integer(in) :: iVar(nVars),
!!                           real(in) :: FactorB(nVars,nVars,NDIM,NDIM)
!!                           integer(in) :: iFactorB(nVars,nVars,NDIM,NDIM), 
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


subroutine Diffuse_doEnergyFluxes(blockCount, blockList, iVar, FactorB, iFactorB,&
                                  iFactorBMap, EnergyFluxFactor, iEnergyFluxFactor, dt)

  ! Arguments:
  integer,intent(IN)                       :: blockCount         ! Number of blocks
  integer,dimension(blockCount),intent(IN) :: blockList          ! List of block ID's
  integer, dimension(:), intent(in)        :: iVar               ! Locations of variables in solnvec
  real, dimension(:,:,:,:), intent(in)     :: FactorB            ! Constant pre-factor for each combination of derivatives and variables
  integer, dimension(:,:,:,:), intent(in)  :: iFactorB           ! Transport coefficients to use for each combination of derivatives and variables
  integer, dimension(:), intent(in)        :: iFactorBMap        ! Locations in solnvec of transport coefficients
  real, dimension(:), intent(in)           :: EnergyFluxFactor   ! Any constant pre-factor for each variable when calculating energy fluxes
  integer, dimension(:), intent(in)        :: iEnergyFluxFactor  ! Locations in solnvec to dot variable fluxes into
  real, intent(in)                         :: dt                 ! Time step

  return


 end subroutine Diffuse_doEnergyFluxes
