!!****if* source/physics/Diffuse/DiffuseMain/Diffuse_fluxLimiter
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
  use Grid_interface, ONLY: Grid_getBlkPtr, Grid_releaseBlkPtr, &
       Grid_getBlkIndexLimits, Grid_getDeltas
  use Diffuse_data, ONLY: diff_meshMe, diff_geometry
  use Driver_interface, ONLY: Driver_abortFlash
  implicit none

#include "Flash.h"
#include "constants.h"
#include "Eos.h"
  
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

  real, parameter :: sqrtHuge = sqrt(0.25*HUGE(1.0))
  integer :: nCoeffs
  integer :: nLimiters
  integer, dimension(2,MDIM) :: mb, blkLimits, blkLimitsGC, ml, mr
  real, dimension(:,:,:,:), pointer :: solnvec
  real, dimension(MDIM) :: delta
  integer :: lb
  real, allocatable, dimension(:,:,:) :: derivatives, Rfact
  real, allocatable, dimension(:,:,:,:) :: lambdaFull
  integer :: blockID
  integer :: dim, dim2, var, var2, nvars
  integer :: iFB, idcoef
  real, pointer, dimension(:,:,:) :: lambda
  integer :: i


!  call Grid_getListOfBlocks(LEAF,blockList,blockCount)
  nCoeffs=size(iFactorBMap)
  nVars = size(iVar)
  if (blockCount > 0) then
     
#ifdef FIXEDBLOCKSIZE
        call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)         
        mb=blkLimits
        mB(1,1:NDIM)=mB(1,1:NDIM)-1 ! Perform limiting in ghost zones?  Provided we have variables involved in transport out two zones
        mB(2,1:NDIM)=mB(2,1:NDIM)+1
        allocate(derivatives(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store a particular gradient (cell-centered) for each direction and variable
        allocate(Rfact(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3)))           ! Space to store the ratio of a particular flux to the maximum flux
        allocate(lambdaFull(nCoeffs, mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Limiter to use for each coefficient
#endif
     
     do lb=1,blockCount
        blockID = blockList(lb)
        call Grid_getBlkPtr(blockID, solnVec)
        call Grid_getDeltas(blockID, delta)
#ifndef FIXEDBLOCKSIZE
        call Grid_getBlkIndexLimits(blockList(lb),blkLimits,blkLimitsGC)         
        mb=blkLimits(LOW:HIGH,1:MDIM)
        mB(1,1:NDIM)=mB(1,1:NDIM)-1
        mB(2,1:NDIM)=mB(2,1:NDIM)+1
        allocate(derivatives(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store a particular gradient (cell-centered) for each direction and variable
        allocate(Rfact(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3)))           ! Space to store the ratio of a particular flux to the maximum flux
        allocate(lambdaFull(nCoeffs, mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Limiter to use for each coefficient
#endif        



! Flux in direction k of variable i is the sum over j,l of B(i,j,k,l) d_l v_j
! And B(i,j,k,l) = FactorB(i,j,k,l)*solnvec(idCoef) where idCoef = iFactorBMap(iFB) and iFB = iFactorB(i,j,k,l) and runs from 1:nCoeffs

! Loop over i,j,k,l and if B(i,j,k,l) d_l v_j > maxflux(i), then reduce solnvec(iFactorBMap(iFB(i,j,k,l) accordingly
! So for each unique value of iFB we need to calculate a minimum limiter necessary to satisfy the limit constraint
! This minimum limiter is stored in the lambdaFull array


! We reorder the loops l,j,i,k or dim2, var2, var, dim, so that the d_l v_j term can be cached and used in the i,k loop


        mr=mb !Indices for zone to 'right' and zone to 'left'
        ml=mb
        lambdaFull=1d0
        do dim2 = 1, NDIM
           ml(:,dim2)=ml(:,dim2)-1 !Shift boxes to the 'left'
           mr(:,dim2)=mr(:,dim2)+1 !Shift boxes to the 'right'
           
           do var2 = 1, nvars
              ! Check if we need to calculate the gradient
              if (all(iFactorB(:,var2,:,dim2) == 0)) cycle
              derivatives = abs(solnvec(iVar(var2), mr(1,1):mr(2,1),mr(1,2):mr(2,2), mr(1,3):mr(2,3)) - &
                   solnvec(iVar(var2), ml(1,1):ml(2,1),ml(1,2):ml(2,2), ml(1,3):ml(2,3))) / (2d0*delta(dim2))

              ! Now loop over all fluxes that use the gradient
              do var=1,nVars
                 do dim=1,NDIM   
                    
                    ! Store 
                    iFB=iFactorB(var,var2,dim,dim2) !Index in list of unique transport coefficients
                    if (iFB /= 0) then

                       idcoef=iFactorBMap(iFB) !Index in solnvec
                       ! Calculate ratio of flux to maximum flux
                       Rfact = FactorB(var,var2,dim,dim2) * &
                            solnvec(idcoef,mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))* &
                            derivatives/(Flux(var)*solnvec(iFlux(var),mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3)))

                       associate(lambda=>lambdaFull(iFB,:,:,:)) !To make the code below easier to read
                         select case(mode(var))
                         case(FL_HARMONIC)
                            
                            !lambda3 =  1.0 / (1.0 + coef*maggrad/maxflux)
                            lambda = min(lambda, 1.0 / (1.0 + Rfact))
                         case(FL_MINMAX)
                            !lambda3 =  min(1, coef*maggrad/(maxflux + eps))
                            lambda = min(lambda, 1.0/max(1.0,Rfact))
                         case(FL_LARSEN)
                            !lambda3 = 1.0 / sqrt(1 + (coef*maggrad/maxflux)**2)
                            lambda = min(lambda,1.0/sqrt(1.0 + Rfact**2))
                         case(FL_LEVPOM)
                            ! Using the flux limiter of Levermore & Pomraning (1981)                          
                            where(Rfact > sqrtHuge) !Use limiting form
                               lambda=min(lambda,1.0/Rfact)
                            elsewhere
                               lambda=min(lambda,(2.0+Rfact)/(6.0+3.0*Rfact+Rfact**2))
                            end where
                         cASE DEFAULT
                            call Driver_abortFlash("Invalid Flux limiter type")
                         end select
                       end associate
                    end if
                 end do
              end do
           end do
           
           ml(:,dim2)=ml(:,dim2)+1 ! Reset these bounds for the next direction
           mr(:,dim2)=mr(:,dim2)-1 ! Reset these bounds for the next direction
           
        end do
      
        do i=1,nCoeffs ! Loop over unique transport coefficients
           solnvec(iFactorBMap(i),mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3)) = &
                solnvec(iFactorBMap(i),mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3)) * lambdaFull(i,:,:,:)
        end do
        

        ! If a single transport coefficient and 1 maximum flux - then store the limiter used in the location of maximum flux (For diagnosis)
        
        if (all(iFlux(:)==iFlux(1)) .and. nCoeffs==1) then !If there is 1 transport coefficient and 1 maximum flux slot in solnvec - then store the limiter factor there
           solnvec(iFlux(1),mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3)) =  lambdaFull(1,:,:,:)
        end if
        

        call Grid_releaseBlkPtr(blockID, solnVec)

#ifndef FIXEDBLOCKSIZE
        deallocate(derivatives, Rfact, lambdaFull)
#endif        

     end do



#ifdef FIXEDBLOCKSIZE
     deallocate(derivatives, Rfact, lambdaFull)
#endif        

  end if
  

end subroutine Diffuse_applyGenericFluxLimiter
