 !!****if* source/physics/Diffuse/DiffuseMain/Diffuse_fluxLimiter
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
  use Grid_interface, ONLY: Grid_getBlkPtr, Grid_releaseBlkPtr, &
       Grid_getBlkIndexLimits, Grid_getDeltas
  use Diffuse_data, ONLY: diff_meshMe, diff_geometry
  use Driver_interface, ONLY: Driver_abortFlash
  implicit none

#include "Flash.h"
#include "constants.h"
#include "Eos.h"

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

  real, parameter :: sqrtHuge = sqrt(0.25*HUGE(1.0))
  integer :: nCoeffs
  integer :: nLimiters
  integer, dimension(2,MDIM) :: mb, mbGC, blkLimits, blkLimitsGC, ml, mr, mc
  integer, dimension(MDIM) :: datasize, datasizeEdges
  real, dimension(:,:,:,:), pointer :: solnvec
  real, dimension(MDIM) :: delta
  integer :: lb
  real, allocatable, dimension(:,:,:) :: derivatives, EnergyFlux
  real, allocatable, dimension(:,:,:,:) :: flux, transportcoeffs
  real, allocatable, dimension(:,:,:) :: faceAreas, cellVolumes
  integer, parameter, dimension(3) :: iface=(/ILO_FACE, JLO_FACE, KLO_FACE/) 
  integer :: blockID
  integer :: dim, dim2, var, var2, nvars
  integer :: iFB, idcoef
  real, pointer, dimension(:,:,:) :: lambda
  integer :: i
  real :: del
  

  !  call Grid_getListOfBlocks(LEAF,blockList,blockCount)
  nCoeffs=size(iFactorBMap)
  nVars = size(iVar)
  if (blockCount > 0) then

#ifdef FIXEDBLOCKSIZE
     call Grid_getBlkIndexLimits(blockList(1),mC,mB)         
     datasize(1:MDIM) = mc(2,:)-mc(1,:)+1
     ! Extent bounds out by one
     mB=mC
     mB(2,1:NDIM)=mB(2,1:NDIM)+1
     datasizeEdges(1:MDIM) = mb(2,:)-mb(1,:)+1

     allocate(derivatives(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store a particular gradient (cell-centered) for each direction and variable
     allocate(transportcoeffs(nCoeffs, mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store edge centered transport coeffs
     allocate(flux(nVars,mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store fluxes of each variable for a given direction
     allocate(EnergyFlux(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store flux of Energy for a given direction
     allocate(faceAreas(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store flux of Energy for a given direction
     allocate(cellVolumes(mc(1,1):mc(2,1), mc(1,2):mc(2,2), mc(1,3):mc(2,3))) ! Space to store flux of Energy for a given direction


#endif

     do lb=1,blockCount
        blockID = blockList(lb)
        call Grid_getBlkPtr(blockID, solnVec)
        call Grid_getDeltas(blockID, delta)
#ifndef FIXEDBLOCKSIZE
        call Grid_getBlkIndexLimits(blockList(lb),mB,mBGC)         
        datasize(1:MDIM) = mc(2,:)-mc(1,:)+1
        ! Extent upper bound by one to accomodate edge/face centered values
        mB=mC
        mB(2,1:NDIM)=mB(2,1:NDIM)+1
        datasizeEdges(1:MDIM) = mb(2,:)-mb(1,:)+1        
        allocate(derivatives(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store a particular gradient (cell-centered) for each direction and variable
        allocate(transportcoeffs(nCoeffs, mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store edge centered transport coeffs
        allocate(flux(nVars,mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store fluxes of each variable for a given direction
        allocate(EnergyFlux(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store flux of Energy for a given direction
        allocate(faceAreas(mb(1,1):mb(2,1), mb(1,2):mb(2,2), mb(1,3):mb(2,3))) ! Space to store flux of Energy for a given direction
        allocate(cellVolumes(mc(1,1):mc(2,1), mc(1,2):mc(2,2), mc(1,3):mc(2,3))) ! Space to store flux of Energy for a given direction


#endif        


        call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR, mC(1,:), cellVolumes,datasize)      
        
        do dim=1,NDIM ! Loop over flux directions (zone faces)           
           mb=mc
           mb(HIGH,dim)=mb(HIGH,dim)+1 !Edge indices and zone 'right' of edge
           ml=mb
           ml(:,dim)=ml(:,dim)-1 !zone 'left' of edge
           do i=1,nCoeffs ! Pre-calculate the necessary transport coefficients at the zone faces by averaging values at zone centers
              transportcoeffs(i,mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3))=.5*( &
                   solnvec(iFactorBMap(i),mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) + &
                   solnvec(iFactorBMap(i),ml(1,1):ml(2,1),ml(1,2):ml(2,2), ml(1,3):ml(2,3)))              
           end do
           

           ! Zero out momentum and energy flux accumulators
           flux=0.0 
           EnergyFlux=0.0 

           do dim2=1,NDIM ! Loop over gradient directions at zone faces
              mr=mb !Edge indices and zone 'right' of edge
              ml=mb
              ml(:,dim)=ml(:,dim)-1 !zone 'left' of edge
              do var2=1,nvars ! Loop over variables for which we need to calculate derivatives
                 if (any(ifactorB(:,var2,dim,dim2) /= 0)) then !Calculate graidents of variable at interface
                    
                    if (dim2 == dim) then
                       derivatives(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3))=&
                            (solnvec(iVar(var2),mr(1,1):mr(2,1),mr(1,2):mr(2,2),mr(1,3):mr(2,3)) - &
                            solnvec(iVar(var2),ml(1,1):ml(2,1),ml(1,2):ml(2,2),ml(1,3):ml(2,3))) / delta(dim2)
                    else                       
                       !Shift zones left and right of edge - to the +dim2 direction and cache the sum of the two
                       ml(:,dim2)=ml(:,dim2)+1
                       mr(:,dim2)=mr(:,dim2)+1                       
                       derivatives(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3))=&
                            (solnvec(iVar(var2),mr(1,1):mr(2,1),mr(1,2):mr(2,2),mr(1,3):mr(2,3)) + &
                            solnvec(iVar(var2),ml(1,1):ml(2,1),ml(1,2):ml(2,2),ml(1,3):ml(2,3)))

                       !Shift zones in the -dim2 direction so they are below the edge and difference
                       ml(:,dim2)=ml(:,dim2)-2
                       mr(:,dim2)=mr(:,dim2)-2

                       derivatives(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3))=&
                            (derivatives(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) - &
                            (solnvec(iVar(var2),mr(1,1):mr(2,1),mr(1,2):mr(2,2),mr(1,3):mr(2,3)) + &
                            solnvec(iVar(var2),ml(1,1):ml(2,1),ml(1,2):ml(2,2),ml(1,3):ml(2,3)))) / 4*delta(dim2) !delta is 2x for cross derivatives - and we are averaging two derivatives
                       ml(:,dim2)=ml(:,dim2)+1
                       mr(:,dim2)=mr(:,dim2)+1                       
!                       derivatives=0
                    end if                       
                    

                    do var=1,nVars ! Accumulate predicted flux for each variable
                       if (iFactorB(var,var2,dim,dim2) /= 0) then
                          flux(var,mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) = &
                               flux(var,mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) + &
                               FactorB(var,var2,dim,dim2)*transportcoeffs(iFactorB(var,var2,dim,dim2),mb(1,1):mb(2,1),&
                                                                          mb(1,2):mb(2,2), mb(1,3):mb(2,3)) * &
                                                        derivatives(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3))
                       end if
                    end do
                 end if
              end do
           end do
           

           !Now dot the component fluxes at the current face to get the energy flux

           do var=1,nVars
              EnergyFlux(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) = &
                   EnergyFlux(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) - & !Why a minus sign?
                   flux(var,mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) * .5*dt*EnergyFluxFactor(var)* &
                   (solnvec(iEnergyFluxFactor(var),mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) + &
                   solnvec(iEnergyFluxFactor(var),ml(1,1):ml(2,1),ml(1,2):ml(2,2), ml(1,3):ml(2,3)))
           end do


           call Grid_getBlkData(blockID, CELL_FACEAREA, iface(dim), EXTERIOR, mB(1,:), faceAreas, datasizeEdges) !The upper limits of mB  change for each dim - but the lower limits are always the same

           EnergyFlux(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) = &
                EnergyFlux(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3)) * &
                faceAreas(mb(1,1):mb(2,1),mb(1,2):mb(2,2), mb(1,3):mb(2,3))
           
           
           ! Now do energy update by differencing fluxes in current direction
           !mb(HIGH,dim)=mb(HIGH,dim)-1 !Reset mb to Zone indices to update (and edges to 'left')
           mr=mc !Zone centers and edges to 'left'
           mr(:,dim)=mr(:,dim)+1 ! Edges to 'right'
           
           ! Finite volume update of zone energy
           solnvec(ENER_VAR,mc(1,1):mc(2,1), mc(1,2):mc(2,2), mc(1,3):mc(2,3)) = &
                solnvec(ENER_VAR,mc(1,1):mc(2,1), mc(1,2):mc(2,2), mc(1,3):mc(2,3)) + &
                (EnergyFlux(mc(1,1):mc(2,1),mc(1,2):mc(2,2), mc(1,3):mc(2,3)) - &
                EnergyFlux(mr(1,1):mr(2,1),mr(1,2):mr(2,2), mr(1,3):mr(2,3))) / &
                cellvolumes(mc(1,1):mc(2,1), mc(1,2):mc(2,2), mc(1,3):mc(2,3))
           
        end do
       

        call Grid_releaseBlkPtr(blockID, solnVec)

#ifndef FIXEDBLOCKSIZE
        deallocate(derivatives, transportCoeffs, flux, EnergyFlux, faceAreas, cellVolumes)
#endif        
        
     end do



#ifdef FIXEDBLOCKSIZE
     deallocate(derivatives, transportCoeffs, flux, EnergyFlux, faceAreas, cellVolumes)
#endif        

   end if


 end subroutine Diffuse_doEnergyFluxes
