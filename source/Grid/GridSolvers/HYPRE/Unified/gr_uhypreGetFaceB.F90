!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_uhypreGetFaceB
!!
!!  NAME
!!
!!    gr_uhypreGetFaceB
!!
!!  SYNOPSIS
!!
!!    call gr_uhypreGetFaceB (integer, intent(IN) :: direction
!!                           integer, intent(IN) :: iFactorB
!!                           integer, intent(IN) :: blkLimits (2,MDIM)
!!                           integer, intent(IN) :: blkLimitsGC (2,MDIM)
!!                           real, intent(IN)    :: solnVec(NUNK_VARS,blkLimitsGC(HIGH,IAXIS),
!!                                                                    blkLimitsGC(HIGH,JAXIS), 
!!                                                                    blkLimitsGC(HIGH,KAXIS))
!!                           real, intent(INOUT) :: flux(NFLUXES,blkLimitsGC(HIGH,IAXIS), 
!!                                                               blkLimitsGC(HIGH,JAXIS), 
!!                                                               blkLimitsGC(HIGH,KAXIS)))
!!
!!  DESCRIPTION 
!!   This routine helps to compute iFactorB*AREA on fine-coarse boundaries. 
!!
!! ARGUMENTS
!!   direction    : IAXIS/JAXIS/KAXIS (direction along which flux is to be computed).
!!   iFactorB     : Conductivity/Opacitiy.  
!!   blkLimitsGC  : an array that holds the lower and upper indices of the
!!                  section of block with the guard cells.
!!   blkLimits    : an array that holds the lower and upper indices of the
!!                  section of block without the guard cells. 
!!   solnVec      : SolnVec(:,:,:,:) corresponding to a block.
!!   flux         : This is paramesh array flux_x, flux_y, or flux_z which goes from 1:blkLimits+2*NGUARD
!!   area         : 3D array sized appropriately to store zone areas along left/right boundary etc...
!!
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!!***

!!REORDER(4): solnVec



subroutine gr_uhypreGetFaceB (direction, iFactorB, blkLimits, blkLimitsGC, solnVec, flux, area, avgMethod, blockID)
  
#include "Flash.h"  
  use Timers_interface, ONLY : Timers_start, Timers_stop  
  use Grid_parabolicProblem, ONLY: avgCoeffs
#ifdef FLASH_GRID_PARAMESH
  use physicaldata, ONLY: consv_flux_densities  
#endif
  implicit none
  
#include "constants.h"
  
  integer, intent(IN) :: direction
  integer, dimension(:), intent(IN) :: iFactorB
  integer, intent(IN) :: blkLimits (2,MDIM) 
  integer, intent(IN) :: blkLimitsGC (2,MDIM)
  
  real, intent(IN)    :: solnVec(NUNK_VARS, blkLimitsGC(HIGH,IAXIS), &
                                            blkLimitsGC(HIGH,JAXIS), &
                                            blkLimitsGC(HIGH,KAXIS))     
  real, intent(INOUT), pointer :: flux(:,:,:,:,:)
  real, intent(IN), DIMENSION(:,:,:), pointer :: area
  integer, intent(in) :: avgMethod
  integer, intent(in) :: blockID


  integer :: BoxLow  (MDIM)
  integer :: BoxHigh (MDIM)  
  
  integer :: i,j,k, ix(4), jy(4), kz(4), iflux, iface
  integer :: istep(3), i1(3), iq(3), ir(3)
  integer,parameter :: fpv = 2**(NDIM-1) ! fluxes per variable

  real :: scaleFlux  
  call Timers_start("gr_uhypreGetFaceB")      

#ifdef FLASH_GRID_PARAMESH
  if (consv_flux_densities) then
     ! Code will average coarse face values to get parent value - and only one of them
     ! has the value we actually want - so we need to multiply the 'fluxes' here by 2**(NDIM-1)
     ! If we were conserving fluxes - then the face values would be summed - and it would not be necessary to scale the fluxes.
     scaleFlux = 2**(NDIM-1)
  else
     scaleFlux = 1.0
  end if

  
  BoxLow (IAXIS)  = blkLimits(LOW,IAXIS)
  BoxLow (JAXIS)  = blkLimits(LOW,JAXIS)
  BoxLow (KAXIS)  = blkLimits(LOW,KAXIS)  
  BoxHigh(IAXIS)  = blkLimits(HIGH,IAXIS)
  BoxHigh(JAXIS)  = blkLimits(HIGH,JAXIS)
  BoxHigh(KAXIS)  = blkLimits(HIGH,KAXIS)
  
  ix = 0
  jy = 0
  kz = 0
  
  i1=0
  i1(direction)=-1

  BoxHigh(direction) = BoxHigh(direction) + 1
  istep = 2
  istep(direction)=BoxHigh(direction)-BoxLow(direction)

  select case (direction)
     
  case (IAXIS)
     
     jy(2) = K2D
     jy(4) = K2D           
     kz(3) = K3D
     kz(4) = K3D     

  case (JAXIS)
     
     ix(2) = 1     
     ix(4) = 1
     kz(3) = K3D
     kz(4) = K3D     
     
  case (KAXIS)
     
     ix(2) = 1     
     ix(4) = 1          
     jy(3) = 1
     jy(4) = 1
     
  end select
  


  ! (/i,j,k/) is index in external index space
  ! ir is index in internal index space (though flattened to size 2 along the appropriate direction)
  ! iq is index in paramesh NGUARD space (which I think is the same as external) though flattened as well.
  do k = BoxLow(KAXIS), BoxHigh(KAXIS), istep(3)
     do j = BoxLow(JAXIS), BoxHigh(JAXIS), istep(2)
        do i = BoxLow(IAXIS), BoxHigh(IAXIS), istep(1)
           ir=(/i,j,k/)
           if (ir(direction)==BoxLow(direction)) then
              ir(direction)=1
           else
              ir(direction)=2
           end if
           do iface = 1, fpv              
              flux(1:size(iFactorB)*fpv,ir(1)+ix(iface), ir(2)+jy(iface), ir(3)+kz(iface), blockID) = 0 !Zero out the empty slots so they don't get restricted
              do iflux = 1,size(iFactorB)
                 flux((iflux-1)*fpv + iface ,ir(1)+ix(iface), ir(2)+jy(iface), ir(3)+kz(iface), blockID) = avgCoeffs( &
                      solnVec(iFactorB(iflux),i+ix(iface)      ,j+jy(iface)      ,k+kz(iface)), &
                      solnVec(iFactorB(iflux),i+ix(iface)+i1(1),j+jy(iface)+i1(2),k+kz(iface)+i1(3)), avgMethod) * &
                      area(ir(1)+ix(iface), ir(2)+jy(iface), ir(3)+kz(iface))*scaleFlux
              end do
           end do
        end do
     end do
  end do  
#endif //FLASH_GRID_PARAMESH
  call Timers_stop("gr_uhypreGetFaceB") 
  
  return
  
end subroutine gr_uhypreGetFaceB
