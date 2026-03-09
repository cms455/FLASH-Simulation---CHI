!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_uhypreGetEdgeB
!!
!!  NAME
!!
!!    gr_uhypreGetEdgeB
!!
!!  SYNOPSIS
!!
!!    call gr_uhypreGetEdgeB (integer, intent(IN) :: direction
!!                           integer, intent(IN) :: edgedirection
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
!!   flux         : iFactorB*Area is stored in the flux vector (done only on the
!!                  outer cells, as they are the ones to be exchanged).
!!
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!!***

!!REORDER(4): solnVec


subroutine gr_uhypreGetEdgeB (direction, edgedirection, iFactorB, blkLimits, blkLimitsGC, solnVec, edge, avgMethod, blockID)
  
  use Timers_interface, ONLY : Timers_start, Timers_stop  
  use Grid_parabolicProblem, ONLY: ARITHMETIC_MEAN, HARMONIC_MEAN, avgCoeffs
  
  implicit none
  
#include "Flash.h"  
#include "constants.h"
  
  integer, intent(IN) :: direction
  integer, intent(IN) :: edgedirection
  integer, dimension(:), intent(IN) :: iFactorB
  integer, intent(IN) :: blkLimits (2,MDIM) 
  integer, intent(IN) :: blkLimitsGC (2,MDIM)
  
  real, intent(IN)    :: solnVec(NUNK_VARS, blkLimitsGC(HIGH,IAXIS), &
                                            blkLimitsGC(HIGH,JAXIS), &
                                            blkLimitsGC(HIGH,KAXIS))   
  
  real, pointer, intent(INOUT) :: edge(:,:,:,:,:)
  integer, intent(in) :: avgMethod
  integer, intent(in) :: blockID

  integer :: BoxLow  (MDIM)
  integer :: BoxHigh (MDIM)  
  
  integer :: i,j,k, ix(4), jy(4), kz(4), iflux, iface
  integer :: istep(3), i1(3), i2(3), i3(3), ir(3)
  integer,parameter :: fpv = 2**(NDIM-1) ! fluxes per variable
  
  call Timers_start("gr_uhypreGetEdgeB")      
  
  BoxLow (IAXIS)  = blkLimits(LOW,IAXIS)
  BoxLow (JAXIS)  = blkLimits(LOW,JAXIS)
  BoxLow (KAXIS)  = blkLimits(LOW,KAXIS)  
  BoxHigh(IAXIS)  = blkLimits(HIGH,IAXIS)+1
  BoxHigh(JAXIS)  = blkLimits(HIGH,JAXIS)+1
  BoxHigh(KAXIS)  = blkLimits(HIGH,KAXIS)+1

  ! Setup offsets for averaging
  ! Locations are i, i+i1, i+i2, and i+i3

  i1 = 0
  i1(direction)=-1
  i2=-1
  i2(edgedirection)=0
  i3=i1+i2

  istep = 2

  ix = 0
  jy = 0
  kz = 0
  
  BoxHigh(edgedirection) = BoxHigh(edgedirection)-1  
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
    
  do k = BoxLow(KAXIS), BoxHigh(KAXIS), istep(3)
     do j = BoxLow(JAXIS), BoxHigh(JAXIS), istep(2)
        do i = BoxLow(IAXIS), BoxHigh(IAXIS), istep(1)                                           
           ir=(/i,j,k/)
           if (ir(direction) == BoxLow(direction)) then
              ir(direction)=1
           else
              ir(direction)=2
           end if
           do iface = 1, fpv              
              do iflux = 1,size(iFactorB)
                 edge((iflux-1)*fpv+iface    ,ir(1)+ix(iface)   ,ir(2)+jy(iface)   ,ir(3)+kz(iface), blockID) = avgCoeffs( &
                      solnVec(iFactorB(iflux),i+ix(iface)       ,j+jy(iface)       ,k+kz(iface)), &
                      solnVec(iFactorB(iflux),i+ix(iface)+i1(1) ,j+jy(iface)+i1(2) ,k+kz(iface)+i1(3)), &
                      solnVec(iFactorB(iflux),i+ix(iface)+i2(1) ,j+jy(iface)+i2(2) ,k+kz(iface)+i2(3)), &
                      solnVec(iFactorB(iflux),i+ix(iface)+i3(1) ,j+jy(iface)+i3(2) ,k+kz(iface)+i3(3)),  &
                      avgMethod)
              end do
           end do
           
        end do
     end do
  end do
  
  
  call Timers_stop("gr_uhypreGetEdgeB") 
  
  return
  
end subroutine gr_uhypreGetEdgeB
