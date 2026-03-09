!!****if* source/physics/Diffuse/localAPIdiff_getEdgeEfields
!!
!!  NAME 
!!
!!  diff_advanceMag
!!
!!  SYNOPSIS
!!
!!  call diff_advanceMag(integer(IN)                  :: blockID,
!!                       real(IN), pointer(:,:,:,:)   ::       U,
!!                       real(IN), dimension(:,:,:)   :: blockEz,
!!                       real(IN), dimension(:,:,:)   :: blockEy,
!!                       real(IN), dimension(:,:,:)   :: blockEx)
!!
!!  DESCRIPTION 
!!      This routine calculates the edge averaged electric fields for magnetic diffusion
!!          either by explicitly computing the face electric fields and averaging as is done in hydro
!!          or from a parallel resistor model using Ampere's Law
!!      
!!
!!
!! ARGUMENTS
!!
!!  blockID     - The ID of the block we're calculating the fields for
!!  U           - pointer to the cell-centered UNK data on the block
!!  blockE[zyx] - the edge-averaged electric fields
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!! We calculate the electric field where 4 cells come together at an edge
!! They should be oriented so that the positive field points in a right hand circulation
!!
!!             +---------------------+---------------------+                           
!!             |                     |                     |         ^y                  
!!             |                     |                     |         |                  
!!             |                     |                     |         |__>               
!!             |                     |                     |        z   x               
!!             |        Ump          |        Upp          |                           
!!             |                     |                     |                           
!!             |                     |                     |         ^z                     
!!             |                     |                     |         |                      
!!             |                     |                     |      <__|                   
!!             |                     |                     |      x   y                 
!!             +---------------------o---------------------+                           
!!             |                     |E                    |                           
!!             |                     |                     |          ^z                    
!!             |                     |                     |          |                     
!!             |                     |                     |          |__>                  
!!             |        Umm          |        Upm          |         x   y                  
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             +---------------------+---------------------+                           

!!
!!***

subroutine diff_getEdgeEfields(blockID, blkLimitsGC, U, blockEz, blockEy, blockEx)



#include "Flash.h"
#include "constants.h"

#define DIR_X 1
#define DIR_Y 2
#define DIR_Z 3

    implicit none
    integer, intent(IN) :: blockID
    integer, dimension(LOW:HIGH,MDIM), intent(IN) :: blkLimitsGC
    real, POINTER, dimension(:,:,:,:) :: U
#ifdef FIXEDBLOCKSIZE
          real, intent(OUT)           :: blockEz(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)

          real, intent(OUT), OPTIONAL :: blockEy(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)

          real, intent(OUT), OPTIONAL :: blockEx(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)
#else
          real, intent(OUT)           :: blockEz(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1, &
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )

          real, intent(OUT), OPTIONAL :: blockEy(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1,&
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )

          real, intent(OUT), OPTIONAL :: blockEx(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1, &
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )
#endif

    return

end subroutine diff_getEdgeEfields
