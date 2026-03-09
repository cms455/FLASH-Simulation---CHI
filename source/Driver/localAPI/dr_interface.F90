!!****ih* source/Driver/localAPI/dr_interface
!!
!! NAME
!!
!!  dr_interface
!!
!! SYNOPSIS
!!
!!  use dr_interface
!!
!! DESCRIPTION
!!
!!  Interfaces for some subprograms private to the DriverMain subunit.
!!
!!  These are subprograms used in Driver implementations.
!!
!!***

module dr_interface
#include "constants.h"
#include "Flash.h"
  implicit none

  interface
     subroutine dr_computePosDefDt( blockID,       &
          uxgrid, &
          uygrid, &
          uzgrid, &
          blkLimits, blkLimitsGC, &
          U,  dtCheck, dtMinLoc,  &
          extraInfo)
       implicit none
       !! Arguments type declaration ------------------------------------------
       integer, intent(IN) :: blockID 
       integer,dimension(LOW:HIGH,MDIM), intent(IN) :: blkLimits,blkLimitsGC

#ifdef FIXEDBLOCKSIZE
       real, dimension(GRID_ILO_GC:GRID_IHI_GC), intent(IN) :: uxgrid
       real, dimension(GRID_JLO_GC:GRID_JHI_GC), intent(IN) :: uygrid
       real, dimension(GRID_KLO_GC:GRID_KHI_GC), intent(IN) :: uzgrid
#else
       real, dimension(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)), intent(IN) :: uxgrid
       real, dimension(blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)), intent(IN) :: uygrid
       real, dimension(blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)), intent(IN) :: uzgrid
#endif

       real, pointer         :: U(:,:,:,:)
       real,   intent(INOUT) :: dtCheck
       integer,intent(INOUT) :: dtMinLoc(5)
       real, OPTIONAL,intent(INOUT) :: extraInfo
     end subroutine dr_computePosDefDt
  end interface

end module dr_interface
