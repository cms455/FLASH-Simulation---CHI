!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_raysBlockIDInfo
!!
!! NAME
!!
!!  thsc_raysBlockIDInfo
!!
!! SYNOPSIS
!!
!!  call thsc_raysBlockIDInfo ()
!!
!! DESCRIPTION
!!
!!  Extracts from the rays array the following information about the block ID's:
!!
!!                  1) the # of different block ID's
!!                  2) all unique block ID's
!!                  3) the # of rays for each block ID
!!
!!  This information is extracted from a given linear array of block ID's without
!!  reordering. The algorithm simply loops over the entire array of block ID's and
!!  records any changes in these numbers. This means that even if a pair of block ID's
!!  has identical value but each occurs in separate places of the array, the code
!!  registers this as two separate block ID's. Hence the minimum number of different
!!  block ID's is found only when the block ID array is completely ordered.
!!  Unordered block ID arrays do not lead to a fault, but only diminish performance.
!!
!! NOTES
!!
!!***

subroutine thsc_raysBlockIDInfo ()

  use ThomsonScattering_data, ONLY : thsc_rayBlockID,       &
                                     thsc_rayBlockIDCount,  &
                                     thsc_rayCount,         &
                                     thsc_rayNumberBlockID, &
                                     thsc_rays

  implicit none

#include "ThomsonScattering.h"

  integer :: blockID
  integer :: blockIDprev
  integer :: number
  integer :: ray
!
!
!     ...Analyze the block ID info of the rays array and store for future reference:
!        1) the # of different block ID's, 2) all unique block ID's and 3) the # of rays
!        for each block ID. This is done in a two-stage pass through the rays array in
!        order to avoid fixed size declarations of the new block ID info arrays involved.
!
!        If no rays are present, do nothing.
!
!           
  if (thsc_rayCount == 0) then
      thsc_rayBlockIDCount = 0
  else

      if (allocated  (thsc_rayNumberBlockID)) then
          deallocate (thsc_rayNumberBlockID)
      end if

      if (allocated  (thsc_rayBlockID)) then
          deallocate (thsc_rayBlockID)
      end if
!
!
!     ...1st stage: determine # of different block ID's.
!
!           
      thsc_rayBlockIDCount = 1
      blockIDprev = int (thsc_rays (TRAY_BLCK,1))

      do ray = 1,thsc_rayCount

         blockID = int (thsc_rays (TRAY_BLCK,ray))

         if (blockID /= blockIDprev) then
             thsc_rayBlockIDCount = thsc_rayBlockIDCount + 1
             blockIDprev = blockID
         end if
      end do

      allocate (thsc_rayNumberBlockID (1:thsc_rayBlockIDCount))
      allocate (thsc_rayBlockID       (1:thsc_rayBlockIDCount))
!
!
!     ...2nd stage: store all unique block ID's and the # of rays for each block ID.
!
!           
      number = 0
      thsc_rayBlockIDCount = 1
      blockIDprev = int (thsc_rays (TRAY_BLCK,1))

      do ray = 1,thsc_rayCount

         blockID = int (thsc_rays (TRAY_BLCK,ray))

         if (blockID /= blockIDprev) then
             thsc_rayNumberBlockID (thsc_rayBlockIDCount) = number
             thsc_rayBlockID       (thsc_rayBlockIDCount) = blockIDprev
             number = 1
             thsc_rayBlockIDCount = thsc_rayBlockIDCount + 1
             blockIDprev = blockID
         else
             number = number + 1
         end if
     end do

     thsc_rayNumberBlockID (thsc_rayBlockIDCount) = number
     thsc_rayBlockID       (thsc_rayBlockIDCount) = blockIDprev

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_raysBlockIDInfo
