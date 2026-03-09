!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_xraysBlockIDInfo
!!
!! NAME
!!
!!  xray_xraysBlockIDInfo
!!
!! SYNOPSIS
!!
!!  call xray_xraysBlockIDInfo ()
!!
!! DESCRIPTION
!!
!!  Extracts from the X-rays array the following information about the block ID's:
!!
!!                  1) the # of different block ID's
!!                  2) all unique block ID's
!!                  3) the # of X-rays for each block ID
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

subroutine xray_xraysBlockIDInfo ()

  use XrayImaging_data,  ONLY : xray_XrayBlockID,       &
                                xray_XrayBlockIDCount,  &
                                xray_XrayCount,         &
                                xray_XrayNumberBlockID, &
                                xray_Xrays

  implicit none

#include "XrayImaging.h"

  integer :: blockID
  integer :: blockIDprev
  integer :: number
  integer :: xray
!
!
!     ...Analyze the block ID info of the X-rays array and store for future reference:
!        1) the # of different block ID's, 2) all unique block ID's and 3) the # of X-rays
!        for each block ID. This is done in a two-stage pass through the X-rays array in
!        order to avoid fixed size declarations of the new block ID info arrays involved.
!
!        If no X-rays are present, do nothing.
!
!           
  if (xray_XrayCount == 0) then
      xray_XrayBlockIDCount = 0
      return
  end if

  if (allocated  (xray_XrayNumberBlockID)) then
      deallocate (xray_XrayNumberBlockID)
  end if

  if (allocated  (xray_XrayBlockID)) then
      deallocate (xray_XrayBlockID)
  end if
!
!
!     ...1st stage: determine # of different block ID's.
!
!           
  xray_XrayBlockIDCount = 1
  blockIDprev = int (xray_Xrays (XRAY_BLCK,1))

  do xray = 1,xray_XrayCount

     blockID = int (xray_Xrays (XRAY_BLCK,xray))

     if (blockID /= blockIDprev) then
         xray_XrayBlockIDCount = xray_XrayBlockIDCount + 1
         blockIDprev = blockID
     end if
  end do

  allocate (xray_XrayNumberBlockID (1:xray_XrayBlockIDCount))
  allocate (xray_XrayBlockID       (1:xray_XrayBlockIDCount))
!
!
!     ...2nd stage: store all unique block ID's and the # of X-rays for each block ID.
!
!           
  number = 0
  xray_XrayBlockIDCount = 1
  blockIDprev = int (xray_Xrays (XRAY_BLCK,1))

  do xray = 1,xray_XrayCount

     blockID = int (xray_Xrays (XRAY_BLCK,xray))

     if (blockID /= blockIDprev) then
         xray_XrayNumberBlockID (xray_XrayBlockIDCount) = number
         xray_XrayBlockID       (xray_XrayBlockIDCount) = blockIDprev
         number = 1
         xray_XrayBlockIDCount = xray_XrayBlockIDCount + 1
         blockIDprev = blockID
     else
         number = number + 1
     end if
  end do

  xray_XrayNumberBlockID (xray_XrayBlockIDCount) = number
  xray_XrayBlockID       (xray_XrayBlockIDCount) = blockIDprev
!
!
!     ...Ready!
!
!
  return
end subroutine xray_xraysBlockIDInfo
