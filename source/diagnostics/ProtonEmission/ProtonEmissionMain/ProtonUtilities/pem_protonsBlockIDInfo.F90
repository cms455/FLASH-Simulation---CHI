!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_protonsBlockIDInfo
!!
!! NAME
!!
!!  pem_protonsBlockIDInfo
!!
!! SYNOPSIS
!!
!!  call pem_protonsBlockIDInfo ()
!!
!! DESCRIPTION
!!
!!  Extracts from the emission protons array the following information about the
!!  block ID's:
!!
!!                  1) the # of different block ID's
!!                  2) all unique block ID's
!!                  3) the # of protons for each block ID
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

subroutine pem_protonsBlockIDInfo ()

  use ProtonEmission_data,   ONLY : pem_protonBlockID,       &
                                    pem_protonBlockIDCount,  &
                                    pem_protonCount,         &
                                    pem_protonNumberBlockID, &
                                    pem_protons

  implicit none

#include "ProtonEmission.h"

  integer :: blockID
  integer :: blockIDprev
  integer :: number
  integer :: proton
!
!
!     ...Analyze the block ID info of the protons array and store for future reference:
!        1) the # of different block ID's, 2) all unique block ID's and 3) the # of protons
!        for each block ID. This is done in a two-stage pass through the protons array in
!        order to avoid fixed size declarations of the new block ID info arrays involved.
!
!        If no protons are present, do nothing.
!
!           
  if (pem_protonCount == 0) then
      pem_protonBlockIDCount = 0
  else

      if (allocated  (pem_protonNumberBlockID)) deallocate (pem_protonNumberBlockID)
      if (allocated  (pem_protonBlockID)      ) deallocate (pem_protonBlockID)
!
!
!     ...1st stage: determine # of different block ID's.
!
!           
      pem_protonBlockIDCount = 1
      blockIDprev = int (pem_protons (EMPROTON_BLCK,1))

      do proton = 1,pem_protonCount

         blockID = int (pem_protons (EMPROTON_BLCK,proton))

         if (blockID /= blockIDprev) then
             pem_protonBlockIDCount = pem_protonBlockIDCount + 1
             blockIDprev = blockID
         end if
      end do

      allocate (pem_protonNumberBlockID (1:pem_protonBlockIDCount))
      allocate (pem_protonBlockID       (1:pem_protonBlockIDCount))
!
!
!     ...2nd stage: store all unique block ID's and the # of protons for each block ID.
!
!           
      number = 0
      pem_protonBlockIDCount = 1
      blockIDprev = int (pem_protons (EMPROTON_BLCK,1))

      do proton = 1,pem_protonCount

         blockID = int (pem_protons (EMPROTON_BLCK,proton))

         if (blockID /= blockIDprev) then
             pem_protonNumberBlockID (pem_protonBlockIDCount) = number
             pem_protonBlockID       (pem_protonBlockIDCount) = blockIDprev
             number = 1
             pem_protonBlockIDCount = pem_protonBlockIDCount + 1
             blockIDprev = blockID
         else
             number = number + 1
         end if
     end do

     pem_protonNumberBlockID (pem_protonBlockIDCount) = number
     pem_protonBlockID       (pem_protonBlockIDCount) = blockIDprev

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine pem_protonsBlockIDInfo
