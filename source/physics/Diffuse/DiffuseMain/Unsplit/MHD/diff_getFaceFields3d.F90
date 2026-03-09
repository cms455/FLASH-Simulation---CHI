!!****if* /Users/adamreyes/Documents/research/repos/FLASH/harm/source/physics/Diffuse/DiffuseMain/Unsplit/MHD/diff_getFaceFields3d
!!
!! NAME
!!
!! 
!!
!! SYNOPSIS
!!
!! call diff_getFaceFields3d(integer(IN)  :: blockCount(BLOCKCOUNT),
!!                           integer(IN)  :: blockList(BLOCKCOUNT),
!!                           integer(IN)  :: blockCount)
!!
!! DESCRIPTION
!!
!!   reconstructs the divergence-free face magnetic fields from the divergence-free cell-centered fields
!!
!! ARGUMENTS
!!
!!   blockList : list of blocks where fields must be calculated
!!   blockCount : number of blocks in the list
!!
!! NOTES
!!   
!!***

subroutine diff_getFaceFields3d(blockCount, blockList)
#include "Flash.h"
#include "constants.h"
      use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, Grid_getBlkRefineLevel, &
                                 Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getDeltas, Grid_conserveField
      use diff_interface, only: diff_getEdgeEfields

      implicit none
      integer, intent(IN) :: blockCount
      integer, dimension(blockCount), intent(IN) :: blockList

#if NFACE_VARS > 0

      integer :: lb, blockID
      integer :: i,j,k
      integer :: ilo, jlo, ihi, jhi, klo, khi
      integer, dimension(2,MDIM):: blkLimitsGC, blkLimits
      real, POINTER, DIMENSION(:,:,:,:) :: U
      real, POINTER, DIMENSION(:,:,:,:) :: facexData, faceyData, facezData

      real :: dxidy, dyidx, dxi, dyi, eta
      real, dimension(MDIM) :: del


      do lb = 1, blockCount
         blockID = blockList(lb)
         call Grid_getBlkPtr(blockID, U)
         call Grid_getBlkPtr(blockID,facexData,FACEX)
         call Grid_getBlkPtr(blockID,faceyData,FACEY)
         call Grid_getBlkPtr(blockID,facezData,FACEZ)

         call Grid_getDeltas(blockID, del)
         dxidy = 2.*del(IAXIS)/del(JAXIS)
         dyidx = 2.*del(JAXIS)/del(IAXIS)

         call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
         ilo = blkLimits(LOW,IAXIS)
         ihi = blkLimits(HIGH,IAXIS) 
         jlo = blkLimits(LOW,JAXIS)
         jhi = blkLimits(HIGH,JAXIS) 
         klo = blkLimits(LOW,KAXIS)
         khi = blkLimits(HIGH,KAXIS) 
         do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS) + K3D
            do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS) + K2D
               do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS) + 1
                  if (j < jhi+1 .and. k < khi+1) then
                     facexData(MAG_FACE_VAR,i,j,k) = U(MAGX_VAR,i  ,j+1,k) + U(MAGX_VAR,i-1,j+1,k) + U(MAGX_VAR,i,j-1,k) + &
                                                     U(MAGX_VAR,i-1,j-1,k) +6.*( U(MAGX_VAR,i,j,k) + U(MAGX_VAR,i-1,j,k))+ &
                                              dxidy*(U(MAGY_VAR,i  ,j+1,k) + U(MAGY_VAR,i-1,j-1,k) - &
                                                     U(MAGY_VAR,i-1,j+1,k) - U(MAGY_VAR,i  ,j-1,k) )  
                     facexData(MAG_FACE_VAR,i,j,k) = 1./16.*facexData(MAG_FACE_VAR,i,j,k)

                  endif

                  if (i < ihi+1 .and. k < khi+1) then
                     faceyData(MAG_FACE_VAR,i,j,k) = U(MAGY_VAR,i-1,j-1,k) + U(MAGY_VAR,i-1,j  ,k) + U(MAGY_VAR,i+1,j-1,k) + &
                                                     U(MAGY_VAR,i+1,j  ,k) +6.*( U(MAGY_VAR,i,j,k) + U(MAGY_VAR,i  ,j-1,k))+ &
                                              dyidx*(U(MAGX_VAR,i+1,j  ,k) + U(MAGX_VAR,i-1,j-1,k) - &
                                                     U(MAGX_VAR,i-1,j  ,k) - U(MAGX_VAR,i+1,j-1,k) )  
                     faceyData(MAG_FACE_VAR,i,j,k) = 1./16.*faceyData(MAG_FACE_VAR,i,j,k)

                  endif

                  if (i < ihi+1 .and. j < jhi+1) then
                     facezData(MAG_FACE_VAR,i,j,k) = 0.5*(U(MAGZ_VAR,i,j,k-1) + U(MAGZ_VAR,i,j,k))
                  endif
               enddo
            enddo
         enddo

         call Grid_releaseBlkPtr(blockID, U)
         call Grid_releaseBlkPtr(blockID, facexData, FACEX)
         call Grid_releaseBlkPtr(blockID, faceyData, FACEY)
         call Grid_releaseBlkPtr(blockID, facezData, FACEZ)
      enddo !lb = 1, blockCount

      call Grid_fillGuardCells(FACES,ALLDIR)

#endif
      return

end subroutine diff_getFaceFields3d
