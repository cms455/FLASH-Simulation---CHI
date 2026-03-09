subroutine diff_staggeredDivB(blockCount, blockList, dt, theta, update)
#include "Flash.h"
#include "constants.h"

      use Grid_interface, only: Grid_getBlkPtr, Grid_releaseBlkPtr, Grid_getBlkIndexLimits, Grid_getDeltas, &
                                Grid_conserveField
      use Diffuse_data, only: diff_geometry
      use diff_interface, only: diff_getEdgeEfields

      implicit none

      integer                       , intent(IN) :: blockCount
      real                          , intent(IN) :: dt, theta
      logical                       , intent(IN) :: update
      integer, dimension(blockCount), intent(IN) :: blockList


      integer :: lb, i, j, k, blockID
      integer :: ilo, jlo, klo
      integer :: ihi, jhi, khi
      integer, dimension(MDIM) :: datasize
      integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC 

      real, POINTER, DIMENSION(:,:,:,:) :: facexData, faceyData, facezData, newE, solnVec
      real,  allocatable,  dimension(:):: xCenter
      real :: rc, rp, rm, Ap,  Am, dV
      real :: Efac
      real :: dx, dy, dz
      real, dimension(MDIM) :: del

#ifdef FIXEDBLOCKSIZE
      real :: blockEz(GRID_ILO_GC:GRID_IHI_GC+1,&
                      GRID_JLO_GC:GRID_JHI_GC+1,&
                      GRID_KLO_GC:GRID_KHI_GC +1)
#if NDIM > 2
      real :: blockEy(GRID_ILO_GC:GRID_IHI_GC+1,&
                      GRID_JLO_GC:GRID_JHI_GC+1,&
                      GRID_KLO_GC:GRID_KHI_GC +1)

      real :: blockEx(GRID_ILO_GC:GRID_IHI_GC+1,&
                      GRID_JLO_GC:GRID_JHI_GC+1,&
                      GRID_KLO_GC:GRID_KHI_GC +1)
#endif
#else
      real, allocatable, dimension(:,:,:) :: blockEz, blockEy, blockEx
#endif

#if NFACE_VARS > 0

      if (update) then
         Efac = 1.
      else
         Efac = 0.
      endif

      do lb = 1, blockCount
         blockID = blockList(lb)
         call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
         datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1

         !calculate electric fields
         call Grid_getBlkPtr(blockID, solnVec)
        call Grid_getBlkPtr(blockID,newE,SCRATCH)
#if NDIM > 2
        call allocBlockE(datasize, blockEz, blockEy, blockEx)
        call diff_getEdgeEfields(blockID, blkLimitsGC, solnVec, blockEz ,blockEy, blockEx )
#else
        call allocBlockE(datasize, blockEz)
        call diff_getEdgeEfields(blockID, blkLimitsGC, solnVec, blockEz )
#endif

        newE(EZ_SCRATCH_GRID_VAR,:,:,:) = Efac*newE(EZ_SCRATCH_GRID_VAR,:,:,:) + theta*blockEz
#if NDIM > 2
        newE(EY_SCRATCH_GRID_VAR,:,:,:) = Efac*newE(EY_SCRATCH_GRID_VAR,:,:,:) + theta*blockEy
        newE(EX_SCRATCH_GRID_VAR,:,:,:) = Efac*newE(EX_SCRATCH_GRID_VAR,:,:,:) + theta*blockEx
#endif

#ifndef FIXEDBLOCKSIZE
        if (allocated(blockEz)) deallocate(blockEz)
        if (allocated(blockEy)) deallocate(blockEy)
        if (allocated(blockEx)) deallocate(blockEx)
#endif

        call Grid_releaseBlkPtr(blockID, solnVec)
        call Grid_releaseBlkPtr(blockID, newE, SCRATCH)
     end do
     ! if we're not updating face-fields in this pass return
     if (update) then
        call Grid_conserveField()
        do lb = 1, blockCount
           blockID = blockList(lb)
           call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
           datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1
           ilo = blkLimits(LOW,IAXIS)
           ihi = blkLimits(HIGH,IAXIS) 
           jlo = blkLimits(LOW,JAXIS)
           jhi = blkLimits(HIGH,JAXIS) 
           klo = blkLimits(LOW,KAXIS)
           khi = blkLimits(HIGH,KAXIS)

           call Grid_getDeltas(blockID, del)
           dx = del(IAXIS)
           dy = del(JAXIS)
           dz = del(KAXIS)
           if (diff_geometry == CARTESIAN) then
              rc = 1.
              rp = 1.
              rm = 1.
              Ap = 1.
              Am = 1.
              dV = dx
           else
              allocate(xCenter(blkLimitsGC(HIGH,IAXIS)))
              call Grid_getCellCoords(IAXIS,blockID,CENTER,.true.,xCenter,blkLimitsGC(HIGH,IAXIS))
           endif

           call Grid_getBlkPtr(blockID,newE,SCRATCH)
           call Grid_getBlkPtr(blockID, facexData, FACEX)
           call Grid_getBlkPtr(blockID, faceyData, FACEY)
#if NDIM > 2
           call Grid_getBlkPtr(blockID, facezData, FACEZ)
#endif

           ! update face fields
           do k = klo, khi+K3D
              do j = jlo, jhi+K2D
                 do i = ilo, ihi+1
                    if (diff_geometry == CYLINDRICAL) then
                       rc = xCenter(i)            
                       rp = xCenter(i) + 0.5*dx
                       rm = xCenter(i) - 0.5*dx
                       Ap  = abs(rp)
                       Am  = abs(rm)
                       dV  = abs(rc)*dx
                    endif

                    if (j < jhi+1 .and. k < khi+1) then
                       facexData(MAG_FACE_VAR,i,j,k) = facexData(MAG_FACE_VAR,i,j,k) &
#if NDIM > 2
                             +dt/dz*(newE(EY_SCRATCH_GRID_VAR,i,j,k+1) - newE(EY_SCRATCH_GRID_VAR,i,j,k))&
#endif
                             -dt/dy*(newE(EZ_SCRATCH_GRID_VAR,i,j+1,k) - newE(EZ_SCRATCH_GRID_VAR,i,j,k))
                    endif

                    if (i < ihi+1 .and. k < khi+1) then
                       faceyData(MAG_FACE_VAR,i,j,k) = faceyData(MAG_FACE_VAR,i,j,k) &
#if NDIM > 2
                             -dt/dz*(newE(EY_SCRATCH_GRID_VAR,i,j,k+1) - newE(EY_SCRATCH_GRID_VAR,i,j,k))&
#endif
                             -dt/dV*(-Ap*newE(EZ_SCRATCH_GRID_VAR,i+1,j,k) + Am*newE(EZ_SCRATCH_GRID_VAR,i,j,k))
                    endif

#if NDIM > 2
                    if (i < ihi+1 .and. j < jhi+1) then
                       facezData(MAG_FACE_VAR,i,j,k) = facezData(MAG_FACE_VAR,i,j,k) &
                             +dt/dy*(newE(EX_SCRATCH_GRID_VAR,i,j+1,k) - newE(EX_SCRATCH_GRID_VAR,i,j,k))&
                             -dt/dx*(newE(EY_SCRATCH_GRID_VAR,i+1,j,k) - newE(EY_SCRATCH_GRID_VAR,i,j,k))
                    endif
#endif
                 end do
              end do
           end do

           if (allocated(xCenter)) deallocate(xCenter)
           call Grid_releaseBlkPtr(blockID, facexData, FACEX)
           call Grid_releaseBlkPtr(blockID, faceyData, FACEY)
#if NDIM > 2
           call Grid_releaseBlkPtr(blockID, facezData, FACEZ)
#endif

        call Grid_releaseBlkPtr(blockID, solnVec)
        call Grid_releaseBlkPtr(blockID, newE, SCRATCH)
      end do
   endif
#endif // NFACE_VARS > 0




   contains

      subroutine allocBlockE(datasize, blockEz, blockEy, blockEx)
            implicit none
#ifdef FIXEDBLOCKSIZE
            real, dimension(:,:,:), intent(IN), optional :: blockEx, blockEy, blockEz
#else
            real, dimension(:,:,:), allocatable, intent(OUT), optional :: blockEx, blockEy, blockEz
#endif
            integer, dimension(MDIM), intent(IN) :: datasize
#ifndef FIXEDBLOCKSIZE
            if (present(blockEz)) allocate(blockEz(datasize(IAXIS)+1,datasize(JAXIS)+1,datasize(KAXIS)+1))
            if (present(blockEy)) allocate(blockEy(datasize(IAXIS)+1,datasize(JAXIS)+1,datasize(KAXIS)+1))
            if (present(blockEx)) allocate(blockEx(datasize(IAXIS)+1,datasize(JAXIS)+1,datasize(KAXIS)+1))
#endif
            return
      end subroutine allocBlockE
end subroutine diff_staggeredDivB
