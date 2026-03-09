!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/MHD/Diffuse_getQOhm
!!
!!  NAME 
!!
!!  Diffuse_getQOhm
!!
!!  SYNOPSIS
!!
!!  Determine ohmic heating rate for a given block.
!!
!!  This implementation offers two methods: an edge-based method and a 
!!  zone-based method.
!!
!!  The edge-based method takes curl(B) in cylindrical or cartesian geometry with
!!  adjacent zones or faces to calculate an edge-centered enclosed current I_edge. To
!!  determine the ohmic heating in zones adjacent to the edge of interest,
!!  the adjacent zones are considered to be resistors in parallel and the
!!  current density and ohmic heating are apportioned accordingly.
!!
!!  The zone-centered method calculates zone-centered current density J
!!  and a zone-centered E and determines the ohmic heating rate from J \dot E
!!
!!  DESCRIPTION 
!!
!!  ARGUMENTS
!!      
!! NOTES:
!!  
!!
!!***
#include "Flash.h"
#include "constants.h"

subroutine Diffuse_getQOhm(blockId, U, QOhm)

    use diff_magData, only : diff_useQOhmEdgeMethod
    
    implicit none

    integer, INTENT(IN) :: blockId
    real, POINTER, DIMENSION(:,:,:,:) :: U
    real, DIMENSION(:,:,:), INTENT(INOUT) :: QOhm

    if (diff_useQOhmEdgeMethod) then
       !! edge method loops over edges and distributes heating to neighboring zones
       !! need to initialize center heating to zero
       Qohm(:,:,:) = 0.
       call getQOhmEdgeMethod(blockId, U, QOhm)
    else
       call getQOhmZoneMethod(blockId, U, QOhm)
    end if
    
    return

  contains

    subroutine getQOhmEdgeMethod(blockId, U, Q)

      use Diffuse_data, ONLY : diff_resistivityForm, diff_geometry
      use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getCellCoords,&
                          Grid_getBlkPtr, Grid_releaseBlkPtr, Grid_getBlkData
      use Driver_interface, ONLY : Driver_abortFlash
  
      implicit none
      integer, INTENT(IN) :: blockId
      real, POINTER, DIMENSION(:,:,:,:) :: U
      real, DIMENSION(:,:,:), INTENT(INOUT) :: Q
      
      integer, dimension(2,MDIM):: blkLimitsGC, blkLimits
      real, dimension(MDIM) :: del
      real :: dx, dy, dz
      integer :: i,j,k
      integer :: ilo, ihi, jlo, jhi, klo, khi
      integer :: j2D, k3D
      
      integer :: resvar
      real :: edgeIx, edgeIy, edgeIz
      real, pointer, dimension(:,:,:,:) :: facexData,faceyData,facezData
      real :: etabar(4), etaSum, etaFactor, etaNeigh
      integer :: numNeigh(3)
      real :: cellArea(4), vol
      real, allocatable :: cellVolume(:,:,:)
      integer :: datasize(MDIM)
      integer :: datasizeGC(MDIM)
      real, allocatable,  dimension(:):: xCenter
      real, parameter :: eps=1.e-36

      if (diff_resistivityForm == PARALLEL) then
         resvar = RES1_VAR
      elseif (diff_resistivityForm == PERPENDICULAR) then
         resvar = RES2_VAR
      else
         call Driver_abortFlash("diff_getQOhmEdgeMethod: edge-based Ohmic heating method does not support &
                                &anisotropic resistivity. Change diff_useQOhmEdgeMethod to .false. or set &
                                &resistivityForm to PARALLEL or PERPENDICULAR.")
      end if

      call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
      ilo = blkLimits(LOW,IAXIS)
      ihi = blkLimits(HIGH,IAXIS) 
      jlo = blkLimits(LOW,JAXIS)
      jhi = blkLimits(HIGH,JAXIS) 
      klo = blkLimits(LOW,KAXIS)
      khi = blkLimits(HIGH,KAXIS)
      j2D = 0
      k3D = 0
      if (NDIM >= 2) j2D = 1
      if (NDIM == 3) k3D = 1
    
      if (diff_geometry == CYLINDRICAL) then
         allocate(xCenter(blkLimitsGC(HIGH,IAXIS)))
         call Grid_getCellCoords(IAXIS,blockId, CENTER,.true.,xCenter, &
              blkLimitsGC(HIGH,IAXIS))
      endif

      allocate(cellVolume(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
           blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
           blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))
      datasize(1:MDIM) = blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1         
      datasizeGC(1:MDIM) = blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1         
      call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR,          &
           blkLimitsGC(LOW,:), cellVolume,datasizeGC) 

      call Grid_getDeltas(blockId, del)
      dx = del(IAXIS)
      dy = del(JAXIS)
      dz = del(KAXIS)
      if (NDIM < 3) dz = 1.
      if (NDIM < 2) dy = 1.
    
#if defined(USE_FACE_VARS) && NFACE_VARS > 0
      call Grid_getBlkPtr(blockID,facexData,FACEX)
      call Grid_getBlkPtr(blockID,faceyData,FACEY)
      if (NDIM==3) call Grid_getBlkPtr(blockID,facezData,FACEZ)
#endif


      ! CURY sweep (Jz in cylindrical)
#ifdef CURY_VAR
      U(CURY_VAR, :, :, :) = 0.
#endif
#ifdef CURX_VAR
      U(CURX_VAR, :, :, :) = 0.
#endif
#ifdef CURZ_VAR
      U(CURZ_VAR, :, :, :) = 0.
#endif

      !! Number of neighbors for Jx, Jy, and Jz edges
      numNeigh = 2
      if (NDIM >= 2) then
         numNeigh(3) = 4
         if (NDIM == 3) then
            numNeigh(1:2) = 4
         end if
      end if

      do k = klo, khi+k3D
         do j = jlo, jhi+j2D
            do i = ilo, ihi+1

               !! Jy edges (Jz in cylindrical)
               if (j < jhi+1) then

               !---------!---------!
               !         !         !   !! I marks the edge with current going into the
               !    2    }    1    !   !! page. Must distribute this current between 4
               !         !         !   !! neighbors as numbered (3D only).
               !---------I---------!   !!            
               !         !         !   !!   +i is right, +k is up
               !    4    !    3    !   !! 
               !         !         !   !! In 1D or 2D, only cells 1 and 2 exist.
               !---------!---------!

               etabar = 0. 
               etabar(1) = U(resvar,i,j,k)
               etabar(2) = U(resvar,i-1,j,k)
               if (NDIM == 3) then
                  etabar(3) = U(resvar,i,j,k-1)
                  etabar(4) = U(resvar,i-1,j,k-1)
               end if

               if (diff_geometry == CYLINDRICAL) then
                  etabar(1) = etabar(1) * dy / (PI*dx*(xCenter(i)-0.25*dx))
                  etabar(2) = etabar(2) * dy / (PI*dx*abs(xCenter(i-1)+0.25*dx))

                  edgeIy = 2.*PI*(xCenter(i)*U(MAGZ_VAR,i,j,k) - &
                       abs(xCenter(i)-dx)*U(MAGZ_VAR,i-1,j,k))

                  cellArea(1) = 2.*PI*dx*xCenter(i)
                  cellArea(2) = 2.*PI*dx*abs(xCenter(i-1))
               else
                  !! CARTESIAN
                  etabar = etabar * dy * real(numNeigh(2))/(dx*dz)

                  edgeIy = -dz*(U(MAGZ_VAR,i,j,k) - U(MAGZ_VAR,i-1,j,k))
                  if (NDIM == 3) then
#if defined(USE_FACE_VARS) && NFACE_VARS > 0
                     !DEV: ***WARNING*** 
                     !******************
                     !  using the face-fields like this to calculate the currents requires a guard cell fill
                     !  of the face fields
                     ! #ifdef FLASH_GRID_PARAMESH
                     !   gcMask  =.FALSE.
                     !   gcMask(MAGX_VAR)=.true.
                     !   gcMask(MAGY_VAR)=.true.
                     !   gcMask(MAGZ_VAR)=.true.
                     !   gcMask(VELX_VAR)=.true.
                     !   gcMask(VELY_VAR)=.true.
                     !   gcMask(VELZ_VAR)=.true.
                     ! #ifdef MAG_FACE_VAR
                     !   gcMask(NUNK_VARS+MAG_FACE_VAR:NUNK_VARS+NFACE_VARS*NDIM:NFACE_VARS) = .true.
                     ! #endif
                     
                     ! #ifdef DEBUG_GRID_GCMASK
                     !   if (.NOT.gcMaskLogged) then
                     !      call Logfile_stampVarMask(gcMask, .FALSE., '[hy_uhd_unsplit]', 'gcWant')
                     !   end if
                     ! #endif
                     !   call Grid_fillGuardCells(CENTER_FACES,ALLDIR,minLayers=1,doEos=.false.,&
                     !        maskSize=hy_gcMaskSize,mask=gcMask,makeMaskConsistent=.true.,&
                     !        doLogMask=.NOT.gcMaskLogged)
                     ! #endif
                     
                     ! #ifdef FLASH_GRID_UG
                     !   !! Note that, on UG, guardcell masking is not applicable
                     !   call Grid_fillGuardCells(CENTER_FACES,ALLDIR)
                     ! #endif
                     edgeIy = -dz*(facezData(MAG_FACE_VAR,i,j,k) - facezData(MAG_FACE_VAR,i-1,j,k)) &
                              +dx*(facexData(MAG_FACE_VAR,i,j,k) - facexData(MAG_FACE_VAR,i,j,k-1))
#endif
                  end if

                  cellArea = dx*dz
               end if

               etabar(:) = etabar(:) + eps   !! avoids divide by zero
               call getEtaFactors(numNeigh(2),etabar,edgeIy,etaSum,etaFactor)

               ! Quadratic in the opposing zone's resistivity
               if (i > ilo .and. k < khi+1) then
                  etaNeigh = PRODUCT(etabar(1:numNeigh(2)))/etabar(2)
                  Q(i-1,j,k) = Q(i-1,j,k) + etaFactor*etaNeigh / cellVolume(i-1,j,k)
#ifdef CURY_VAR
                  U(CURY_VAR, i-1, j, k) = U(CURY_VAR, i-1, j, k) + &
                       etaNeigh / etaSum * edgeIy / cellArea(2)
#endif
               end if
               if (i < ihi+1 .and. k < khi+1) then
                  etaNeigh = PRODUCT(etabar(1:numNeigh(2)))/etabar(1)
                  Q(i,j,k) = Q(i,j,k) +  etaFactor*etaNeigh / cellVolume(i,j,k)
#ifdef CURY_VAR
                  U(CURY_VAR, i, j, k) = U(CURY_VAR, i, j, k) + &
                       etaNeigh / etaSum * edgeIy / cellArea(1)
#endif
               end if
#if NDIM == 3
               if (i > ilo .and. k > klo) then
                  etaNeigh = PRODUCT(etabar)/etabar(4)
                  Q(i-1,j,k-1) = Q(i-1,j,k-1) +  etaFactor*etaNeigh / cellVolume(i-1,j,k-1)
#ifdef CURY_VAR
                  U(CURY_VAR, i-1, j, k-1) = U(CURY_VAR, i-1, j, k-1) + &
                       etaNeigh / etaSum * edgeIy / cellArea(4)
#endif
               endif
               if (i < ihi+1 .and. k > klo) then
                  etaNeigh = PRODUCT(etabar)/etabar(3)
                  Q(i,j,k-1) = Q(i,j,k-1) +  etaFactor*etaNeigh / cellVolume(i,j,k-1)
#ifdef CURY_VAR
                  U(CURY_VAR, i, j, k-1) = U(CURY_VAR, i, j, k-1) + &
                       etaNeigh / etaSum * edgeIy / cellArea(3)
#endif
               end if
#endif
               end if   !! if j < jhi+1 (end of Jy calculations)


#if NDIM >= 2
               !! Jx edges (Jr in cylindrical)
               if (i < ihi+1) then

               !---------!---------!
               !         !         !   !! I marks the edge with current going into the
               !    2    }    1    !   !! page. Must distribute this current between 4
               !         !         !   !! neighbors as numbered (3D only).
               !---------I---------!   !!            
               !         !         !   !!   +j is right, +k is up
               !    4    !    3    !   !! 
               !         !         !   !! In 2D, only cells 1 and 2 exist.
               !---------!---------!

               etabar = 0. 
               etabar(1) = U(resvar,i,j,k)
               etabar(2) = U(resvar,i,j-1,k)
               if (NDIM == 3) then
                  etabar(3) = U(resvar,i,j,k-1)
                  etabar(4) = U(resvar,i,j-1,k-1)
               end if

               if (diff_geometry == CYLINDRICAL) then
                  if (xCenter(i-1) < 0.) then
                     etabar = etabar * log((xCenter(i)+0.5*dx) / (xCenter(i))) / (PI*dy)
                     vol = PI*dy*dx*(xCenter(i)+0.25*dx) / cellVolume(i,j,k)
                            !! NOTE: cellVolume(i,j-1,k) = cellVolume(i,j,k)
                  else
                     etabar = etabar * log((xCenter(i)+0.5*dx) / (xCenter(i)-0.5*dx)) / (PI*dy)
                     vol = 1.
                  end if
                  
                  edgeIx = -2.*PI*xCenter(i)*(U(MAGZ_VAR,i,j,k) - U(MAGZ_VAR,i,j-1,k))

                  cellArea = 2.*PI*dy*xCenter(i)
               else
                  !! CARTESIAN
                  etabar = etabar * dx * real(numNeigh(1))/(dy*dz)
                  vol = 1.

                  edgeIx = dz*(U(MAGZ_VAR,i,j,k) - U(MAGZ_VAR,i,j-1,k))
                  if (NDIM == 3) then
#if defined(USE_FACE_VARS) && NFACE_VARS > 0
                     edgeIx = dz*(facezData(MAG_FACE_VAR,i,j,k) - facezData(MAG_FACE_VAR,i,j-1,k)) &
                             -dy*(faceyData(MAG_FACE_VAR,i,j,k) - faceyData(MAG_FACE_VAR,i,j,k-1))
#endif
                  end if

                  cellArea = dy*dz
               end if

               etabar(:) = etabar(:) + eps   !! avoids divide by zero
               call getEtaFactors(numNeigh(1),etabar,edgeIx,etaSum,etaFactor)

               ! Quadratic in the opposing zone's resistivity
               if (j > jlo .and. k < khi+1) then
                  etaNeigh = PRODUCT(etabar(1:numNeigh(1)))/etabar(2)
                  Q(i,j-1,k) = Q(i,j-1,k) + etaFactor*etaNeigh / (vol*cellVolume(i,j-1,k))
#ifdef CURX_VAR
                  U(CURX_VAR, i, j-1, k) = U(CURX_VAR, i, j-1, k) + &
                       etaNeigh / etaSum * edgeIx / cellArea(2)
#endif
               end if
               if (j < jhi+1 .and. k < khi+1) then
                  etaNeigh = PRODUCT(etabar(1:numNeigh(1)))/etabar(1)
                  Q(i,j,k) = Q(i,j,k) +  etaFactor*etaNeigh / (vol*cellVolume(i,j,k))
#ifdef CURX_VAR
                  U(CURX_VAR, i, j, k) = U(CURX_VAR, i, j, k) + &
                       etaNeigh / etaSum * edgeIx / cellArea(1)
#endif
                  end if
#if NDIM == 3
               if (j > jlo .and. k > klo) then
                  etaNeigh = PRODUCT(etabar)/etabar(4)
                  Q(i,j-1,k-1) = Q(i,j-1,k-1) +  etaFactor*etaNeigh / cellVolume(i,j-1,k-1)
#ifdef CURX_VAR
                  U(CURX_VAR, i, j-1, k-1) = U(CURX_VAR, i, j-1, k-1) + &
                       etaNeigh / etaSum * edgeIx / cellArea(4)
#endif
               endif
               if (j < jhi+1 .and. k > klo) then
                  etaNeigh = PRODUCT(etabar)/etabar(3)
                  Q(i,j-1,k) = Q(i,j-1,k) +  etaFactor*etaNeigh / cellVolume(i,j-1,k)
#ifdef CURX_VAR
                  U(CURX_VAR, i, j, k-1) = U(CURX_VAR, i, j, k-1) + &
                       etaNeigh / etaSum * edgeIx / cellArea(3)
#endif
               end if
#endif
               end if   !! if i < ihi+1 (end of Jx calculations)
#endif  !! if NDIM >= 2


               !! Jz edges (Jphi in cylindrical)
               if (k < khi+1) then

               !---------!---------!
               !         !         !   !! I marks the edge with current going into the
               !    2    }    1    !   !! page. Must distribute this current between 4
               !         !         !   !! neighbors as numbered (2D or 3D).
               !---------I---------!   !!            
               !         !         !   !!   +i is right, +j is up
               !    4    !    3    !   !! 
               !         !         !   !! In 1D, only cells 1 and 2 exist.
               !---------!---------!
       
               etabar = 0. 
               etabar(1) = U(resvar,i,j,k)
               etabar(2) = U(resvar,i-1,j,k)
               if (NDIM >= 2) then
                  etabar(3) = U(resvar,i,j-1,k)
                  etabar(4) = U(resvar,i-1,j-1,k)
               end if

               if (diff_geometry == CYLINDRICAL) then
                  if (xCenter(i-1) < 0.) then
                    !! we assume azimuthal current is zero at r=0
                    edgeIz = 0.
                  else
                     etabar(1) = etabar(1) * real(numNeigh(3))*PI / &
                                             (dy*log(xCenter(i) / (xCenter(i)-0.5*dx)))
                     etabar(2) = etabar(2) * real(numNeigh(3))*PI / &
                                             (dy*log((xCenter(i)-0.5*dx) / xCenter(i-1)))
                     if (NDIM >= 2) then
                        etabar(3) = etabar(3) * real(numNeigh(3))*PI / &
                                                (dy*log(xCenter(i) / (xCenter(i)-0.5*dx)))
                        etabar(4) = etabar(4) * real(numNeigh(3))*PI / &
                                                (dy*log((xCenter(i)-0.5*dx) / xCenter(i-1)))
                     end if 

                     edgeIz = -dy*(U(MAGY_VAR,i,j,k) - U(MAGY_VAR,i-1,j,k))
                     if (NDIM >= 2) then
#if defined(USE_FACE_VARS) && NFACE_VARS > 0
                        edgeIz = -dy*(faceyData(MAG_FACE_VAR,i,j,k) - faceyData(MAG_FACE_VAR,i-1,j,k)) &
                                   +dx*(facexData(MAG_FACE_VAR,i,j,k) - facexData(MAG_FACE_VAR,i,j-1,k))
#endif
                     end if
                  end if
               else
                  !! CARTESIAN
                  etabar = etabar * dz * real(numNeigh(3))/(dx*dy)

                  edgeIz = dy*(U(MAGY_VAR,i,j,k) - U(MAGY_VAR,i-1,j,k))
                  if (NDIM >= 2) then
#if defined(USE_FACE_VARS) && NFACE_VARS > 0
                     edgeIz = dy*(faceyData(MAG_FACE_VAR,i,j,k) - faceyData(MAG_FACE_VAR,i-1,j,k)) &
                             -dx*(facexData(MAG_FACE_VAR,i,j,k) - facexData(MAG_FACE_VAR,i,j-1,k))
#endif
                  end if
               end if

               cellArea = dx*dy

               etabar(:) = etabar(:) + eps   !! avoids divide by zero
               call getEtaFactors(numNeigh(3),etabar,edgeIz,etaSum,etaFactor)

               ! Quadratic in the opposing zone's resistivity
               if (i > ilo .and. j < jhi+1) then
                  etaNeigh = PRODUCT(etabar(1:numNeigh(3)))/etabar(2)
                  Q(i-1,j,k) = Q(i-1,j,k) + etaFactor*etaNeigh / cellVolume(i-1,j,k)
#ifdef CURZ_VAR
                  U(CURZ_VAR, i-1, j, k) = U(CURZ_VAR, i-1, j, k) + &
                       etaNeigh / etaSum * edgeIz / cellArea(2)
#endif
               end if
               if (i < ihi+1 .and. j < jhi+1) then
                  etaNeigh = PRODUCT(etabar(1:numNeigh(3)))/etabar(1)
                  Q(i,j,k) = Q(i,j,k) +  etaFactor*etaNeigh / cellVolume(i,j,k)
#ifdef CURZ_VAR
                  U(CURZ_VAR, i, j, k) = U(CURZ_VAR, i, j, k) + &
                       etaNeigh / etaSum * edgeIz / cellArea(1)
#endif
               end if
#if NDIM >= 2
               if (i > ilo .and. j > jlo) then
                  etaNeigh = PRODUCT(etabar)/etabar(4)
                  Q(i-1,j-1,k) = Q(i-1,j-1,k) +  etaFactor*etaNeigh / cellVolume(i-1,j-1,k)
#ifdef CURZ_VAR
                  U(CURZ_VAR, i-1, j-1, k) = U(CURZ_VAR, i-1, j-1, k) + &
                       etaNeigh / etaSum * edgeIz / cellArea(4)
#endif
               endif
               if (i < ihi+1 .and. j > jlo) then
                  etaNeigh = PRODUCT(etabar)/etabar(3)
                  Q(i,j-1,k) = Q(i,j-1,k) +  etaFactor*etaNeigh / cellVolume(i,j-1,k)
#ifdef CURZ_VAR
                  U(CURZ_VAR, i, j-1, k) = U(CURZ_VAR, i, j-1, k) + &
                       etaNeigh / etaSum * edgeIz / cellArea(3)
#endif
               end if
#endif
               end if   !! if k < khi+1 (end of Jz calculations)
            end do
         end do
      end do

      if (diff_geometry == CYLINDRICAL) then
         deallocate(xCenter)
      end if

      deallocate(cellVolume)

#if defined(USE_FACE_VARS) && NFACE_VARS > 0
      call Grid_releaseBlkPtr(blockID,facexData,FACEX)
      call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
      if (NDIM==3) call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
#endif

    end subroutine getQOhmEdgeMethod

    !! calculate eta-related factors
    subroutine getEtaFactors(nNeigh,eta,edgeI,etaS,etaF)
      implicit none

      integer, intent(in) :: nNeigh
      real, intent(in) :: eta(4), edgeI
      real, intent(out) :: etaF, etaS

      if (nNeigh == 2) then
         etaS = eta(1) + eta(2)
      else
         etaS = eta(1)*eta(2)*eta(3) + &
                    eta(2)*eta(3)*eta(4) + &
                    eta(3)*eta(4)*eta(1) + &
                    eta(4)*eta(1)*eta(2)
      end if
      etaF = edgeI**2. * PRODUCT(eta(1:nNeigh)) / etaS**2.

    end subroutine getEtaFactors


!!!!!!!!! ---- getZOhmZoneMethod ---- !!!!!!!!!!!!!!
    
  subroutine getQOhmZoneMethod(blockId, U, Q)

    use Diffuse_data, ONLY : diff_resistivityForm, diff_geometry
    use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getCellCoords
  
    implicit none
    integer, INTENT(IN) :: blockId
    real, POINTER, DIMENSION(:,:,:,:) :: U
    real, DIMENSION(:,:,:), INTENT(INOUT) :: Q
    
    integer, dimension(2,MDIM):: blkLimitsGC, blkLimits
    real, dimension(MDIM) :: del
    real :: dx, dy, dz
    integer :: i,j,k
    integer :: ilo, ihi, jlo, jhi, klo, khi
    integer :: j2D, k3D
    real :: xZone

    real :: jxcent, jycent, jzcent
    real :: Excent, Eycent, Ezcent
    real,  allocatable,  dimension(:):: xCenter

    call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
    ilo = blkLimits(LOW,IAXIS)
    ihi = blkLimits(HIGH,IAXIS) 
    jlo = blkLimits(LOW,JAXIS)
    jhi = blkLimits(HIGH,JAXIS) 
    klo = blkLimits(LOW,KAXIS)
    khi = blkLimits(HIGH,KAXIS)
    j2D = 0
    k3D = 0
    if (NDIM >= 2) j2D = 1
    if (NDIM == 3) k3D = 1
    
    if (diff_geometry == CYLINDRICAL) then
       allocate(xCenter(blkLimitsGC(HIGH,IAXIS)))
       call Grid_getCellCoords(IAXIS,blockId, CENTER,.true.,xCenter, blkLimitsGC(HIGH,IAXIS))
    endif

    call Grid_getDeltas(blockId, del)
    dx = del(IAXIS)
    dy = del(JAXIS)
    dz = del(KAXIS)

    do k = klo, khi
       do j = jlo, jhi
          do i = ilo, ihi

             if (diff_geometry==CYLINDRICAL) then
                xZone = xCenter(i)
             else
                xZone = 0.
             endif
             
             call getCenterCurrents(U,i,j,k,dx,dy,dz,xZone,jxcent,jycent,jzcent)
             call getCenterEfields(U,i,j,k,jxcent,jycent,jzcent,Excent,Eycent,Ezcent)

             Q(i,j,k) = jxcent*Excent + jycent*Eycent + jzcent*Ezcent
             
          enddo
       enddo
    enddo

    if (diff_geometry==CYLINDRICAL) deallocate(xCenter)

  end subroutine getQOhmZoneMethod
  

  !! Gets current at cell centers
  subroutine getCenterCurrents(U,ix,iy,iz,dx,dy,dz,xZone,jx,jy,jz)

    use Diffuse_data, ONLY : diff_geometry

    implicit none
    real, POINTER, DIMENSION(:,:,:,:) :: U
    integer, intent(in) :: ix, iy, iz
    real, intent(in) :: dx, dy, dz
    real, intent(in) :: xZone
    real, intent(out)  :: jx, jy, jz

    real :: idx, idy, idz, inv_r
    real :: dxBz, dxBy, dyBx, dyBz, dzBx, dzBy
    real :: gfact

    dzBx = 0.
    dzBy = 0.
    dyBx = 0.
    dyBz = 0.
    dxBy = 0.
    dxBz = 0.
    jx   = 0.
    jy   = 0.
    jz   = 0.

    idx = 1./dx    
    if (NDIM >= 2) then
       idy = 1./dy
       if (NDIM == 3) then
          idz = 1./dz
       endif
    endif
 
    if (diff_geometry == CARTESIAN) then 
       gfact = 1.

       !! Compute partial derivatives to construct J
  
       !! 1D case : d/dy=d/dz=0
       dxBz = (U(MAGZ_VAR,ix+1,iy,iz) - U(MAGZ_VAR,ix-1,iy,iz))*idx*0.5
       dxBy = (U(MAGY_VAR,ix+1,iy,iz) - U(MAGY_VAR,ix-1,iy,iz))*idx*0.5
#if NDIM >= 2
       !! 2D case : d/dy .ne. 0 but d/dz=0
       dyBx = (U(MAGX_VAR,ix,iy+1,iz) - U(MAGX_VAR,ix,iy-1,iz))*idy*0.5
       dyBz = (U(MAGZ_VAR,ix,iy+1,iz) - U(MAGZ_VAR,ix,iy-1,iz))*idy*0.5
#if NDIM == 3
       dzBx = (U(MAGX_VAR,ix,iy,iz+1) - U(MAGX_VAR,ix,iy,iz-1))*idz*0.5
       dzBy = (U(MAGY_VAR,ix,iy,iz+1) - U(MAGY_VAR,ix,iy,iz-1))*idz*0.5
#endif
#endif
    endif

    if (diff_geometry == CYLINDRICAL) then
       gfact = -1.

       !! Notice that X == R, Y == Z, Z == PHI. Be aware of signs
       !! when calculating curls. In CYLINDRICAL, cross products
       !! introduce another minus sign. See hy_uhd_addResistiveFluxes
       !! for more detailed notes on this point. Here, we actually end
       !! up with the wrong signs on j, but the E-fields have the same
       !! wrong sign in cylindrical, so they will cancel in j . E.
       !! 1D case : d/dy=d/dz=0
       inv_r = 1.0/xZone 
       dxBy = (U(MAGY_VAR,ix+1,iy,iz) - U(MAGY_VAR,ix-1,iy,iz))*idx*0.5
       dxBz = (U(MAGZ_VAR,ix+1,iy,iz) - U(MAGZ_VAR,ix-1,iy,iz))*idx*0.5 &
              +  U(MAGZ_VAR,ix,iy,iz)*inv_r
#if NDIM >= 2
       !! 2D case : d/dy .ne. 0 but d/dz=0
       dyBx = (U(MAGX_VAR,ix,iy+1,iz) - U(MAGX_VAR,ix,iy-1,iz))*idy*0.5
       dyBz = (U(MAGZ_VAR,ix,iy+1,iz) - U(MAGZ_VAR,ix,iy-1,iz))*idy*0.5
#endif
    endif  !! if Cartesian, else Cylindrical

    !! Get jx, jy, jz
    !! gfact = -1. for cylindrical to account for right-handedness of the curl
    jx = gfact*(dyBz - dzBy)
    jy = gfact*(dzBx - dxBz)
    jz = gfact*(dxBy - dyBx)

#ifdef CURX_VAR
    U(CURX_VAR, ix, iy, iz) = jx
#endif
#ifdef CURY_VAR
    U(CURY_VAR, ix, iy, iz) = jy
#endif
#ifdef CURZ_VAR
    U(CURZ_VAR, ix, iy, iz) = jz
#endif

  end subroutine getCenterCurrents

  !! Gets E-fields at cell centers
  subroutine getCenterEFields(U,ix,iy,iz,jx,jy,jz,Ex,Ey,Ez)

    use Diffuse_data, ONLY : diff_resistivityForm, diff_useAnisoMagRes
    
    implicit none
    real, POINTER, DIMENSION(:,:,:,:) :: U
    integer, intent(in) :: ix, iy, iz
    real, intent(in)  :: jx, jy, jz
    real, intent(out)  :: Ex, Ey, Ez

    real :: isoEta, aniEta, bx, by, bz, modB, bdotj
    real, PARAMETER :: TINY = 1.e-99

    integer,parameter :: cvarPARRES   = RES1_VAR
    integer,parameter :: cvarPERPRES  = RES2_VAR
    
    !! cell-centered B-fields (normalized)
    modB = sqrt(dot_product(U(MAGX_VAR:MAGZ_VAR,ix,iy,iz),U(MAGX_VAR:MAGZ_VAR,ix,iy,iz))) + TINY
    bx = U(MAGX_VAR,ix,iy,iz)/modB
    by = U(MAGY_VAR,ix,iy,iz)/modB
    bz = U(MAGZ_VAR,ix,iy,iz)/modB

    !! cell-centered resistivities
    if (diff_resistivityForm == FULLANISO) then
       !! ANISOTROPIC: E = etaperp*j + (etapar-etaperp)*b*(b . j)
       isoEta = U(cvarPERPRES,ix,iy,iz)
       aniEta = U(cvarPARRES,ix,iy,iz) - isoEta
    elseif (diff_resistivityForm == PARALLEL) then
       isoEta = U(cvarPARRES,ix,iy,iz)
       aniEta = 0.
    elseif (diff_resistivityForm == PERPENDICULAR) then
       isoEta = U(cvarPERPRES,ix,iy,iz)
       aniEta = 0.
    endif

    !! ISOTROPIC part of E
    Ex = isoEta*jx 
    Ey = isoEta*jy 
    Ez = isoEta*jz
 
    if (diff_useAnisoMagRes) then
       !! ANISOTROPIC part: E = Eiso + anieta*b*(b . j)
       bdotj = bx*jx + by*jy + bz*jz
       Ex = Ex + aniEta*bx*bdotj
       Ey = Ey + aniEta*by*bdotj
       Ez = Ez + aniEta*bz*bdotj
    endif

  end subroutine getCenterEFields
    
end subroutine Diffuse_getQOhm
  

 
