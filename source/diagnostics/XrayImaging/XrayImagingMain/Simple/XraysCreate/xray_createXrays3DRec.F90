!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysCreate/xray_createXrays3DRec
!!
!! NAME
!!
!!  xray_createXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_createXrays3DRec (integer, intent (in) :: blockCount,
!!                              integer, intent (in) :: blockList (:),
!!                              real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates X-rays and places them in their initial blocks for those geometries consisting
!!  formally of 3D rectangular grids (cartesian). On exit, all X-rays hitting the domain boundary
!!  have been generated for the current processor. Their block ID's are not ordered.
!!  Each X-ray will originate from the SAME detector. The X-ray attenuation will also be
!!  initialized here.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!***

subroutine xray_createXrays3DRec (blockCount, blockList, timeSimulation)

  use Driver_interface,  ONLY : Driver_abortFlash
 
  use Grid_interface,    ONLY : Grid_getBlkBoundBox
 
  use XrayImaging_data,  ONLY : xray_cellWallThickness,   &
                                xray_detectors,           &
                                xray_domainXmin,          &
                                xray_domainXmax,          &
                                xray_domainYmin,          &
                                xray_domainYmax,          &
                                xray_domainZmin,          &
                                xray_domainZmax,          &
                                xray_globalMe,            &
                                xray_maxXrayCount,        &
                                xray_numberOfDetectors,   &
                                xray_XrayCount,           &
                                xray_Xrays,               &
                                xray_XraysBatchDetector

  use Xray_interface,    ONLY : xray_recordXrayOnScreen,     &
                                xray_vectorBoxIntersection3D
 
  implicit none

#include "XrayImaging.h"
#include "constants.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeSimulation

  logical :: blockFaceMinX, blockFaceMaxX
  logical :: blockFaceMinY, blockFaceMaxY
  logical :: blockFaceMinZ, blockFaceMaxZ
  logical :: detectorActive
  logical :: inBlock
  logical :: missesDomain, onDomain
  logical :: perpXrays
  logical :: xminLimit, xmaxLimit, yminLimit, ymaxLimit, zminLimit, zmaxLimit

  integer :: block, blockID
  integer :: blockDomainCount
  integer :: detector
  integer :: nXraysCreate
  integer :: pixelI, pixelJ
  integer :: unprocessedXrays
  integer :: resolution

  real    :: cellWallThicknessHalf
  real    :: distance
  real    :: dirX, dirY, dirZ
  real    :: normalX, normalY, normalZ
  real    :: originX, originY, originZ
  real    :: pixelIaxisX, pixelIaxisY, pixelIaxisZ
  real    :: pixelJaxisX, pixelJaxisY, pixelJaxisZ
  real    :: posX, posY, posZ
  real    :: Rx, Ry, Rz, RsizeInv
  real    :: screenOriginX, screenOriginY, screenOriginZ
  real    :: screenX, screenY, screenZ
  real    :: time2record
  real    :: xminBlock,  xmaxBlock,  yminBlock,  ymaxBlock,  zminBlock,  zmaxBlock
  real    :: xminDomain, xmaxDomain, yminDomain, ymaxDomain, zminDomain, zmaxDomain

  real    :: bndBox (LOW:HIGH,1:MDIM)

  integer, allocatable :: blockDomainID       (:)
  real,    allocatable :: blockDomainBoundary (:,:)
!
!
!     ...Set some extra needed data.
!
!
  xminDomain = xray_domainXmin
  xmaxDomain = xray_domainXmax
  yminDomain = xray_domainYmin
  ymaxDomain = xray_domainYmax
  zminDomain = xray_domainZmin
  zmaxDomain = xray_domainZmax

  cellWallThicknessHalf = 0.5 * xray_cellWallThickness
!
!
!     ...Predetermine those block ID's, which correspond to blocks sitting on the
!        domain boundary. Only those need to be checked, when determining through
!        which blocks the X-rays enter the domain. If no such domain boundary blocks
!        exist on the current processor, return. Otherwise store their boundaries
!        for further use.
!
!
  blockDomainCount = 0
  allocate (blockDomainID (1:blockCount))

  do block = 1, blockCount

     blockID = blockList (block)
     call Grid_getBlkBoundBox (blockID, bndBox)

     xminBlock = bndBox (LOW ,IAXIS)
     xmaxBlock = bndBox (HIGH,IAXIS)
     yminBlock = bndBox (LOW ,JAXIS)
     ymaxBlock = bndBox (HIGH,JAXIS)
     zminBlock = bndBox (LOW ,KAXIS)
     zmaxBlock = bndBox (HIGH,KAXIS)

     onDomain  =     (xminBlock == xminDomain) &
                .or. (xmaxBlock == xmaxDomain) &
                .or. (yminBlock == yminDomain) &
                .or. (ymaxBlock == ymaxDomain) &
                .or. (zminBlock == zminDomain) &
                .or. (zmaxBlock == zmaxDomain)

     if (onDomain) then
         blockDomainCount = blockDomainCount + 1
         blockDomainID (blockDomainCount) = blockID
     end if

  end do

  if (blockDomainCount > 0) then

      allocate (blockDomainBoundary (1:6,1:blockDomainCount))

      do block = 1, blockDomainCount

         blockID = blockDomainID (block)
         call Grid_getBlkBoundBox (blockID, bndBox)

         blockDomainBoundary (1,block) = bndBox (LOW ,IAXIS)
         blockDomainBoundary (2,block) = bndBox (HIGH,IAXIS)
         blockDomainBoundary (3,block) = bndBox (LOW ,JAXIS)
         blockDomainBoundary (4,block) = bndBox (HIGH,JAXIS)
         blockDomainBoundary (5,block) = bndBox (LOW ,KAXIS)
         blockDomainBoundary (6,block) = bndBox (HIGH,KAXIS)

      end do
  end if
!
!
!     ...Outer loop over all (active) X-ray detectors.
!
!
  do detector = 1, xray_numberOfDetectors

     time2record      = xray_detectors (detector) % time2record
     unprocessedXrays = xray_detectors (detector) % unprocessedXrays
     detectorActive   = (time2record <= timeSimulation) .and. (unprocessedXrays > 0)

     if (detectorActive) then

         distance       = xray_detectors (detector) % distance2Domain3DCenter
         normalX        = xray_detectors (detector) % normalX
         normalY        = xray_detectors (detector) % normalY
         normalZ        = xray_detectors (detector) % normalZ
         originX        = xray_detectors (detector) % originX
         originY        = xray_detectors (detector) % originY
         originZ        = xray_detectors (detector) % originZ
         perpXrays      = xray_detectors (detector) % perpendicularXrays
         pixelIaxisX    = xray_detectors (detector) % pixelIaxisX
         pixelIaxisY    = xray_detectors (detector) % pixelIaxisY
         pixelIaxisZ    = xray_detectors (detector) % pixelIaxisZ
         pixelJaxisX    = xray_detectors (detector) % pixelJaxisX
         pixelJaxisY    = xray_detectors (detector) % pixelJaxisY
         pixelJaxisZ    = xray_detectors (detector) % pixelJaxisZ
         resolution     = xray_detectors (detector) % resolution
         screenOriginX  = xray_detectors (detector) % cornerLowerLeftX
         screenOriginY  = xray_detectors (detector) % cornerLowerLeftY
         screenOriginZ  = xray_detectors (detector) % cornerLowerLeftZ
!
!
!     ...Decide how many X-rays of the detector can be safely created to fit into memory.
!        The number of remaining X-rays in the detector is adjusted for later creation.
!        Since each X-ray created must come from the same detector, the detector loop is
!        executed only once and then exited. Create all X-rays on the detector screen and
!        store their necessary data in the X-ray array. The X-rays are vectors from the
!        the point of origin to the detector screen, except when perpendicular X-rays are
!        requested, in which case the X-rays originate from a virtual detector screen (same
!        size and resolution) to mimic an infinite origin.
!
!
         nXraysCreate = min (unprocessedXrays, xray_maxXrayCount)
         xray_detectors (detector) % unprocessedXrays = unprocessedXrays - nXraysCreate

         pixelJ = (unprocessedXrays - 1) / resolution + 1                ! initial pixel (i,j) coordinates
         pixelI = unprocessedXrays - (pixelJ - 1) * resolution           ! i,j are location integers on screen

         do while (nXraysCreate > 0)

            screenX = screenOriginX + pixelIaxisX * (real (pixelI) - 0.5) + pixelJaxisX * (real (pixelJ) - 0.5)
            screenY = screenOriginY + pixelIaxisY * (real (pixelI) - 0.5) + pixelJaxisY * (real (pixelJ) - 0.5)
            screenZ = screenOriginZ + pixelIaxisZ * (real (pixelI) - 0.5) + pixelJaxisZ * (real (pixelJ) - 0.5)

            if (perpXrays) then

                originX = screenX - 10.0 * distance * normalX     ! this creates the virtual detector
                originY = screenY - 10.0 * distance * normalY     ! screen as the perpendicular X-ray
                originZ = screenZ - 10.0 * distance * normalZ     ! origins (factor 10 for safety)

                dirX = normalX                                    ! perpendicular X-rays
                dirY = normalY                                    ! move in the same direction
                dirZ = normalZ                                    ! to the normal unit vector

            else

                Rx = screenX - originX                            ! X-ray trajectory vector global X
                Ry = screenY - originY                            ! X-ray trajectory vector global Y
                Rz = screenZ - originZ                            ! X-ray trajectory vector global Z

                RsizeInv = 1.0 / sqrt (Rx * Rx + Ry * Ry + Rz * Rz)

                dirX = Rx * RsizeInv                              ! unit vector
                dirY = Ry * RsizeInv                              ! along X-ray
                dirZ = Rz * RsizeInv                              ! direction vector

            end if

            call xray_vectorBoxIntersection3D (dirX,       dirY,       dirZ,            &
                                               originX,    originY,    originZ,         &
                                               xminDomain, yminDomain, zminDomain,      &
                                               xmaxDomain, ymaxDomain, zmaxDomain,      &
                                               cellWallThicknessHalf,                   &
                                                                      posX, posY, posZ, &
                                                                      missesDomain      )
!
!
!     ...If the X-ray does not miss the domain, loop over all domain boundary blocks and see, if the X-ray
!        is contained in one of it. As soon as that block is found, exit the block loop, since each X-ray
!        can be assigned to only one block. An X-ray belongs to a block, if its x,y,z coordinate is such
!        that:
!
!                   x,y,z block lower limit  <=  X-ray x,y,z  <  x,y,z block upper limit
!
!        except when any of the upper limits of the block coincide with the domain boundaries.
!        In that case the less '<' sign on the right must be replaced by a <= sign, otherwise
!        X-rays will dissapear and not accounted for, resulting in X-ray loss.
!
!        We also need to make sure, that the X-ray is placed inside the block and not within the block
!        wall. If this is not done, then initial cell index determination can suffer from roundoff
!        errors with placement of the X-ray in a wrong cell ouside the current block. Note, that even
!        after pushing the X-ray inside the block is done, there is still the possibility, that the X-ray
!        sits exactly on a cell face boundary, but this will happen inside the block, so there is no
!        danger of placing the X-ray initially in the wrong block. The appropriate (initial) nudging for
!        the cell will be done in the corresponding X-ray tracing routine, as here we do not have the
!        individual cell information.
!
!        If the X-ray misses the domain, record it on screen with no attenuation. Only the master
!        processor handles the domain missed X-rays.
!
!
            if (missesDomain) then

                if (xray_globalMe == MASTER_PE) then

                    call xray_recordXrayOnScreen (real (pixelI), &
                                                  real (pixelJ), &
                                                  0.0,           &  ! no attenuation
                                                  detector       )
                end if

            else if (blockDomainCount > 0) then

                do block = 1, blockDomainCount

                   xminBlock = blockDomainBoundary (1,block)
                   xmaxBlock = blockDomainBoundary (2,block)
                   yminBlock = blockDomainBoundary (3,block)
                   ymaxBlock = blockDomainBoundary (4,block)
                   zminBlock = blockDomainBoundary (5,block)
                   zmaxBlock = blockDomainBoundary (6,block)

                   xminLimit = (posX >= xminBlock)
                   yminLimit = (posY >= yminBlock)
                   zminLimit = (posZ >= zminBlock)
                   xmaxLimit = (posX <  xmaxBlock) .or. ((posX == xmaxBlock) .and. (xmaxBlock == xmaxDomain))
                   ymaxLimit = (posY <  ymaxBlock) .or. ((posY == ymaxBlock) .and. (ymaxBlock == ymaxDomain))
                   zmaxLimit = (posZ <  zmaxBlock) .or. ((posZ == zmaxBlock) .and. (zmaxBlock == zmaxDomain))

                   inBlock =      xminLimit &
                            .and. yminLimit &
                            .and. zminLimit &
                            .and. xmaxLimit &
                            .and. ymaxLimit &
                            .and. zmaxLimit

                   if (inBlock) then

                       blockID = blockDomainID (block)

                       xray_XrayCount = xray_XrayCount + 1        ! this count is per processor, not block

                       blockFaceMinX = (abs (xminBlock - posX) < cellWallThicknessHalf)
                       blockFaceMaxX = (abs (xmaxBlock - posX) < cellWallThicknessHalf)
                       blockFaceMinY = (abs (yminBlock - posY) < cellWallThicknessHalf)
                       blockFaceMaxY = (abs (ymaxBlock - posY) < cellWallThicknessHalf)
                       blockFaceMinZ = (abs (zminBlock - posZ) < cellWallThicknessHalf)
                       blockFaceMaxZ = (abs (zmaxBlock - posZ) < cellWallThicknessHalf)

                       if (blockFaceMinX) then
                           posX = xminBlock + cellWallThicknessHalf
                       else if (blockFaceMaxX) then
                           posX = xmaxBlock - cellWallThicknessHalf
                       end if

                       if (blockFaceMinY) then
                           posY = yminBlock + cellWallThicknessHalf
                       else if (blockFaceMaxY) then
                           posY = ymaxBlock - cellWallThicknessHalf
                       end if

                       if (blockFaceMinZ) then
                           posZ = zminBlock + cellWallThicknessHalf
                       else if (blockFaceMaxZ) then
                           posZ = zmaxBlock - cellWallThicknessHalf
                       end if

                       xray_Xrays (XRAY_POSX, xray_XrayCount) = posX
                       xray_Xrays (XRAY_POSY, xray_XrayCount) = posY
                       xray_Xrays (XRAY_POSZ, xray_XrayCount) = posZ
                       xray_Xrays (XRAY_DIRX, xray_XrayCount) = dirX
                       xray_Xrays (XRAY_DIRY, xray_XrayCount) = dirY
                       xray_Xrays (XRAY_DIRZ, xray_XrayCount) = dirZ
                       xray_Xrays (XRAY_PXLI, xray_XrayCount) = real (pixelI)
                       xray_Xrays (XRAY_PXLJ, xray_XrayCount) = real (pixelJ)
                       xray_Xrays (XRAY_BLCK, xray_XrayCount) = real (blockID)
                       xray_Xrays (XRAY_PROC, xray_XrayCount) = real (xray_globalMe)
                       xray_Xrays (XRAY_ATTN, xray_XrayCount) = 0.0

                       exit                                 ! exits the block loop

                   end if                                   ! X-ray in block
                end do                                      ! block loop
            end if                                          ! X-ray in domain

            pixelI = pixelI - 1                             !
            if (pixelI == 0) then                           ! calculate next pixel (i,j)
                pixelJ = pixelJ - 1                         ! integer location coordinates
                pixelI = resolution                         ! in screen
            end if                                          !

            nXraysCreate = nXraysCreate - 1                 ! decrease X-ray creation counter

         end do                                             ! detector X-ray creation loop

         xray_XraysBatchDetector = detector                 ! store the detector ID for further use
         exit                                               ! since each X-ray must come from same detector

     end if                                                 ! active detector condition
  end do                                                    ! detector loop
!
!
!     ...Deallocate the temporary arrays.
!
!
  if (allocated (blockDomainID))       deallocate (blockDomainID)
  if (allocated (blockDomainBoundary)) deallocate (blockDomainBoundary)
!
!
!     ...Ready!
!
!
  return
end subroutine xray_createXrays3DRec
