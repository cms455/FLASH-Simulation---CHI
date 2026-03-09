!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/RayTrace/thsc_rayLoop
!!
!! NAME
!!
!!  thsc_rayLoop
!!
!! SYNOPSIS
!!
!!  call thsc_rayLoop(integer(in) :: blockCount,
!!                    integer(in) :: blockList(1:blockCount),
!!                    real(in) :: simTime)
!!
!! DESCRIPTION
!!
!!
!! ARGUMENTS
!!
!!   blockCount : number of leaf blocks
!!
!!   blockList :  list of leaf blocks
!!
!!   simTime :    current simulation time
!!
!! AUTOGENROBODOC
!!
!!
!!***

subroutine thsc_rayLoop(blockCount, blockList, simTime)
  use Grid_interface
  use Driver_interface
  use thsc_interface,         ONLY : thsc_rayGetPowerIn, &
                                     thsc_computeBeamPower, &
                                     thsc_traceToDetector,  &
                                     thsc_checkCriticalFreqFullState
  use ThomsonScattering_data, ONLY : thsc_nSubZonesI,thsc_nSubZonesJ,thsc_nSubZonesK, &
                                     thsc_numberOfBeams, thsc_numberOfDetectors, &
                                     thsc_threadThomsonScBlockList, thsc_threadThomsonScWithinBlock,    &
                                     thsc_beams, &
                                     thsc_beamAccuPower, &
                                     thsc_detectorDetectsBeam, &
                                     thsc_meshMe, &
                                     thsc_logLevel, &
                                     thsc_3Din2D
  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"
  
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: simTime

  integer :: blockID, ib
  integer :: ibeam, detector
  integer :: i ,j ,k
  integer :: ii,jj,kk
  real    :: xx,yy,zz
  real    :: xs,ys,zs
  real    :: xc,yc,zc
  real    :: xl,yl,zl
  real    :: powerIn, power

  real    :: kiHatX,kiHatY,kiHatZ
  logical :: inBeam, inDetector, inMeasureRegion
  logical :: beamActive, laserIsOn
  logical :: subLoop3
  logical :: forbiddenCritical
  logical :: detected
  integer :: k3dEff
  real,allocatable :: beamPower(:)
  real    :: timeStep
  integer :: pulseNumber

  real,allocatable,dimension(:) :: xCoord,yCoord,zCoord
  real,allocatable,dimension(:) :: xLeft,yLeft,zLeft
  integer,dimension(2,MDIM) :: blkLimits,blkLimitsGC
  integer :: sizeX,sizeY,sizeZ
  real, allocatable, dimension(:,:,:) :: cellVolumes
  real :: dv, dvc               !volume of cell / subcell
  real :: dvSub(thsc_nSubZonesI,thsc_nSubZonesJ)   !volumes of subcells
  real :: ncxInv, ncyInv, nczInv, nvcInv
  real, dimension(:,:,:,:),pointer :: solnData

  logical,parameter :: gcell = .true.

  allocate(beamPower(thsc_numberOfBeams))
  call Driver_getDt(timeStep)
  do ibeam = 1, thsc_numberOfBeams


     thsc_beamAccuPower(ibeam) = 0.0
     pulseNumber = thsc_beams (ibeam) % pulseNumber

     call thsc_computeBeamPower (timeStep, simTime, pulseNumber,beamPower(ibeam))

     beamActive = (beamPower(ibeam) > 0.0)

     if (beamActive) then
     end if
  end do

  do ibeam = 1,thsc_numberOfBeams
     ! reset ray counters of all beams
     thsc_beams (ibeam) % numberOfRays = 0
  end do

  k3dEff = K3D
  ncxInv = 1.0; ncyInv = 1.0; nczInv = 1.0
  subLoop3 = (NDIM == 3 .OR. thsc_3Din2D)
  if (subLoop3) then
       nczInv = 1.0/Real(thsc_nSubZonesK)
       k3dEff = 1
    end if
#if NDIM > 1
  ncyInv = 1.0/Real(thsc_nSubZonesJ)
#endif
  ncxInv = 1.0/Real(thsc_nSubZonesI)
  nvcInv = ncxInv*ncyInv*nczInv

  !$omp parallel if (thsc_threadThomsonScBlockList) &
  !$omp default(none) &
  !$omp shared(thsc_nSubZonesI,thsc_nSubZonesJ,thsc_nSubZonesK,&
  !$omp thsc_threadThomsonScWithinBlock,&
  !$omp k3dEff,subLoop3,thsc_meshMe, &
  !$omp thsc_numberOfBeams,thsc_numberOfDetectors,thsc_beams,thsc_beamAccuPower,&
  !$omp blockCount,blockList,nvcInv,beamPower) &
  !$omp private(blkLimits,blkLimitsGC,xCoord,yCoord,zCoord,blockID,&
  !$omp sizeX,sizeY,sizeZ,xLeft,yLeft,zLeft,cellVolumes,solnData,&
  !$omp i,j,k,ii,jj,kk,&
  !$omp kiHatX,kiHatY,kiHatZ,powerIn,power,inBeam,inDetector,&
  !$omp laserIsOn,inMeasureRegion, &
  !$omp forbiddenCritical,detected, &
  !$omp xx,yy,zz,dv,xs,ys,zs,xc,yc,zc,xl,yl,zl,dvc,dvSub)
  
  !$omp do
  do ib = 1,blockCount
     blockID = blockList(ib)

  ! get the coordinate information for the current block


     call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)
     sizeX = blkLimitsGC(HIGH,IAXIS) - blkLimitsGC(LOW,IAXIS) + 1
     allocate(xCoord(sizeX)); xCoord = 0.0
     sizeY = blkLimitsGC(HIGH,JAXIS) - blkLimitsGC(LOW,JAXIS) + 1
     allocate(yCoord(sizeY)); yCoord = 0.0
     sizeZ = blkLimitsGC(HIGH,KAXIS) - blkLimitsGC(LOW,KAXIS) + 1
     allocate(zCoord(sizeZ)); zCoord = 0.0

     if (NDIM == 3) then
        allocate(zLeft(sizeZ+K3D)); zLeft = 0.0
        call Grid_getCellCoords(KAXIS, blockId, FACES, gcell, zLeft, sizeZ+1)
     else
        call Grid_getCellCoords(KAXIS, blockId, CENTER, gcell, zCoord, sizeZ)
     end if
     if (NDIM >= 2) then
        allocate(yLeft(sizeY+K2D)); yLeft = 0.0
        call Grid_getCellCoords(JAXIS, blockId, FACES, gcell, yLeft, sizeY+1)
     else
        call Grid_getCellCoords(JAXIS, blockId, CENTER, gcell, yCoord, sizeY)
     end if
     allocate   (xLeft(sizeX+1)); xLeft = 0.0
     call    Grid_getCellCoords(IAXIS, blockId, FACES, gcell, xLeft, sizeX+1)


     allocate(cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ))
     call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR, &
            (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
            cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
            blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
            blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
            (/size(cellVolumes,1), size(cellVolumes,2), size(cellVolumes,3)/) )
     !
     !     For each cell
     !  
     call Grid_getBlkPtr(blockId,solnData)

     !$omp parallel if (thsc_threadThomsonScWithinBlock) &
     !$omp default(none) &
     !$omp shared(blkLimits,blkLimitsGC,xCoord,yCoord,zCoord,blockID,&
     !$omp xLeft,yLeft,zLeft,&
     !$omp cellVolumes,solnData,nvcInv,beamPower, &
     !$omp k3dEff,subLoop3,thsc_meshMe, &
     !$omp thsc_numberOfBeams,thsc_numberOfDetectors,thsc_beams,thsc_beamAccuPower,&
     !$omp thsc_nSubZonesI,thsc_nSubZonesJ,thsc_nSubZonesK) &
     !$omp private(i,j,k,ii,jj,kk,&
     !$omp kiHatX,kiHatY,kiHatZ,powerIn,power,inBeam,inDetector,&
     !$omp laserIsOn,inMeasureRegion, &
     !$omp forbiddenCritical,detected, &
     !$omp xx,yy,zz,dv,xs,ys,zs,xc,yc,zc,xl,yl,zl,dvc,dvSub)

#if NDIM == 3
     !$omp do schedule(static)
     do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
#else
        k  = 1 ! aka blkLimits(LOW,KAXIS)
        zz = zCoord(k)
#endif

#if NDIM == 2
        !$omp do schedule(static)
#endif
        do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
           ! Find a real difference between y's if problem is >= 2D
           yy = yCoord(j)

#if NDIM == 1
           !$omp do schedule(static)
#endif
           do i = blkLimits(LOW,IAXIS), blkLimits(HIGH, IAXIS)
              xx = xCoord(i)

              dv = cellVolumes(i,j,k)
              call Grid_subcellGeometry(thsc_nSubZonesI,thsc_nSubZonesJ,(thsc_nSubZonesK-1)*k3dEff+1,&
                   dv,dvSub, xLeft(i),xLeft(i+1), blockID=blockID)
              if (abs(sum(dvSub)*thsc_nSubZonesK - dv) .GE. dv*1.e-15) then
                 print*,'dv=',dv,', (sum(dvSub) = ',sum(dvSub)*thsc_nSubZonesK,' blk',blockID,' @',thsc_meshMe
                 call Driver_abortFlash('dv != sum(dvSub) !')
              end if
#ifdef PWIN_VAR
              solnData(PWIN_VAR,i,j,k) = 0.0
#endif
#ifdef PWIA_VAR
              solnData(PWIA_VAR,i,j,k) = 0.0
#endif
#ifdef PWI1_VAR
              solnData(PWI1_VAR,i,j,k) = 0.0
#endif
#ifdef PWI2_VAR
              solnData(PWI2_VAR,i,j,k) = 0.0
#endif
#ifdef PWDE_VAR
              solnData(PWDE_VAR,i,j,k) = 0.0
#endif
#ifdef PWDA_VAR
              solnData(PWDA_VAR,i,j,k) = 0.0
#endif
#ifdef PWD1_VAR
              solnData(PWD1_VAR,i,j,k) = 0.0
#endif
#ifdef PWD2_VAR
              solnData(PWD2_VAR,i,j,k) = 0.0
#endif
              !       Break the cell into thsc_nSubZones^NDIM sub-zones, and iterate
              !       over centers of subzones. 
              !

              do kk = 1, (thsc_nSubZonesK-1)*k3dEff+1
#if NDIM == 3
                 zs = (zLeft(k)*real(2*(thsc_nSubZonesK-kk)+1) + zLeft(k+1)*real(2*kk-1)) / real(2 * thsc_nSubZonesK) 
#else
                 if (subLoop3) then
                    zs = (0.0 *real(2*(thsc_nSubZonesK-kk)+1) + 2.0*PI &
                              *real(2*kk-1)) / real(2 * thsc_nSubZonesK) 
                 else
                    zs = zz
                 end if
#endif


#if NDIM > 1
                 do jj = 1, (thsc_nSubZonesJ-1)*K2D+1
                    ys = (yLeft(j)*real(2*(thsc_nSubZonesJ-jj)+1) + yLeft(j+1)*real(2*jj-1)) / real(2 * thsc_nSubZonesJ) 
#else
                    ys = yy
#endif

                    do ii = 1, thsc_nSubZonesI
                       xs = (xLeft(i)*real(2*(thsc_nSubZonesI-ii)+1) + xLeft(i+1)*real(2*ii-1)) / real(2 * thsc_nSubZonesI) 
!!$                       dvc = dv * nvcInv
                       dvc = dvSub(ii,jj)

#ifdef DEBUG_THOMSONSCATTERING
999                    format(6(I4,1x),':',1P,3(G18.5))
                       if (thsc_logLevel .GE. THSC_LOGLEVEL_INFO_ALL) print 999,k,kk,j,jj,i,ii,zs,ys,xs
#endif

                       BeamLoop: do ibeam = 1,thsc_numberOfBeams
!!$                          laserIsOn  = (      (simTime >= thsc_beams (ibeam) % pulseStartingTime) &
!!$                                        .and. (simTime <= thsc_beams (ibeam) % pulseEndingTime)   )
                          laserIsOn  = (beamPower(ibeam) >= 0.0)
                          if (.NOT. laserIsOn) CYCLE BeamLoop
                       ! get the incoming laser power for this (sub)cell
                          call thsc_rayGetPowerIn(xs,ys,zs,xc,yc,zc,kiHatX,kiHatY,kiHatZ,ibeam,powerIn,inBeam,&
                                                  inMeasureRegion,xl,yl,zl)
#ifdef DEBUG_THOMSONSCATTERING
                          if (thsc_logLevel .GE. 980) then
                             if (inBeam .AND. powerIn > 1.e-8) &
                                  print*,'inBeam,inMeasureRegion,powerIn:',inBeam,inMeasureRegion,powerIn
                          end if
#endif
                          if (.NOT. inBeam) CYCLE BeamLoop
                          power = powerIn * beamPower(ibeam) * dvc
                          if (inMeasureRegion) then
#ifdef PWIN_VAR
                             solnData(PWIN_VAR,i,j,k) = solnData(PWIN_VAR,i,j,k) + powerIn * beamPower(ibeam)
#endif
                             !$omp atomic
                             thsc_beamAccuPower(ibeam) = thsc_beamAccuPower(ibeam) + power
                          end if
#ifdef PWIA_VAR
                          call thsc_checkCriticalFreqFullState(solnData(:,i,j,k), thsc_beams(ibeam) % omgL, &
                               forbiddenCritical)
                          if (.NOT. forbiddenCritical) &
                               solnData(PWIA_VAR,i,j,k) = solnData(PWIA_VAR,i,j,k) + powerIn * beamPower(ibeam)
#endif
                          ! kiHat{X,Y,Z} are components of kiHat, the unit vector in the
                          ! direction of k_i (wave vector of probe laser)
                          detected = .FALSE.
                          DetectorLoop: do detector = 1,thsc_numberOfDetectors
                             if (.NOT. thsc_detectorDetectsBeam(detector,ibeam)) &
                                  CYCLE DetectorLoop
                             call thsc_traceToDetector(solnData(:,i,j,k),xs,ys,zs,xc,yc,zc,kiHatX,kiHatY,kiHatZ,&
                                  dvc, power, ibeam,detector, inDetector,xl,yl,zl)
                             if (inDetector) then
                                detected = .TRUE.
!!$#ifdef PWDE_VAR
!!$                                solnData(PWDE_VAR,i,j,k) = solnData(PWDE_VAR,i,j,k) + powerIn * beamPower(ibeam) !!Now inside thsc_traceToDetector
!!$#endif
                                !$omp atomic
                                thsc_beams (ibeam) % numberOfRays = thsc_beams (ibeam) % numberOfRays + 1
                             end if

                          end do DetectorLoop
#if defined(PWI1_VAR)
                          if (.NOT. detected) then
                             call thsc_traceToDetector(solnData(:,i,j,k),xs,ys,zs,xc,yc,zc,kiHatX,kiHatY,kiHatZ,&
                                  dvc, power, ibeam,-1, inDetector,xl,yl,zl)
                          end if
#endif
                       end do BeamLoop

                    enddo
#if NDIM > 1
                 enddo
#endif
              enddo



#ifdef DEBUG_THOMSONSCATTERING
              if (thsc_logLevel .GE. THSC_LOGLEVEL_INFO_ALL) print*,'Density at',i,j,k,' is',solnData(DENS_VAR,i,j,k)
#endif

           enddo
#if NDIM == 1
           !$omp end do nowait
#endif
        enddo
#if NDIM == 2
        !$omp end do nowait
#endif
#if NDIM == 3
     enddo
     !$omp end do nowait
#endif
     !$omp end parallel

     deallocate(cellVolumes)
     call Grid_releaseBlkPtr(blockID, solnData)
     deallocate(xLeft)
     if (NDIM >= 2) then
        deallocate(yLeft)
     end if
     if (NDIM == 3) then
        deallocate(zLeft)
     end if
     deallocate(xCoord)
     deallocate(yCoord)
     deallocate(zCoord)
  end do
  !$omp end do
  !$omp end parallel

  deallocate(beamPower)

#ifdef DEBUG_THOMSONSCATTERING
  print*,'thsc_rayLoop done on proc',thsc_meshMe
  if (thsc_numberOfBeams > 0) print*,'numberOfRays for beam 1 is',thsc_beams (1) % numberOfRays
#endif
end subroutine thsc_rayLoop
