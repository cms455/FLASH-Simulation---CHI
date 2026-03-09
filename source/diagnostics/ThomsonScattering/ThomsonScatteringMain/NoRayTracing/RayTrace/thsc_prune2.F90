!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/RayTrace/thsc_prune2
!!
!! NAME
!!
!!  thsc_prune2
!!
!! SYNOPSIS
!!
!!  call thsc_prune2(integer(in) :: blockCount,
!!                   integer(in) :: blockList(1:blockCount))
!!
!! DESCRIPTION
!!
!!   Second pass processing the list of detected rays.
!!
!!   Eliminate rays from the list that cannot possibly contribute
!!   to the detected spectrum and are not needed for any further
!!   diagnostic output; als set some UNK variables, see SIDE EFFECTS;
!!   also compute and store final polarization rotation angle (including
!!   Faraday rotation effect).
!!
!! ARGUMENTS
!!
!!   blockCount : number of leaf blocks
!!
!!   blockList :  list of leaf blocks
!!
!! SIDE EFFECTS
!!
!!  Sets the following UNK variables if they are defined:
!!
!!    PWI2_VAR     : power density of incoming laser, attenuated by energy loss along ray path
!!    PWD2_VAR     : power density that can be detected, attenuated by energy loss along ray path
!!
!!  Modifies the following attributes in thsc_detectedRays:
!!
!!    DETECTOR_DPHIOUT : polarization angle, that is DETECTOR_DPHI modified by scattering event
!!                       and Faraday rotation along the path.
!!
!!  The list in array thsc_detectedRays(:,:) is modified and thsc_detectedRayCount
!!  is lowered if any rays are eliminated.
!!
!!***

subroutine thsc_prune2 (blockCount, blockList)

  use Grid_interface, ONLY:       Grid_getLocalBlkIDFromPos,         &
                                  Grid_getBlkPtr,               &
                                  Grid_releaseBlkPtr,           &
                                  Grid_coordTransfm,            &
                                  Grid_getBlkBoundBox,          &
                                  Grid_getDeltas,               &
                                  Grid_getMaxRefinement

  use Eos_interface, ONLY :       Eos_getAbarZbar

  use ThomsonScattering_data,  ONLY : thsc_meshComm,               &
                                  thsc_meshMe,                 &
                                  thsc_meshNumProcs,           &
                                  thsc_globalMe,                 &
                                  thsc_maxRayCount,           &
                                  thsc_boltzmann,               &
                                  thsc_speedOfLight,            &
                                  thsc_speedOfLightInv,         &
                                  thsc_detectors,               &
                                  thsc_detectorAttrCountFull,   &
                                  thsc_mpiDetectedRayType,      &
                                  thsc_numberOfDetectors,        &
                                  thsc_threadThomsonScBlockList, thsc_threadThomsonScWithinBlock,    &
                                  thsc_numberOfDiagnostics,     &
                                  thsc_detectedRayBuckets,      &
                                  thsc_detectedRayBucketCount,  &
                                  thsc_detectedRayBucketSize,   &
                                  thsc_detectedRayCount,        &
                                  thsc_detectedRayCountOffsets, &
                                  thsc_detectedRayCountProcs,   &
                                  thsc_Ninte,                   &
                                  thsc_computeSpectra,          &
                                  thsc_kelvin2keV,              &
                                  thsc_detectedRayRecordCount,  &
                                  thsc_detectedRays,            &
                                  thsc_beams,                   &
                                  thsc_beamAccuPower,           &
                                  thsc_beamMeasuredPower,       &
                                  thsc_beamPowerRescale
  
  use ThomsonScattering_data, ONLY : thsc_electronRadius
  use ThomsonScattering_data, ONLY : thsc_avogadro

  use Driver_interface,    ONLY : Driver_abortFlash, &
                                  Driver_getNStep


#include "Flash.h"
#include "constants.h"
#include "ThomsonScattering.h"

#include "Flash_mpi_implicitNone.fh"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  integer :: detector, beam

  real               :: sa, attenuation, dphi, dv, power
  real               :: dphiIn, dphiOut

  real, POINTER      :: solnData(:,:,:,:)
  integer            :: blockID, procID
  integer            :: ir,irOut
  integer            :: i,  j,  k
  real               :: xxi,yyi,zzi
  real               :: ye, nele
  real,dimension(MDIM) :: delta,delInv
  real,dimension(LOW:HIGH,MDIM) :: bndBox
  logical            :: wantPowerIn, wantTotalCS, addToUnkDiag, prune, foundBlock


  real   ,dimension(MDIM) :: pos



!!$  for each ray:
!!$    * check ray if attenuation factor is 0 (ray is extinguished)
!!$    * Compute and store final polarization rotation angle (incl Faraday rot effect)
!!$    * save various powers in PWI2 and / or PWD2 variables

  
#if defined(PWI2_VAR)
  wantPowerIn = .TRUE.
#else
  wantPowerIn = .FALSE.
#endif
#if defined(PWD2_VAR)
  wantTotalCS = .TRUE.
#else
  wantTotalCS = .FALSE.
#endif

! #define attLowBound (1.e-08)
#define attLowBound (1.e-06)
#define attLowBoundForUnk (1.e-20)
  irOut = 0
  do ir=1,thsc_detectedRayCount  ! or thsc_detectedRayCountProcs(thsc_meshMe)

     attenuation =     thsc_detectedRays (DETECTOR_ATTEN,ir)
     power       =     thsc_detectedRays (DETECTOR_POWER,ir)
     dv          =     thsc_detectedRays (DETECTOR_CELLV,ir)
     sa          =     thsc_detectedRays (DETECTOR_SA   ,ir)
     dphi        =     thsc_detectedRays (DETECTOR_DPHI ,ir)
     detector    = int(thsc_detectedRays (DETECTOR_DETC ,ir))
     beam        = int(thsc_detectedRays (DETECTOR_BEAM ,ir))
     ! detector should alsways be nonzero, thsc_prune1 should have alreadu pruned other rays
     if (detector > 0) then
        dphiIn  = thsc_detectors (detector) % dphi
     end if
     if (beam > 0) then
        dphiIn  = thsc_beams     (beam) % dphi
     end if
     dphiOut = &
          thsc_changedPolarAngle(thsc_detectedRays(DETECTOR_DPHI ,ir), sa) &
          + thsc_detectedRays (DETECTOR_FARRO2,ir) &
          - dphiIn
     thsc_detectedRays (DETECTOR_DPHIOUT,ir) = dphiOut

     addToUnkDiag = ((wantPowerIn .OR. wantTotalCS) .AND. attenuation .GE. attLowBoundForUnk)
     if (wantTotalCS .AND. .NOT. wantPowerIn .AND. detector .LE. 0) &
          addToUnkDiag = .FALSE.
     if (addToUnkDiag) then
        pos(IAXIS) = thsc_detectedRays (DETECTOR_CELLX,ir)
        pos(JAXIS) = thsc_detectedRays (DETECTOR_CELLY,ir)
        pos(KAXIS) = thsc_detectedRays (DETECTOR_CELLZ,ir)
        call Grid_coordTransfm(pos(IAXIS),pos(JAXIS),pos(KAXIS), &
             xxi,yyi,zzi, CARTESIAN, -1, NDIM)
        call Grid_getLocalBlkIDFromPos((/xxi,yyi,zzi/),blockID,procID,blockList,blockCount,&
             blockType=LEAF)
        foundBlock = (blockID > 0 .AND. procID == thsc_meshMe .AND. &
                      blockID .LE. MAXBLOCKS)
        if (.NOT. foundBlock) then !We should find the block locally. If not, something went wrong.
           print*,'[thsc_prune2] Block not found for ray# ',ir,'(new #', irOut+1,')!',blockID,&
                '@',thsc_meshMe,&
                ',pos=',pos,',R,Z,phi=',(/xxi,yyi,zzi/)
        end if
        if (foundBlock) then    !now find the right cell
        
           call Grid_getBlkBoundBox(blockID,bndBox)
           call Grid_getDeltas(blockID,delta)
           delInv = 1.0
           delInv(1:NDIM)=1.0/delta(1:NDIM) !! take the division out of the loop
           i = NGUARD + 1 + int( (xxi-bndBox(LOW,IAXIS)) / delta(IAXIS) )
#if NDIM > 1
           j = NGUARD + 1 + int( (yyi-bndBox(LOW,JAXIS)) / delta(JAXIS) )
#else
           j = 1
#endif
#if NDIM == 3
           k = NGUARD + 1 + int( (zzi-bndBox(LOW,KAXIS)) / delta(KAXIS) )
#else
           k = 1
#endif
!!$           print,'i,j,k:',i,j,k,pos(1:2)

           call Grid_getBlkPtr(blockID,solnData,CENTER)
           ! add contributions to the block cell:

           if (wantTotalCS) then
              call Eos_getAbarZbar(solnData(:,i,j,k),Ye=ye)
              nele = ye*solnData(DENS_VAR,i,j,k) * thsc_avogadro
           end if

#ifdef PWD2_VAR
           if (detector > 0) then
              solnData(PWD2_VAR,  i,j,k) = solnData(PWD2_VAR,  i,j,k) + power / dv &
                * nele                                          &
                * thsc_electronRadius**2                        &
                * (1.0 - (sin (sa) * cos (dphi)) ** 2)  *  3.0
           end if
#endif
#ifdef PWI2_VAR
           solnData(PWI2_VAR,  i,j,k) = solnData(PWI2_VAR,  i,j,k) + power / dv
#endif
           call Grid_releaseBlkPtr(blockID,solnData,CENTER)
        end if
        
     end if


     prune = (attenuation < attLowBound) .OR. (detector .LE. 0) !.AND. irOut*2*thsc_meshNumProcs > thsc_maxRayCount )
     if (prune) then
        CYCLE
     else
        irOut = irOut + 1
     end if
     if (irOut < ir) then
        thsc_detectedRays (:,irOut) = thsc_detectedRays (:,ir)
     end if
  end do

  if (irOut .NE. thsc_detectedRayCount) then
     print*,'[thsc_prune2] Reduced detectedRayCount from',thsc_detectedRayCount,' to', irOut,' @',thsc_meshMe
     thsc_detectedRayCount = irOut
  end if



#ifdef DEBUG_THOMSONSCATTERING
  print*,'End of thsc_prune2:',thsc_meshMe,' done.'
#endif
!!$  call MPI_BARRIER(thsc_meshComm,error)

contains
  ! Given an input polarization angle dphi and a scattering angle sa,
  ! return the changed polarization angle after Thomson scattering.
  real function thsc_changedPolarAngle(dphi, sa)
    real,intent(IN) :: dphi, sa
    real :: res, phi

    phi = 0.5*PI - dphi
    res = atan2(cos(phi), cos(sa)*sin(phi))

    thsc_changedPolarAngle = res
  end function thsc_changedPolarAngle
end subroutine thsc_prune2
