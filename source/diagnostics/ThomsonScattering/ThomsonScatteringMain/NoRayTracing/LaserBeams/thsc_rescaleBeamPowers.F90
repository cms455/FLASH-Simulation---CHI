!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserBeams/thsc_rescaleBeamPowers
!!
!! NAME
!!
!!  thsc_rescaleBeamPowers
!!
!! SYNOPSIS
!!
!!  call thsc_rescaleBeamPowers (real(IN) :: simTime)
!!
!! DESCRIPTION
!!
!!  Compute a rescaling factor for the power of probe laser beams.
!!
!!  When calling this routine, the measured laser power for a beam is
!!  compared with the desired laser power (from the pulse parameters).
!!  A scaling factor is computed from the quotient of the two.
!!
!!  This is a global (collective) operation. It begins with an MPI
!!  reduction of cumulative power, which must already have been
!!  computed on individual ranks and stored in thsc_beamAccuPower.
!!
!! ARGUMENTS
!!
!!  simTime - simulation time
!!
!! SIDE EFFECTS
!!
!!   The scaling factor for each beam is stored in thsc_beamPowerRescale(:).
!!***

subroutine thsc_rescaleBeamPowers (simTime)

  use ThomsonScattering_data,  ONLY : thsc_meshComm,               &
                                  thsc_meshMe,                 &
                                  thsc_meshNumProcs,           &
                                  thsc_globalMe,                 &
                                  thsc_maxRayCount,           &
                                  thsc_beams,                   &
                                  thsc_detectorAttrCountFull,   &
                                  thsc_logLevel,                &
                                  thsc_mpiDetectedRayType,      &
                                  thsc_numberOfBeams,           &
                                  thsc_numberOfDetectors,        &
                                  thsc_threadThomsonScBlockList, thsc_threadThomsonScWithinBlock,    &
                                  thsc_numberOfDiagnostics,     &
                                  thsc_detectedRayBuckets,      &
                                  thsc_detectedRayBucketCount,  &
                                  thsc_detectedRayBucketSize,   &
                                  thsc_detectedRayCount,        &
                                  thsc_detectedRayCountOffsets, &
                                  thsc_detectedRayCountProcs,   &
                                  thsc_kelvin2keV,              &
                                  thsc_detectedRays,            &
                                  thsc_beamAccuPower,           &
                                  thsc_beamMeasuredPower,       &
                                  thsc_beamPowerRescale
  
  use Driver_interface,    ONLY : Driver_abortFlash

  use thsc_interface,      ONLY : thsc_computeBeamPower, &
                                  thsc_ThomsonFormFactor

#include "Flash.h"
#include "constants.h"
#include "ThomsonScattering.h"

# include "Flash_mpi_implicitNone.fh"

  real,    intent (in) :: simTime

  integer :: bucketCount
  integer :: detector, beam
  integer :: error
  integer :: offset
  integer :: ray
  integer :: rank
  integer :: recordCount, nComp

  integer            :: pulseNumber
  real               :: deltaR, beamPower, timeStep

  if (thsc_meshMe .NE. thsc_globalMe) then
     ! In case of mesh replication, skip processing if we are not part of the first mesh.
     return                     ! Do nothing more!
  end if
!

  call MPI_AllReduce(thsc_beamAccuPower, thsc_beamMeasuredPower, thsc_numberOfBeams, &
       FLASH_REAL, MPI_SUM, &
       thsc_meshComm, error)

  do beam = 1, thsc_numberOfBeams

     call Driver_getDt(timeStep)
     pulseNumber = thsc_beams (beam) % pulseNumber
     call thsc_computeBeamPower (timeStep, simTime, pulseNumber,beamPower)

     deltaR = thsc_beams(beam) % powerMeasureDist1 + thsc_beams(beam) % powerMeasureDist2
     if (thsc_beamMeasuredPower(beam) .NE. 0.0) then
#ifdef DEBUG_THOMSONSCATTERING
        if (thsc_logLevel > 900) then
           if (thsc_meshMe == MASTER_PE) then
              print*,'...beamAccuPower    :',thsc_beamAccuPower
              print*,'...beamMeasuredPower:',thsc_beamMeasuredPower
              print*,'...allocated(thsc_beamPowerRescale):',allocated(thsc_beamPowerRescale)
              print*,'...    SHAPE(thsc_beamPowerRescale):',    SHAPE(thsc_beamPowerRescale)
              print*,'... deltaR :',deltaR
              print*,'... beamPower :',beamPower
           end if
        end if
#endif

        thsc_beamPowerRescale(beam) = beamPower * deltaR / thsc_beamMeasuredPower(beam)
     else
        if (thsc_logLevel .GE. THSC_LOGLEVEL_WARN_DATA) then
           print*,'WARNING: not rescaling beam power!'
           print*,'...beamAccuPower    :',thsc_beamAccuPower
           print*,'...beamMeasuredPower:',thsc_beamMeasuredPower
        end if
     end if
  end do
!
!
!     ...Ready! 
!
!
  return
end subroutine thsc_rescaleBeamPowers
