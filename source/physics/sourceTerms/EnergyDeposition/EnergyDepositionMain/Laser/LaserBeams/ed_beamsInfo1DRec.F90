!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserBeams/ed_beamsInfo1DRec
!!
!! NAME
!!
!!  ed_beamsInfo1DRec
!!
!! SYNOPSIS
!!
!!  call ed_beamsInfo1DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the beams for those geometries consisting formally of 1D
!!  rectangular grids (cartesian + spherical). In here all beam information is generated
!!  that can be generated at initialization. Currently it contains the following:
!!
!!         1) Calculate the lens to target distance and incorporate some
!!            additional info (time duration) regarding the pulses associated
!!            with each beam.
!!
!!         2) Calculate (if requested) the target intensity factor to mimic a
!!            circular 3D beam. As 1D beams have no volume, this factor will enable
!!            to get similar beam intensities when comparing to inherent 3D simulations
!!            (like for example 2D cylindrical or other 3D cases). The default target
!!            intensity factor is set to a default of 1., which is synonymous with
!!            ignoring that factor. Only 1D cartesian grids are considred because the
!!            1D cartesian is a true linear grid. 1D cylindrical grids actually represent
!!            2D laser disks and the connection to circular 3D beams is not so clear.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine ed_beamsInfo1DRec ()

  use Driver_interface,       ONLY : Driver_abortFlash

  use Logfile_interface,      ONLY : Logfile_stamp

  use EnergyDeposition_data,  ONLY : ed_adjustBeamsTargetIntensity, &
                                     ed_beams,                      &
                                     ed_gridGeometry,               &
                                     ed_numberOfBeams,              &
                                     ed_pulseNumberOfSections,      &
                                     ed_pulses

  implicit none

#include "EnergyDeposition.h"
#include "Flash.h"
#include "constants.h"

  integer :: beam
  integer :: lastSection
  integer :: pulseNumber

  real    :: beamLength
  real    :: beginTime, endTime
  real    :: lensX
  real    :: targetIntensityFactor
  real    :: targetSemiAxis
  real    :: targetX
!
!
!     ...Loop over all beams.
!
!
  do beam = 1, ed_numberOfBeams

     lensX          = ed_beams (beam) % lensX
     pulseNumber    = ed_beams (beam) % pulseNumber
     targetSemiAxis = ed_beams (beam) % targetSemiAxisMajor
     targetX        = ed_beams (beam) % targetX
!
!
!     ...Set the dimensionality indicator of the beam.
!
!
     ed_beams (beam) % dimensionality = 1
!
!
!     ...If requested, calculate the 1D cartesian target intensity factor. This factor
!        is needed to directly compare 3D type simulations (2D cylindical or othe 3D cases)
!        with corresponding 1D cartesian simulations. In 1D cartesian simulations, the
!        definition of a cell volume is given as:
!
!                 1D cartesian grids:   dx * 1cm * 1cm
!                                      (dx is the 1D cell cartesian dimension)
!
!        and the 1cm factors are added to complete the concept of 'volume'. Hence, in
!        1D cartesian simulations, the beam intensity (power/area) areas are implicitly
!        given as:
!
!                 1D cartesian beam area:   1cm * 1cm
!
!        For the 3D circular beam we are trying to simulate a beam  area of:
!
!                 3D circular beam area: targetSemiAxis^2 * pi cm^2.
!
!        The target intensity factor will correct for this discrepancy and its value
!        will be:
!
!                target intensity factor = (3D circular / 1D) beam area
!                                        = pi * targetSemiAxis^2  (for 1D cartesian)
!
!        This factor is used to multiply the 1D cell volume (and cell mass) to mimic the
!        circular 3D beam.
!
!
     targetIntensityFactor = 1.0   ! the default

     if (ed_adjustBeamsTargetIntensity .and. ed_gridGeometry == GRID_1DCARTESIAN) then
         targetIntensityFactor = PI * targetSemiAxis * targetSemiAxis
     end if

     ed_beams (beam) % targetIntensityFactor = targetIntensityFactor
!
!
!     ...Calculate distance from lens to target and pulse time bounds for each beam.
!
!
     beamLength = abs (targetX - lensX)

     lastSection = ed_pulseNumberOfSections (pulseNumber)
     beginTime   = ed_pulses (1,             pulseNumber) % pulseTime
     endTime     = ed_pulses (lastSection,   pulseNumber) % pulseTime

     ed_beams (beam) % distanceLens2Target = beamLength
     ed_beams (beam) % pulseStartingTime   = beginTime
     ed_beams (beam) % pulseEndingTime     = endTime

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine ed_beamsInfo1DRec
