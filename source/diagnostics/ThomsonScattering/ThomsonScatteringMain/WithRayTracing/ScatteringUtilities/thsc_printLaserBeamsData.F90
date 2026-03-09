!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printLaserBeamsData
!!
!! NAME
!!
!!  thsc_printLaserBeamsData
!!
!! SYNOPSIS
!!
!!  call thsc_printLaserBeamsData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all
!!  Thomson laser beams to a text file. The information is written out to a file named
!!  <basenm>ThscLaserBeamsPrint.txt, where <basenm> is the runtime parameter for
!!  output file names.
!!
!!***

subroutine thsc_printLaserBeamsData ()

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_baseName,          &
                                      thsc_laserBeams,        &
                                      thsc_globalMe,          &
                                      thsc_numberOfLaserBeams

  implicit none
   
#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName
  character (len = BEAM_STRING_LENGTH) :: functionType
  character (len = 1)                  :: torsionAxis

  logical :: noDeposition

  integer :: beam
  integer :: dimensions
  integer :: fileUnit
  integer :: nRays
  integer :: pulseNumber
  integer :: seed
  integer :: ut_getFreeFileUnit

  real    :: axisMajL, axisMinL
  real    :: axisMajT, axisMinT
  real    :: gaussCenMaj, gaussCenMin
  real    :: gaussExp
  real    :: gaussRadMaj, gaussRadMin
  real    :: distL2T
  real    :: frequency
  real    :: lensX, lensY, lensZ
  real    :: magnifyT2L
  real    :: omega
  real    :: polAngle
  real    :: pulseStart, pulseEnd
  real    :: targetX, targetY, targetZ
  real    :: torsionAngle
  real    :: unit1X, unit1Y, unit1Z
  real    :: unit2X, unit2Y, unit2Z
  real    :: wavelength
!
!
!   ...Do the printout only on the master processor.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (thsc_baseName) // "ThscLaserBeamsPrint.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all LaserBeams.
!
!
  do beam = 1, thsc_numberOfLaserBeams

     functionType = thsc_LaserBeams (beam) % crossSectionFunctionType
     dimensions   = thsc_LaserBeams (beam) % dimensionality
     distL2T      = thsc_LaserBeams (beam) % distanceLens2Target
     frequency    = thsc_LaserBeams (beam) % frequency
     gaussCenMaj  = thsc_LaserBeams (beam) % gaussianCenterMajor
     gaussCenMin  = thsc_LaserBeams (beam) % gaussianCenterMinor
     gaussExp     = thsc_LaserBeams (beam) % gaussianExponent
     gaussRadMaj  = thsc_LaserBeams (beam) % gaussianRadiusMajor
     gaussRadMin  = thsc_LaserBeams (beam) % gaussianRadiusMinor
     seed         = thsc_LaserBeams (beam) % gridSeed
     axisMajL     = thsc_LaserBeams (beam) % lensSemiAxisMajor
     axisMinL     = thsc_LaserBeams (beam) % lensSemiAxisMinor
     lensX        = thsc_LaserBeams (beam) % lensX
     lensY        = thsc_LaserBeams (beam) % lensY
     lensZ        = thsc_LaserBeams (beam) % lensZ
     noDeposition = thsc_LaserBeams (beam) % noEnergyDeposition
     nRays        = thsc_LaserBeams (beam) % numberOfRays
     omega        = thsc_LaserBeams (beam) % omega
     polAngle     = thsc_LaserBeams (beam) % polarizationAngle
     pulseNumber  = thsc_LaserBeams (beam) % pulseNumber
     pulseStart   = thsc_LaserBeams (beam) % pulseStartingTime
     pulseEnd     = thsc_LaserBeams (beam) % pulseEndingTime
     torsionAngle = thsc_LaserBeams (beam) % semiAxisMajorTorsionAngle
     torsionAxis  = thsc_LaserBeams (beam) % semiAxisMajorTorsionAxis
     unit1X       = thsc_LaserBeams (beam) % semiAxisUnitMajorX
     unit1Y       = thsc_LaserBeams (beam) % semiAxisUnitMajorY
     unit1Z       = thsc_LaserBeams (beam) % semiAxisUnitMajorZ
     unit2X       = thsc_LaserBeams (beam) % semiAxisUnitMinorX
     unit2Y       = thsc_LaserBeams (beam) % semiAxisUnitMinorY
     unit2Z       = thsc_LaserBeams (beam) % semiAxisUnitMinorZ
     magnifyT2L   = thsc_LaserBeams (beam) % target2LensMagnification
     axisMajT     = thsc_LaserBeams (beam) % targetSemiAxisMajor
     axisMinT     = thsc_LaserBeams (beam) % targetSemiAxisMinor
     targetX      = thsc_LaserBeams (beam) % targetX
     targetY      = thsc_LaserBeams (beam) % targetY
     targetZ      = thsc_LaserBeams (beam) % targetZ
     wavelength   = thsc_LaserBeams (beam) % wavelength

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i2)'     ) "                LASER BEAM NR ",beam
     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,es20.12)') " Distance lens center --> target center         = ", distL2T
     write (fileUnit,'(a,es20.12)') " Frequency of laser beam (Hz)                   = ", frequency
     write (fileUnit,'(a,es20.12)') " Angular frequency of laser beam (rad/s)        = ", omega
     write (fileUnit,'(a,es20.12)') " Wavelength of laser beam                       = ", wavelength
     write (fileUnit,'(a,es20.12)') " Polarization angle of laser beam               = ", polAngle
     write (fileUnit,'(a,i6)'     ) " Pulse identification number                    = ", pulseNumber
     write (fileUnit,'(a,es20.12)') " Pulse overall starting time                    = ", pulseStart
     write (fileUnit,'(a,es20.12)') " Pulse overall ending time                      = ", pulseEnd
     write (fileUnit,'(a,i20)'    ) " Number of rays in beam                         = ", nRays
     write (fileUnit,'(a,L1)'     ) " No energy deposition?                          = ", noDeposition

     select case (dimensions)

     case (1)

     write (fileUnit,'(a,es20.12)') " Lens global x-coordinate                       = ", lensX
     write (fileUnit,'(a,es20.12)') " Target global x-coordinate                     = ", targetX
     write (fileUnit,'(a)'        ) " ------------------------------------------------ "

     case (2)

     write (fileUnit,'(a,a)'      ) " Cross section weight function type             = ", functionType
     write (fileUnit,'(a,es20.12)') " Gaussian exponent                              = ", gaussExp
     write (fileUnit,'(a,es20.12)') " Gaussian center location along semiaxis        = ", gaussCenMaj
     write (fileUnit,'(a,es20.12)') " Gaussian radius along semiaxis                 = ", gaussRadMaj
     write (fileUnit,'(a,i20)'    ) " Initial seed value for random grid             = ", seed
     write (fileUnit,'(a,es20.12)') " Lens linear semiaxis length                    = ", axisMajL
     write (fileUnit,'(a,es20.12)') " Lens global x-coordinate                       = ", lensX
     write (fileUnit,'(a,es20.12)') " Lens global y-coordinate                       = ", lensY
     write (fileUnit,'(a,es20.12)') " Linear semiaxis unit vector x-coordinate       = ", unit1X
     write (fileUnit,'(a,es20.12)') " Linear semiaxis unit vector y-coordinate       = ", unit1Y
     write (fileUnit,'(a,es20.12)') " Target linear semiaxis length                  = ", axisMajT
     write (fileUnit,'(a,es20.12)') " Target global x-coordinate                     = ", targetX
     write (fileUnit,'(a,es20.12)') " Target global y-coordinate                     = ", targetY
     write (fileUnit,'(a,es20.12)') " Target -> lens magnification factor            = ", magnifyT2L
     write (fileUnit,'(a)'        ) " ------------------------------------------------ "

     case (3)

     write (fileUnit,'(a,a)'      ) " Cross section weight function type             = ", functionType
     write (fileUnit,'(a,es20.12)') " Gaussian exponent                              = ", gaussExp
     write (fileUnit,'(a,es20.12)') " Gaussian center location along major semiaxis  = ", gaussCenMaj
     write (fileUnit,'(a,es20.12)') " Gaussian center location along minor semiaxis  = ", gaussCenMin
     write (fileUnit,'(a,es20.12)') " Gaussian radius along major semiaxis           = ", gaussRadMaj
     write (fileUnit,'(a,es20.12)') " Gaussian radius along minor semiaxis           = ", gaussRadMin
     write (fileUnit,'(a,i20)'    ) " Initial seed value for random grid             = ", seed
     write (fileUnit,'(a,es20.12)') " Lens major semiaxis length                     = ", axisMajL
     write (fileUnit,'(a,es20.12)') " Lens minor semiaxis length                     = ", axisMinL
     write (fileUnit,'(a,es20.12)') " Lens global x-coordinate                       = ", lensX
     write (fileUnit,'(a,es20.12)') " Lens global y-coordinate                       = ", lensY
     write (fileUnit,'(a,es20.12)') " Lens global z-coordinate                       = ", lensZ
     write (fileUnit,'(a,es20.12)') " Major semiaxis torsion angle (rad)             = ", torsionAngle
     write (fileUnit,'(a,a1)'     ) " Major semiaxis torsion axis                    = ", torsionAxis
     write (fileUnit,'(a,es20.12)') " Major semiaxis unit vector x-coordinate        = ", unit1X
     write (fileUnit,'(a,es20.12)') " Major semiaxis unit vector y-coordinate        = ", unit1Y
     write (fileUnit,'(a,es20.12)') " Major semiaxis unit vector z-coordinate        = ", unit1Z
     write (fileUnit,'(a,es20.12)') " Minor semiaxis unit vector x-coordinate        = ", unit2X
     write (fileUnit,'(a,es20.12)') " Minor semiaxis unit vector y-coordinate        = ", unit2Y
     write (fileUnit,'(a,es20.12)') " Minor semiaxis unit vector z-coordinate        = ", unit2Z
     write (fileUnit,'(a,es20.12)') " Target major semiaxis length                   = ", axisMajT
     write (fileUnit,'(a,es20.12)') " Target minor semiaxis length                   = ", axisMinT
     write (fileUnit,'(a,es20.12)') " Target global x-coordinate                     = ", targetX
     write (fileUnit,'(a,es20.12)') " Target global y-coordinate                     = ", targetY
     write (fileUnit,'(a,es20.12)') " Target global z-coordinate                     = ", targetZ
     write (fileUnit,'(a,es20.12)') " Target -> lens magnification factor            = ", magnifyT2L
     write (fileUnit,'(a)'        ) " ------------------------------------------------ "

     case default

     call Driver_abortFlash ("thsc_printLaserBeamsData: Bad dimensionality of beam (programmers fault)!")

     end select

  end do
!
!
!   ...Close the printout file.
!
!
  close (fileUnit)
!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_printLaserBeamsData
