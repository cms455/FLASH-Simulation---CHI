!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_printBeamsData
!!
!! NAME
!!
!!  thsc_printBeamsData
!!
!! SYNOPSIS
!!
!!  call thsc_printBeamsData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data
!!  for all beams to a text file. The information is written out to a file named
!!  <basenm>ThomsonBeamsPrint.txt, where <basenm> is the runtime parameter for
!!  output file names.
!!
!!***

subroutine thsc_printBeamsData ()

  use Driver_interface,       ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_baseName, &
                                     thsc_beams,    &
                                     thsc_globalMe, &
                                     thsc_numberOfBeams

  implicit none
   
#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName
  character (len = BEAM_STRINGLENGTH) :: functionType
  character (len = BEAM_STRINGLENGTH) :: gridType
  character (len = 1)                  :: torsionAxis

  integer :: beam
  integer :: detector
  integer :: dimensions
  integer :: fileUnit
  integer :: nRays
  integer :: nTics1D, nTics2D
  integer :: pulseNumber
  integer :: ut_getFreeFileUnit

  real    :: axisMajL, axisMinL
  real    :: axisMajT, axisMinT
  real    :: criticalDensity
  real    :: gaussCenMaj, gaussCenMin
  real    :: gaussExp
  real    :: gaussRadMaj, gaussRadMin
  real    :: delta1D, delta2D
  real    :: distL2T
  real    :: firstTic1D, firstTic2D
  real    :: frequency
  real    :: gridWeight
  real    :: lensX, lensY, lensZ
  real    :: magnifyT2L
  real    :: pulseStart, pulseEnd
  real    :: targetX, targetY, targetZ
  real    :: torsionAngle
  real    :: unit1X, unit1Y, unit1Z
  real    :: unit2X, unit2Y, unit2Z
  real    :: wavelength
  real    :: powerMeasureDist1, powerMeasureDist2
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
  fileName = trim (thsc_baseName) // "ThomsonBeamsPrint.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all beams.
!
!
  do beam = 1, thsc_numberOfBeams

     functionType = thsc_beams (beam) % crossSectionFunctionType
     detector     = thsc_beams (beam) % detector
     dimensions   = thsc_beams (beam) % dimensionality
     distL2T      = thsc_beams (beam) % distanceLens2Target
     frequency    = thsc_beams (beam) % frequency
     criticalDensity = thsc_beams (beam) % criticalDensity
     gaussCenMaj  = thsc_beams (beam) % gaussianCenterMajor
     gaussCenMin  = thsc_beams (beam) % gaussianCenterMinor
     gaussExp     = thsc_beams (beam) % gaussianExponent
     gaussRadMaj  = thsc_beams (beam) % gaussianRadiusMajor
     gaussRadMin  = thsc_beams (beam) % gaussianRadiusMinor
     delta1D      = thsc_beams (beam) % gridDelta1stDim
     delta2D      = thsc_beams (beam) % gridDelta2ndDim
     firstTic1D   = thsc_beams (beam) % gridFirstTic1stDim
     firstTic2D   = thsc_beams (beam) % gridFirstTic2ndDim
     nTics1D      = thsc_beams (beam) % gridnTics1stDim
     nTics2D      = thsc_beams (beam) % gridnTics2ndDim
     gridType     = thsc_beams (beam) % gridType
     gridWeight   = thsc_beams (beam) % gridWeight
     axisMajL     = thsc_beams (beam) % lensSemiAxisMajor
     axisMinL     = thsc_beams (beam) % lensSemiAxisMinor
     lensX        = thsc_beams (beam) % lensX
     lensY        = thsc_beams (beam) % lensY
     lensZ        = thsc_beams (beam) % lensZ
     nRays        = thsc_beams (beam) % numberOfRays
     pulseNumber  = thsc_beams (beam) % pulseNumber
     pulseStart   = thsc_beams (beam) % pulseStartingTime
     pulseEnd     = thsc_beams (beam) % pulseEndingTime
     torsionAngle = thsc_beams (beam) % semiAxisMajorTorsionAngle
     torsionAxis  = thsc_beams (beam) % semiAxisMajorTorsionAxis
     unit1X       = thsc_beams (beam) % semiAxisUnitMajorX
     unit1Y       = thsc_beams (beam) % semiAxisUnitMajorY
     unit1Z       = thsc_beams (beam) % semiAxisUnitMajorZ
     unit2X       = thsc_beams (beam) % semiAxisUnitMinorX
     unit2Y       = thsc_beams (beam) % semiAxisUnitMinorY
     unit2Z       = thsc_beams (beam) % semiAxisUnitMinorZ
     magnifyT2L   = thsc_beams (beam) % target2LensMagnification
     axisMajT     = thsc_beams (beam) % targetSemiAxisMajor
     axisMinT     = thsc_beams (beam) % targetSemiAxisMinor
     targetX      = thsc_beams (beam) % targetX
     targetY      = thsc_beams (beam) % targetY
     targetZ      = thsc_beams (beam) % targetZ
     wavelength   = thsc_beams (beam) % wavelength
     powerMeasureDist1 = thsc_beams (beam) % powerMeasureDist1
     powerMeasureDist2 = thsc_beams (beam) % powerMeasureDist2

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i2)'     ) "                LASER BEAM NR ",beam
     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,es20.12)') " Distance lens center --> target center         = ", distL2T
     write (fileUnit,'(a,en20.12)') " Frequency of laser beam                        = ", frequency
     write (fileUnit,'(a,es20.12)') " Wavelength of laser beam                       = ", wavelength
     write (fileUnit,'(a,es20.12)') " Critical density for this frequency            = ", criticalDensity
     write (fileUnit,'(a,i6)'     ) " Pulse identification number                    = ", pulseNumber
     write (fileUnit,'(a,es20.12)') " Pulse overall starting time                    = ", pulseStart
     write (fileUnit,'(a,es20.12)') " Pulse overall ending time                      = ", pulseEnd
     write (fileUnit,'(a,i20)'    ) " Number of rays in beam                         = ", nRays
     write (fileUnit,'(a,i20)'    ) " Detector associated with beam                  = ", detector

     select case (dimensions)

     case (1)

     write (fileUnit,'(a,es20.12)') " Lens global x-coordinate                       = ", lensX
     write (fileUnit,'(a,es20.12)') " Target global x-coordinate                     = ", targetX
     write (fileUnit,'(a)'        ) " ------------------------------------------------ "

     case (2)

     write (fileUnit,'(a,a)'      ) " Cross section weight function type             = ", functionType
     write (fileUnit,'(a,a)'      ) " Grid type                                      = ", gridType
     write (fileUnit,'(a,es20.12)') " Grid weight                                    = ", gridWeight
     write (fileUnit,'(a,es20.12)') " Gaussian exponent                              = ", gaussExp
     write (fileUnit,'(a,es20.12)') " Gaussian center location along semiaxis        = ", gaussCenMaj
     write (fileUnit,'(a,es20.12)') " Gaussian radius along semiaxis                 = ", gaussRadMaj
     write (fileUnit,'(a,i20)'    ) " Number of tics on linear grid                  = ", nTics1D
     write (fileUnit,'(a,es20.12)') " Tic separation on linear grid                  = ", delta1D
     write (fileUnit,'(a,es20.12)') " First tic position on linear grid              = ", firstTic1D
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
     write (fileUnit,'(a,a)'      ) " Grid type                                      = ", gridType
     write (fileUnit,'(a,es20.12)') " Grid weight                                    = ", gridWeight
     write (fileUnit,'(a,es20.12)') " Gaussian exponent                              = ", gaussExp
     write (fileUnit,'(a,es20.12)') " Gaussian center location along major semiaxis  = ", gaussCenMaj
     write (fileUnit,'(a,es20.12)') " Gaussian center location along minor semiaxis  = ", gaussCenMin
     write (fileUnit,'(a,es20.12)') " Gaussian radius along major semiaxis           = ", gaussRadMaj
     write (fileUnit,'(a,es20.12)') " Gaussian radius along minor semiaxis           = ", gaussRadMin
     write (fileUnit,'(a,i20)'    ) " Number of tics on grids 1st dimension          = ", nTics1D
     write (fileUnit,'(a,i20)'    ) " Number of tics on grids 2nd dimension          = ", nTics2D
     write (fileUnit,'(a,es20.12)') " Tic separation on grid 1st dimension           = ", delta1D
     write (fileUnit,'(a,es20.12)') " Tic separation on grid 2nd dimension           = ", delta2D
     write (fileUnit,'(a,es20.12)') " First tic position on grid 1st dimension       = ", firstTic1D
     write (fileUnit,'(a,es20.12)') " First tic position on grid 2nd dimension       = ", firstTic2D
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
     write (fileUnit,'(a,es20.12)') " Dist 1 for measuring laser power for rescaling = ", powerMeasureDist1
     write (fileUnit,'(a,es20.12)') " Dist 2 for measuring laser power for rescaling = ", powerMeasureDist2
     write (fileUnit,'(a)'        ) " ------------------------------------------------ "

     case default

     call Driver_abortFlash ("thsc_printBeamsData: Bad dimensionality of beam (programmers fault)!")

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
end subroutine thsc_printBeamsData
