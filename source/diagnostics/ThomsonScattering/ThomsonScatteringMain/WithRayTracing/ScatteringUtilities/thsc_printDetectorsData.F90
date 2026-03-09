!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printDetectorsData
!!
!! NAME
!!
!!  thsc_printDetectorsData
!!
!! SYNOPSIS
!!
!!  call thsc_printDetectorsData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all
!!  Thomson detectors to a text file. The information is written out to a file named
!!  <basenm>ThscDetectorsPrint.txt, where <basenm> is the runtime parameter for output file
!!  names.
!!
!!***

subroutine thsc_printDetectorsData ()

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_baseName,         &
                                      thsc_detectors,        &
                                      thsc_globalMe,         &
                                      thsc_numberOfDetectors

  implicit none
   
#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName
  character (len =  1                ) :: torsionAxis

  logical :: noDeflection, noPowerLoss
  logical :: screenFlux, screenLambda
  logical :: skipTimeRes
  logical :: useRelTerm

  integer :: detector
  integer :: dimension
  integer :: fileUnit
  integer :: laserBeam
  integer :: nRays
  integer :: nSpecPoints
  integer :: seed
  integer :: ut_getFreeFileUnit

  real    :: axisMajL, axisMinL
  real    :: axisMajT, axisMinT
  real    :: distL2T
  real    :: lensArea
  real    :: lensX, lensY, lensZ
  real    :: magnifyT2L
  real    :: omegaMin, omegaMax
  real    :: targetX, targetY, targetZ
  real    :: torsionAngle
  real    :: unit1X, unit1Y, unit1Z
  real    :: unit2X, unit2Y, unit2Z
  real    :: waveMin, waveMax, waveBin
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
  fileName = trim (thsc_baseName) // "ThscDetectorsPrint.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, thsc_numberOfDetectors

     dimension    = thsc_detectors (detector) % dimensionality
     distL2T      = thsc_detectors (detector) % distanceLens2Target
     seed         = thsc_detectors (detector) % gridSeed
     laserBeam    = thsc_detectors (detector) % laserBeam
     axisMajL     = thsc_detectors (detector) % lensSemiAxisMajor
     axisMinL     = thsc_detectors (detector) % lensSemiAxisMinor
     lensArea     = thsc_detectors (detector) % lensSurfaceArea
     lensX        = thsc_detectors (detector) % lensX
     lensY        = thsc_detectors (detector) % lensY
     lensZ        = thsc_detectors (detector) % lensZ
     noDeflection = thsc_detectors (detector) % noRayDeflection
     noPowerLoss  = thsc_detectors (detector) % noRayPowerLoss
     nRays        = thsc_detectors (detector) % numberOfRays
     nSpecPoints  = thsc_detectors (detector) % numberOfSpecPoints
     omegaMin     = thsc_detectors (detector) % omegas (1)
     omegaMax     = thsc_detectors (detector) % omegas (nSpecPoints)
     screenFlux   = thsc_detectors (detector) % screenSpectralFlux
     screenLambda = thsc_detectors (detector) % screenWavelengths
     torsionAngle = thsc_detectors (detector) % semiAxisMajorTorsionAngle
     torsionAxis  = thsc_detectors (detector) % semiAxisMajorTorsionAxis
     unit1X       = thsc_detectors (detector) % semiAxisUnitMajorX
     unit1Y       = thsc_detectors (detector) % semiAxisUnitMajorY
     unit1Z       = thsc_detectors (detector) % semiAxisUnitMajorZ
     unit2X       = thsc_detectors (detector) % semiAxisUnitMinorX
     unit2Y       = thsc_detectors (detector) % semiAxisUnitMinorY
     unit2Z       = thsc_detectors (detector) % semiAxisUnitMinorZ
     skipTimeRes  = thsc_detectors (detector) % skipTimeResolve
     magnifyT2L   = thsc_detectors (detector) % target2LensMagnification
     axisMajT     = thsc_detectors (detector) % targetSemiAxisMajor
     axisMinT     = thsc_detectors (detector) % targetSemiAxisMinor
     targetX      = thsc_detectors (detector) % targetX
     targetY      = thsc_detectors (detector) % targetY
     targetZ      = thsc_detectors (detector) % targetZ
     useRelTerm   = thsc_detectors (detector) % useRelativityTerm
     waveBin      = thsc_detectors (detector) % wavelengthBin
     waveMin      = thsc_detectors (detector) % wavelengthMin
     waveMax      = thsc_detectors (detector) % wavelengthMax

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i4)'     ) "               THOMSON DETECTOR NR ",detector
     write (fileUnit,'(/)'        )

     write (fileUnit,'(a,es20.12)') " Distance lens center --> target center         = ", distL2T
     write (fileUnit,'(a,i20)'    ) " Dimensionality of detector                     = ", dimension
     write (fileUnit,'(a,i20)'    ) " Laser beam identification number               = ", laserBeam
     write (fileUnit,'(a,i20)'    ) " Number of detector rays                        = ", nRays
     write (fileUnit,'(a,i20)'    ) " Number of spectral points                      = ", nSpecPoints
     write (fileUnit,'(a,es20.12)') " Recording spectral wavelength bin size (cm)    = ", waveBin
     write (fileUnit,'(a,es20.12)') " Minimum recording spectral wavelength (cm)     = ", waveMin
     write (fileUnit,'(a,es20.12)') " Maximum recording spectral wavelength (cm)     = ", waveMax
     write (fileUnit,'(a,es20.12)') " Minimum recording angular frequency (rad/s)    = ", omegaMin
     write (fileUnit,'(a,es20.12)') " Maximum recording angular frequency (rad/s)    = ", omegaMax
     write (fileUnit,'(a,L1)'     ) " Screen output (T:power/frequecy, F:power)      = ", screenFlux
     write (fileUnit,'(a,L1)'     ) " Screen output (T:wavelengths, F:frequencies)   = ", screenLambda
     write (fileUnit,'(a,L1)'     ) " Use 1st order v/c term of 2 * omega / omegaI?  = ", useRelTerm
     write (fileUnit,'(a,L1)'     ) " Skip time resolve into time-tagged files?      = ", skipTimeRes
     write (fileUnit,'(a,L1)'     ) " No laser -> detector ray deflection?           = ", noDeflection
     write (fileUnit,'(a,L1)'     ) " No laser -> detector ray power loss?           = ", noPowerLoss
     write (fileUnit,'(a,i20)'    ) " Initial seed value for random grid             = ", seed
     write (fileUnit,'(a,es20.12)') " Lens major semiaxis length                     = ", axisMajL
     write (fileUnit,'(a,es20.12)') " Lens minor semiaxis length                     = ", axisMinL
     write (fileUnit,'(a,es20.12)') " Lens surface area                              = ", lensArea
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
end subroutine thsc_printDetectorsData
