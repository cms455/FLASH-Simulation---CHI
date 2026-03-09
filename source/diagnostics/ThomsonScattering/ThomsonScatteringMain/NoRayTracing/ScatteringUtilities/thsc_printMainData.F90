!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_printMainData
!!
!! NAME
!!
!!  thsc_printMainData
!!
!! SYNOPSIS
!!
!!  call thsc_printMainData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints the main data of the proton imaging unit after initialization.
!!  The information is written out to a file named <basenm>ThomsonScatteringMainPrint.txt, where
!!  <basenm> is the runtime parameter for output file names.
!!
!!***

subroutine thsc_printMainData ()

  use ThomsonScattering_data,  ONLY : thsc_badTiltingAxis,          &
                                  thsc_baseName,                &
!                                  thsc_cellStepTolerance,       &
!                                  thsc_cellWallThickness,       &
                                  thsc_detectorLNwriteFormat,   &
                                  thsc_domainErrorMarginX,      &
                                  thsc_domainErrorMarginY,      &
                                  thsc_domainErrorMarginZ,      &
                                  thsc_domainTolerance,         &
                                  thsc_electronCharge,            &
                                  thsc_electronMass,              &
                                  thsc_globalMe,                &
                                  thsc_Joule2erg,               &
                                  thsc_infiniteTime,            &
                                  thsc_infiniteSpeed,           &
                                  thsc_kelvin2keV,              &
                                  thsc_largestPositiveInteger,  &
                                  thsc_largestPositiveReal,     &
!                                  thsc_3Din2DwedgeAngle,        &
!                                  thsc_3Din2DwedgeSlope,        &
                                  thsc_microns2cm,              &
                                  thsc_normalizedTolerance,     &
                                  thsc_notSetInteger,           &
                                  thsc_notSetReal,              &
                                  thsc_orthogonalTolerance,     &
                                  thsc_detectedRayDiagnostics, &
                                  thsc_computeSpectra,          &
                                  thsc_speedOfLight,            &
                                  thsc_unitRoundoff,            &
                                  thsc_xminDomain,              &
                                  thsc_xmaxDomain,              &
                                  thsc_yminDomain,              &
                                  thsc_ymaxDomain,              &
                                  thsc_zminDomain,              &
                                  thsc_zmaxDomain
  use ThomsonScattering_data,  ONLY : thsc_attenuate1,          &
                                  thsc_attenuateSlowdown1

  implicit none
   
#include "Flash.h"
#include "constants.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: fileUnit
  integer :: ut_getFreeFileUnit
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
  fileName = trim (thsc_baseName) // "ThomsonScatteringMainPrint.txt"

  open (fileUnit, file = fileName)
!
!
!   ...Print out the title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   THOMSON SCATTERING MAIN PRINTOUT"
  write (fileUnit,'(/)')
!
!
!     ...Print the main data.
!
!
  write (fileUnit,'(1x,a,es20.10)') "                  Speed of light (cm/s) = ",thsc_speedOfLight
  write (fileUnit,'(1x,a,es20.10)') "                   Mass of electron (g) = ",thsc_electronMass
  write (fileUnit,'(1x,a,es20.10)') " Abs. value of charge of electron (esu) = ",thsc_electronCharge
  write (fileUnit,'(1x,a,es20.10)') "                      Infinite time (s) = ",thsc_infiniteTime
  write (fileUnit,'(1x,a,es20.10)') "                  Infinite speed (cm/s) = ",thsc_infiniteSpeed
  write (fileUnit,'(1x,a,es20.10)') "        Unit roundoff (machine epsilon) = ",thsc_unitRoundoff
  write (fileUnit,'(1x,a,es20.10)') "            Largest positive real value = ",thsc_largestPositiveReal
  write (fileUnit,'(1x,a,i20)'    ) "         Largest positive integer value = ",thsc_largestPositiveInteger
  write (fileUnit,'(1x,a,i20)'    ) "                  Not set integer value = ",thsc_notSetInteger
  write (fileUnit,'(1x,a,es20.10)') "                     Not set real value = ",thsc_notSetReal
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmin = ",thsc_xminDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmax = ",thsc_xmaxDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymin = ",thsc_yminDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymax = ",thsc_ymaxDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmin = ",thsc_zminDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmax = ",thsc_zmaxDomain
  write (fileUnit,'(1x,a,es20.10)') "    Domain relative computational error = ",thsc_domainTolerance
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in x-coordinate = ",thsc_domainErrorMarginX
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in y-coordinate = ",thsc_domainErrorMarginY
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in z-coordinate = ",thsc_domainErrorMarginZ
!  write (fileUnit,'(1x,a,es20.10)') "                    Cell wall thickness = ",thsc_cellWallThickness
!  write (fileUnit,'(1x,a,es20.10)') "  Cell step tolerance (unit: cell edge) = ",thsc_cellStepTolerance
  write (fileUnit,'(1x,a,es20.10)') "             Bad tilting axis criterion = ",thsc_badTiltingAxis
  write (fileUnit,'(1x,a,es20.10)') "      Normalization tolerance criterion = ",thsc_normalizedTolerance
  write (fileUnit,'(1x,a,es20.10)') "         Orthogonal tolerance criterion = ",thsc_orthogonalTolerance
  write (fileUnit,'(1x,a,es20.10)') "      Energy conversion factor J -> erg = ",thsc_Joule2erg
  write (fileUnit,'(1x,a,es20.10)') " Temperature conversion factor K -> keV = ",thsc_kelvin2keV
  write (fileUnit,'(1x,a,es20.10)') " Length conversion factor microns -> cm = ",thsc_microns2cm
  write (fileUnit,'(1x,a,a)'      ) "  Simulation base name for output files = ",trim (thsc_baseName)
  write (fileUnit,'(1x,a,a)'      ) "  Format for data lines for detector(s) = ",thsc_detectorLNwriteFormat
!  write (fileUnit,'(1x,a,es20.10)') "         3D in 2D wedge angle (radians) = ",thsc_3Din2DwedgeAngle
!  write (fileUnit,'(1x,a,es20.10)') "     3D in 2D wedge slope (m in y = mx) = ",thsc_3Din2DwedgeSlope
  write (fileUnit,'(1x,a,L1)'     ) "         Diagnostics for detected rays = ",thsc_detectedRayDiagnostics
  write (fileUnit,'(1x,a,L1)'     ) "  Attenuate power on leg 1 of ray path = ",thsc_attenuate1
  write (fileUnit,'(1x,a,L1)'     ) "     Slowdown ray on leg 1 of ray path = ",thsc_attenuateSlowdown1
  write (fileUnit,'(1x,a,L1)'     ) "                       Compute Spectra = ",thsc_computeSpectra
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
end subroutine thsc_printMainData
