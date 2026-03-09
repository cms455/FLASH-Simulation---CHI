!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_printMainData
!!
!! NAME
!!
!!  pem_printMainData
!!
!! SYNOPSIS
!!
!!  call pem_printMainData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints the main data of the proton emission unit after initialization.
!!  The information is written out to a file named <basenm>ProtonEmissionMainPrint.txt, where
!!  <basenm> is the runtime parameter for output file names.
!!
!!***

subroutine pem_printMainData ()

  use ProtonEmission_data,  ONLY : pem_badTiltingAxis,              &
                                   pem_baseName,                    &
                                   pem_cellStepTolerance,           &
                                   pem_cellWallThickness,           &
                                   pem_detectorLNwriteFormat,       &
                                   pem_domainErrorMarginX,          &
                                   pem_domainErrorMarginY,          &
                                   pem_domainErrorMarginZ,          &
                                   pem_domainTolerance,             &
                                   pem_domainXmax,                  &
                                   pem_domainXmin,                  &
                                   pem_domainYmax,                  &
                                   pem_domainYmin,                  &
                                   pem_domainZmax,                  &
                                   pem_domainZmin,                  &
                                   pem_emissionAmplificationFactor, &
                                   pem_emissionConeCenterX,         &
                                   pem_emissionConeCenterY,         &
                                   pem_emissionConeCenterZ,         &
                                   pem_emissionConeHalfApexAngle,   &
                                   pem_emissionConeSphereFraction,  &
                                   pem_globalMe,                    &
                                   pem_globalNumProcs,              &
                                   pem_infiniteTime,                &
                                   pem_infiniteSpeed,               &
                                   pem_Joule2erg,                   &
                                   pem_Kelvin2keV,                  &
                                   pem_largestPositiveInteger,      &
                                   pem_largestPositiveReal,         &
                                   pem_maxProtonCount,              &
                                   pem_microns2cm,                  &
                                   pem_normalizedTolerance,         &
                                   pem_notSetInteger,               &
                                   pem_notSetReal,                  &
                                   pem_numberOfDetectors,           &
                                   pem_numberOfEmissionBoxes,       &
                                   pem_orthogonalTolerance,         &
                                   pem_protonCharge,                &
                                   pem_protonChargePerMass,         &
                                   pem_protonMass,                  &
                                   pem_speedOfLight,                &
                                   pem_unitRoundoff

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
  if (pem_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (pem_baseName) // "ProtonEmissionMainPrint.txt"

  open (fileUnit, file = fileName)
!
!
!   ...Print out the title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   PROTON EMISSION MAIN PRINTOUT"
  write (fileUnit,'(/)')
!
!
!     ...Print the main data.
!
!
  write (fileUnit,'(1x,a,es20.10)') "                  Speed of light (cm/s) = ",pem_speedOfLight
  write (fileUnit,'(1x,a,es20.10)') "                     Mass of proton (g) = ",pem_protonMass
  write (fileUnit,'(1x,a,es20.10)') "                 Charge of proton (esu) = ",pem_protonCharge
  write (fileUnit,'(1x,a,es20.10)') "      Charge per mass of proton (esu/g) = ",pem_protonChargePerMass
  write (fileUnit,'(1x,a,es20.10)') "                      Infinite time (s) = ",pem_infiniteTime
  write (fileUnit,'(1x,a,es20.10)') "                  Infinite speed (cm/s) = ",pem_infiniteSpeed
  write (fileUnit,'(1x,a,es20.10)') "        Unit roundoff (machine epsilon) = ",pem_unitRoundoff
  write (fileUnit,'(1x,a,es20.10)') "            Largest positive real value = ",pem_largestPositiveReal
  write (fileUnit,'(1x,a,i20)'    ) "         Largest positive integer value = ",pem_largestPositiveInteger
  write (fileUnit,'(1x,a,i20)'    ) "                  Not set integer value = ",pem_notSetInteger
  write (fileUnit,'(1x,a,i20)'    ) "                   Number of processors = ",pem_globalNumProcs
  write (fileUnit,'(1x,a,i20)'    ) "    Maximum proton dimension for domain = ",pem_maxProtonCount
  write (fileUnit,'(1x,a,i20)'    ) "               Number of detectors used = ",pem_numberOfDetectors
  write (fileUnit,'(1x,a,i20)'    ) "          Number of emission boxes used = ",pem_numberOfEmissionBoxes
  write (fileUnit,'(1x,a,es20.10)') "                     Not set real value = ",pem_notSetReal
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmin = ",pem_domainXmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmax = ",pem_domainXmax
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymin = ",pem_domainYmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymax = ",pem_domainYmax
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmin = ",pem_domainZmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmax = ",pem_domainZmax
  write (fileUnit,'(1x,a,es20.10)') "    Domain relative computational error = ",pem_domainTolerance
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in x-coordinate = ",pem_domainErrorMarginX
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in y-coordinate = ",pem_domainErrorMarginY
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in z-coordinate = ",pem_domainErrorMarginZ
  write (fileUnit,'(1x,a,es20.10)') "                    Cell wall thickness = ",pem_cellWallThickness
  write (fileUnit,'(1x,a,es20.10)') "  Cell step tolerance (unit: cell edge) = ",pem_cellStepTolerance
  write (fileUnit,'(1x,a,es20.10)') "             Bad tilting axis criterion = ",pem_badTiltingAxis
  write (fileUnit,'(1x,a,es20.10)') "      Normalization tolerance criterion = ",pem_normalizedTolerance
  write (fileUnit,'(1x,a,es20.10)') "         Orthogonal tolerance criterion = ",pem_orthogonalTolerance
  write (fileUnit,'(1x,a,es20.10)') "     Emission cone amplification factor = ",pem_emissionAmplificationFactor
  write (fileUnit,'(1x,a,es20.10)') "      Emission cone center x-coordinate = ",pem_emissionConeCenterX
  write (fileUnit,'(1x,a,es20.10)') "      Emission cone center y-coordinate = ",pem_emissionConeCenterY
  write (fileUnit,'(1x,a,es20.10)') "      Emission cone center z-coordinate = ",pem_emissionConeCenterZ
  write (fileUnit,'(1x,a,es20.10)') "     Emission cone 1/2 apex angle (deg) = ",pem_emissionConeHalfApexAngle
  write (fileUnit,'(1x,a,es20.10)') "   Emission cone/sphere volume fraction = ",pem_emissionConeSphereFraction
  write (fileUnit,'(1x,a,es20.10)') "      Energy conversion factor J -> erg = ",pem_Joule2erg
  write (fileUnit,'(1x,a,es20.10)') " Temperature conversion factor K -> keV = ",pem_Kelvin2keV
  write (fileUnit,'(1x,a,es20.10)') " Length conversion factor microns -> cm = ",pem_microns2cm
  write (fileUnit,'(1x,a,a)'      ) "  Simulation base name for output files = ",trim (pem_baseName)
  write (fileUnit,'(1x,a,a)'      ) "  Format for data lines for detector(s) = ",pem_detectorLNwriteFormat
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
end subroutine pem_printMainData
