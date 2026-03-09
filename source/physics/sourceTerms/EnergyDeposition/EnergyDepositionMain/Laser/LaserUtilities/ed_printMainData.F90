!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserUtilities/ed_printMainData
!!
!! NAME
!!
!!  ed_printMainData
!!
!! SYNOPSIS
!!
!!  call ed_printMainData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints the main data of the laser unit after initialization.
!!  The information is written out to a file named <basenm>LaserMainDataPrint.txt, where
!!  <basenm> is the runtime parameter for output file names.
!!
!!***

subroutine ed_printMainData ()

  use EnergyDeposition_data,  ONLY : ed_adjustBeamsTargetIntensity,  &
                                     ed_Avogadro,                    &
                                     ed_badTorsionAxis,              &
                                     ed_baseName,                    &
                                     ed_Boltzmann,                   &
                                     ed_cellStepTolerance,           &
                                     ed_cellTimeEnergyDeposition,    &
                                     ed_cellWallThickness,           &
                                     ed_cellWallThicknessX,          &
                                     ed_cellWallThicknessY,          &
                                     ed_cellWallThicknessZ,          &
                                     ed_cellWallThicknessFactor,     &
                                     ed_computeGradNeleR,            &
                                     ed_computeGradNeleP,            &
                                     ed_computeGradNeleT,            &
                                     ed_computeGradNeleX,            &
                                     ed_computeGradNeleY,            &
                                     ed_computeGradNeleZ,            &
                                     ed_cubicInterpolationZeroDerv,  &
                                     ed_domainErrorMarginX,          &
                                     ed_domainErrorMarginY,          &
                                     ed_domainErrorMarginZ,          &
                                     ed_domainTolerance,             &
                                     ed_electronCharge,              &
                                     ed_electronMass,                &
                                     ed_energyProfileFileName,       &
                                     ed_enforcePositiveNele,         &
                                     ed_enforcePositiveTele,         &
                                     ed_globalMe,                    &
                                     ed_gradOrder,                   &
                                     ed_Joule2erg,                   &
                                     ed_infinitePower,               &
                                     ed_infiniteTime,                &
                                     ed_infiniteSpeed
  use EnergyDeposition_data,  ONLY : ed_largestPositiveInteger,      &
                                     ed_largestPositiveReal,         &
                                     ed_laser3Din2D,                 &
                                     ed_laser3Din2DwedgeAngle,       &
                                     ed_laser3Din2DwedgeSlope,       &
                                     ed_laserIOMaxNumberOfPositions, &
                                     ed_laserIOMaxNumberOfRays,      &
                                     ed_maxRayCount,                 &
                                     ed_microns2cm,                  &
                                     ed_normalizedTolerance,         &
                                     ed_notSetInteger,               &
                                     ed_notSetReal,                  &
                                     ed_numberOfBeams,               &
                                     ed_numberOfPulses,              &
                                     ed_orthogonalTolerance,         &
                                     ed_powerStepTolerance,          &
                                     ed_rayZeroPower,                &
                                     ed_speedOfLight,                &
                                     ed_unitRoundoff,                &
                                     ed_useLaserIO,                  &
                                     ed_xminDomain,                  &
                                     ed_xmaxDomain,                  &
                                     ed_yminDomain,                  &
                                     ed_ymaxDomain,                  &
                                     ed_zminDomain,                  &
                                     ed_zmaxDomain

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
  if (ed_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (ed_baseName) // "LaserMainDataPrint.txt"

  open (fileUnit, file = fileName)
!
!
!   ...Print out the title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   LASER MAIN PRINTOUT"
  write (fileUnit,'(/)')
!
!
!     ...Print the main data.
!
!
  write (fileUnit,'(1x,a,a)'      ) "  Simulation base name for output files = ",trim (ed_baseName)
  write (fileUnit,'(1x,a,a)'      ) "               Energy profile file name = ",trim (ed_energyProfileFileName)
  write (fileUnit,'(1x,a,i20)'    ) "         Largest positive integer value = ",ed_largestPositiveInteger
  write (fileUnit,'(1x,a,i20)'    ) "                  Not set integer value = ",ed_notSetInteger
  write (fileUnit,'(1x,a,i20)'    ) "         Highest Nele / Tele grad order = ",ed_gradOrder
  write (fileUnit,'(1x,a,i20)'    ) " Max positions to store for each IO ray = ",ed_laserIOMaxNumberOfPositions
  write (fileUnit,'(1x,a,i20)'    ) "   Max # IO rays to write per processor = ",ed_laserIOMaxNumberOfRays
  write (fileUnit,'(1x,a,i20)'    ) "            Max # of rays per processor = ",ed_maxRayCount
  write (fileUnit,'(1x,a,i20)'    ) "       Number of laser beams to be used = ",ed_numberOfBeams
  write (fileUnit,'(1x,a,i20)'    ) "  Number of different pulses to be used = ",ed_numberOfPulses
  write (fileUnit,'(1x,a,es20.10)') "                      Avogadro constant = ",ed_Avogadro
  write (fileUnit,'(1x,a,es20.10)') "    Boltzmann constant (g cm^2 / s^2 K) = ",ed_Boltzmann
  write (fileUnit,'(1x,a,es20.10)') "                  Speed of light (cm/s) = ",ed_speedOfLight
  write (fileUnit,'(1x,a,es20.10)') "                   Mass of electron (g) = ",ed_electronMass
  write (fileUnit,'(1x,a,es20.10)') "               Charge of electron (esu) = ",ed_electronCharge
  write (fileUnit,'(1x,a,es20.10)') "                      Infinite time (s) = ",ed_infiniteTime
  write (fileUnit,'(1x,a,es20.10)') "                  Infinite speed (cm/s) = ",ed_infiniteSpeed
  write (fileUnit,'(1x,a,es20.10)') "                 Infinite power (erg/s) = ",ed_infinitePower
  write (fileUnit,'(1x,a,es20.10)') "        Unit roundoff (machine epsilon) = ",ed_unitRoundoff
  write (fileUnit,'(1x,a,es20.10)') "            Largest positive real value = ",ed_largestPositiveReal
  write (fileUnit,'(1x,a,es20.10)') "                     Not set real value = ",ed_notSetReal
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmin = ",ed_xminDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmax = ",ed_xmaxDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymin = ",ed_yminDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymax = ",ed_ymaxDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmin = ",ed_zminDomain
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmax = ",ed_zmaxDomain
  write (fileUnit,'(1x,a,es20.10)') "    Domain relative computational error = ",ed_domainTolerance
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in x-coordinate = ",ed_domainErrorMarginX
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in y-coordinate = ",ed_domainErrorMarginY
  write (fileUnit,'(1x,a,es20.10)') "    Domain error margin in z-coordinate = ",ed_domainErrorMarginZ
  write (fileUnit,'(1x,a,es20.10)') "                    Cell wall thickness = ",ed_cellWallThickness
  write (fileUnit,'(1x,a,es20.10)') " Cell wall thickness along x-coordinate = ",ed_cellWallThicknessX
  write (fileUnit,'(1x,a,es20.10)') " Cell wall thickness along y-coordinate = ",ed_cellWallThicknessY
  write (fileUnit,'(1x,a,es20.10)') " Cell wall thickness along z-coordinate = ",ed_cellWallThicknessZ
  write (fileUnit,'(1x,a,es20.10)') "             Cell wall thickness factor = ",ed_cellWallThicknessFactor
  write (fileUnit,'(1x,a,es20.10)') "  Cell step tolerance (unit: cell edge) = ",ed_cellStepTolerance
  write (fileUnit,'(1x,a,es20.10)') "             Bad torsion axis criterion = ",ed_badTorsionAxis
  write (fileUnit,'(1x,a,es20.10)') "      Normalization tolerance criterion = ",ed_normalizedTolerance
  write (fileUnit,'(1x,a,es20.10)') "         Orthogonal tolerance criterion = ",ed_orthogonalTolerance
  write (fileUnit,'(1x,a,es20.10)') "      Energy conversion factor J -> erg = ",ed_Joule2erg
  write (fileUnit,'(1x,a,es20.10)') " Length conversion factor microns -> cm = ",ed_microns2cm
  write (fileUnit,'(1x,a,es20.10)') "     Ray power is zero if below (erg/s) = ",ed_rayZeroPower
  write (fileUnit,'(1x,a,es20.10)') "   Laser 3D in 2D wedge angle (radians) = ",ed_laser3Din2DwedgeAngle
  write (fileUnit,'(1x,a,es20.10)') " Laser 3D in 2D wedge slope (in y = mx) = ",ed_laser3Din2DwedgeSlope
  write (fileUnit,'(1x,a,es20.10)') "     Max ray path step power frac error = ",ed_powerStepTolerance
  write (fileUnit,'(1x,a,L1)'     ) "   Adjust 1D/2D beams target intensity? = ",ed_adjustBeamsTargetIntensity
  write (fileUnit,'(1x,a,L1)'     ) "     Time based cell energy deposition? = ",ed_cellTimeEnergyDeposition
  write (fileUnit,'(1x,a,L1)'     ) "  Compute curvilinear radial grad Nele? = ",ed_computeGradNeleR
  write (fileUnit,'(1x,a,L1)'     ) "  Compute curvilinear   phi  grad Nele? = ",ed_computeGradNeleP
  write (fileUnit,'(1x,a,L1)'     ) "  Compute curvilinear  theta grad Nele? = ",ed_computeGradNeleT
  write (fileUnit,'(1x,a,L1)'     ) "         Compute cartesian x grad Nele? = ",ed_computeGradNeleX
  write (fileUnit,'(1x,a,L1)'     ) "         Compute cartesian y grad Nele? = ",ed_computeGradNeleY
  write (fileUnit,'(1x,a,L1)'     ) "         Compute cartesian z grad Nele? = ",ed_computeGradNeleZ
  write (fileUnit,'(1x,a,L1)'     ) "  Cubic interpolation vertex dervs = 0? = ",ed_cubicInterpolationZeroDerv
  write (fileUnit,'(1x,a,L1)'     ) "     Enforce Nele gradient always >= 0? = ",ed_enforcePositiveNele
  write (fileUnit,'(1x,a,L1)'     ) "     Enforce Tele gradient always >= 0? = ",ed_enforcePositiveTele
  write (fileUnit,'(1x,a,L1)'     ) "   Do 3D in 2D cylindrical ray tracing? = ",ed_laser3Din2D
  write (fileUnit,'(1x,a,L1)'     ) "                 Is laser IO activated? = ",ed_useLaserIO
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
end subroutine ed_printMainData
