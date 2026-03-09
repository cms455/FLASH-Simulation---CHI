!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printMainData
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
!!  Utility routine, which prints the main data of the Thomson scattering unit after initialization.
!!  The information is written out to a file named <basenm>ThscMainPrint.txt, where <basenm> is the
!!  runtime parameter for output file names.
!!
!!***

subroutine thsc_printMainData ()

  use ThomsonScattering_data,  ONLY : thsc_atomicMassUnit,           &
                                      thsc_Avogadro,                 &
                                      thsc_badTorsionAxis,           &
                                      thsc_baseName,                 &
                                      thsc_Boltzmann,                &
                                      thsc_cellWallThickness,        &
                                      thsc_degrees2rad,              &
                                      thsc_domainXmax,               &
                                      thsc_domainXmin,               &
                                      thsc_domainYmax,               &
                                      thsc_domainYmin,               &
                                      thsc_domainZmax,               &
                                      thsc_domainZmin,               &
                                      thsc_electronCharge,           &
                                      thsc_electronMass,             &
                                      thsc_electronRadius,           &
                                      thsc_globalMe,                 &
                                      thsc_Joule2erg,                &
                                      thsc_microns2cm,               &
                                      thsc_normalizedTolerance,      &
                                      thsc_orthogonalTolerance,      &
                                      thsc_plasmaFrequencyFactor,    &
                                      thsc_protonMass,               &
                                      thsc_speedOfLight,             &
                                      thsc_unitRoundoff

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
  fileName = trim (thsc_baseName) // "ThscMainPrint.txt"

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
  write (fileUnit,'(1x,a,a)'      ) "  Simulation base name for output files = ",trim (thsc_baseName)
  write (fileUnit,'(1x,a,es20.10)') "                    Avogadro's constant = ",thsc_Avogadro
  write (fileUnit,'(1x,a,es20.10)') "  Boltzmann's constant (g cm^2 / s^2 K) = ",thsc_Boltzmann
  write (fileUnit,'(1x,a,es20.10)') "    Plasma frequency factor sqrt(4pi)*e = ",thsc_plasmaFrequencyFactor
  write (fileUnit,'(1x,a,es20.10)') "                    Cell wall thickness = ",thsc_cellWallThickness
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmin = ",thsc_domainXmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmax = ",thsc_domainXmax
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymin = ",thsc_domainYmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymax = ",thsc_domainYmax
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmin = ",thsc_domainZmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmax = ",thsc_domainZmax
  write (fileUnit,'(1x,a,es20.10)') "             Bad torsion axis criterion = ",thsc_badTorsionAxis
  write (fileUnit,'(1x,a,es20.10)') "      Normalization tolerance criterion = ",thsc_normalizedTolerance
  write (fileUnit,'(1x,a,es20.10)') "         Orthogonal tolerance criterion = ",thsc_orthogonalTolerance
  write (fileUnit,'(1x,a,es20.10)') "   Angular conversion factor deg -> rad = ",thsc_degrees2rad
  write (fileUnit,'(1x,a,es20.10)') "      Energy conversion factor J -> erg = ",thsc_Joule2erg
  write (fileUnit,'(1x,a,es20.10)') " Length conversion factor microns -> cm = ",thsc_microns2cm
  write (fileUnit,'(1x,a,es20.10)') "                  Speed of light (cm/s) = ",thsc_speedOfLight
  write (fileUnit,'(1x,a,es20.10)') "                      Electron mass (g) = ",thsc_electronMass
  write (fileUnit,'(1x,a,es20.10)') "                  Electron charge (esu) = ",thsc_electronCharge
  write (fileUnit,'(1x,a,es20.10)') "         Electron classical radius (cm) = ",thsc_electronRadius
  write (fileUnit,'(1x,a,es20.10)') "                        Proton mass (g) = ",thsc_protonMass
  write (fileUnit,'(1x,a,es20.10)') "               Atomic mass unit AMU (g) = ",thsc_atomicMassUnit
  write (fileUnit,'(1x,a,es20.10)') "        Unit roundoff (machine epsilon) = ",thsc_unitRoundoff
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
