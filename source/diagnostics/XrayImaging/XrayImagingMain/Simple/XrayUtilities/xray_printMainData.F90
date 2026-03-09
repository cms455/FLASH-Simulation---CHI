!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_printMainData
!!
!! NAME
!!
!!  xray_printMainData
!!
!! SYNOPSIS
!!
!!  call xray_printMainData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints the main data of the X-ray imaging unit after initialization.
!!  The information is written out to a file named <basenm>XrayImagingMainPrint.txt, where
!!  <basenm> is the runtime parameter for output file names.
!!
!!***

subroutine xray_printMainData ()

  use XrayImaging_data,  ONLY : xray_badTiltingAxis,           &
                                xray_baseName,                 &
                                xray_cellWallThickness,        &
                                xray_detectorLNwriteFormat,    &
                                xray_domainXmax,               &
                                xray_domainXmin,               &
                                xray_domainYmax,               &
                                xray_domainYmin,               &
                                xray_domainZmax,               &
                                xray_domainZmin,               &
                                xray_globalMe,                 &
                                xray_Joule2erg,                &
                                xray_largestPositiveInteger,   &
                                xray_largestPositiveReal,      &
                                xray_maxAttenuation,           &
                                xray_microns2cm,               &
                                xray_normalizedTolerance,      &
                                xray_notSetInteger,            &
                                xray_notSetReal,               &
                                xray_orthogonalTolerance,      &
                                xray_unitRoundoff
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
  if (xray_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (xray_baseName) // "XrayImagingMainPrint.txt"

  open (fileUnit, file = fileName)
!
!
!   ...Print out the title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   X-RAY IMAGING MAIN PRINTOUT"
  write (fileUnit,'(/)')
!
!
!     ...Print the main data.
!
!
  write (fileUnit,'(1x,a,a)'      ) "  Simulation base name for output files = ",trim (xray_baseName)
  write (fileUnit,'(1x,a,a)'      ) "  Format for data lines for detector(s) = ",xray_detectorLNwriteFormat
  write (fileUnit,'(1x,a,i20)'    ) "         Largest positive integer value = ",xray_largestPositiveInteger
  write (fileUnit,'(1x,a,i20)'    ) "                  Not set integer value = ",xray_notSetInteger
  write (fileUnit,'(1x,a,es20.10)') "                     Not set real value = ",xray_notSetReal
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmin = ",xray_domainXmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain xmax = ",xray_domainXmax
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymin = ",xray_domainYmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain ymax = ",xray_domainYmax
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmin = ",xray_domainZmin
  write (fileUnit,'(1x,a,es20.10)') "                            Domain zmax = ",xray_domainZmax
  write (fileUnit,'(1x,a,es20.10)') "                    Cell wall thickness = ",xray_cellWallThickness
  write (fileUnit,'(1x,a,es20.10)') "             Bad tilting axis criterion = ",xray_badTiltingAxis
  write (fileUnit,'(1x,a,es20.10)') "      Normalization tolerance criterion = ",xray_normalizedTolerance
  write (fileUnit,'(1x,a,es20.10)') "         Orthogonal tolerance criterion = ",xray_orthogonalTolerance
  write (fileUnit,'(1x,a,es20.10)') "      Energy conversion factor J -> erg = ",xray_Joule2erg
  write (fileUnit,'(1x,a,es20.10)') " Length conversion factor microns -> cm = ",xray_microns2cm
  write (fileUnit,'(1x,a,es20.10)') "        Unit roundoff (machine epsilon) = ",xray_unitRoundoff
  write (fileUnit,'(1x,a,es20.10)') "            Largest positive real value = ",xray_largestPositiveReal
  write (fileUnit,'(1x,a,es20.10)') "    Maximum +ve exponential attenuation = ",xray_maxAttenuation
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
end subroutine xray_printMainData
