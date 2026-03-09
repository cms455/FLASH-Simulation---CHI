!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_setDetectorFileNames
!!
!! NAME
!!
!!  thsc_setDetectorFileNames
!!
!! SYNOPSIS
!!
!!  call thsc_setDetectorFileNames ()
!!
!! DESCRIPTION
!!
!!  Sets the detector file names for further use during a Thomson scattering event. The
!!  names of the detector files are as follows:
!!
!!              <basenm> ThscDetectorFile <detectorID>
!!
!!  where <basenm> is the simulation base name and <detectorID> contains the detector number.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!  1) As many detector file names are established as there were number of detectors
!!     specified. The detector number range is currently limited to 01-99. If more
!!     detectors were specified, the routine aborts.
!!
!!  2) Although only the master processor will ever need these names, all processors
!!     get a copy of the detector names.
!!
!!***

subroutine thsc_setDetectorFileNames ()

  implicit none

  return
end subroutine thsc_setDetectorFileNames
