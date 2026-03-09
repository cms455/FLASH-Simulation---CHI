!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_openDetectorFiles
!!
!! NAME
!!
!!  xray_openDetectorFiles
!!
!! SYNOPSIS
!!
!!  call xray_openDetectorFiles (real, intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Opens the detector files for recording screen X-rays for active X-ray detectors only.
!!  To each detector there corresponds one file, characterized by the detector number and
!!  the current simulation time. Only the master processor opens the detector files. The
!!  names of the detector files is as follows:
!!
!!              <basenm> XrayDetectorFile <detectorID> _ <timeSimulation>
!!
!!  where <basenm> is the simulation base name, <detectorID> contains the detector number
!!  and <timeSimulation> is the current simulation time.
!!
!! ARGUMENTS
!!
!!  timeSimulation  : current simulation time
!!
!! NOTES
!!          
!!  1) Only detector files are opened for active detectors. The detector number range is
!!     currently limited to 01-99. If this routine is called, then there is at least one
!!     active X-ray detector.
!!
!!  2) A runtime parameter exists which enables suppression of the _<timeSimulation> part
!!     of the detector file names.
!!
!!***

subroutine xray_openDetectorFiles (timeSimulation)

  implicit none

  real, intent (in) :: timeSimulation

  return
end subroutine xray_openDetectorFiles
