!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_monitorIRstatistics
!!
!! NAME
!!
!!  thsc_monitorIRstatistics
!!
!! SYNOPSIS
!!
!!  call thsc_monitorIRstatistics (integer, intent (in) :: laserBeam, 
!!                                 integer, intent (in) :: detector)
!!
!! DESCRIPTION
!!
!!  Records some interaction region statistics for a specific laser/detector pair to the
!!  monitor file. Currently, the following is calculated globally and recorded:
!!
!!          1) Total number of interaction region (IR) cells found
!!          2) Total number of laser (I) rays found
!!          3) Total number of detector (S) rays found
!!          4) Largest IR cell array size needed
!!          5) Largest I ray array size needed
!!          6) Largest S ray array size needed
!!
!! ARGUMENTS
!!
!!  laserBeam : the laser beam ID
!!  detector  : the detector ID
!!
!!***

subroutine thsc_monitorIRstatistics (laserBeam, detector)

  implicit none

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector

  return
end subroutine thsc_monitorIRstatistics
