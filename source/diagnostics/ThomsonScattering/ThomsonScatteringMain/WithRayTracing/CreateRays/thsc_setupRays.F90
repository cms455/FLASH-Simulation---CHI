!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/CreateRays/thsc_setupRays
!!
!! NAME
!!
!!  thsc_setupRays
!!
!! SYNOPSIS
!!
!!  call thsc_setupRays ()
!!
!! DESCRIPTION
!!
!!  Sets up the rays array(s). This simply means to allocate the needed rays array(s).
!!  Since the rays will be created afresh at each time step, there is no point in
!!  initializing the rays array(s) at this stage. Initialization of the rays is done
!!  right before they are going to be created.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine thsc_setupRays ()

  use ThomsonScattering_data,   ONLY : thsc_maxRayCount, &
                                       thsc_rays

  implicit none

#include "ThomsonScattering.h"
!
!
!     ...Allocate the main rays array.
!
!
  allocate (thsc_rays (1:TRAY_ATTRCOUNT, 1:thsc_maxRayCount))
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupRays
