!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_setupRays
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

  implicit none

  return
end subroutine thsc_setupRays
