!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_loadExternalData
!!
!! NAME
!!
!!  thsc_loadExternalData
!!
!! SYNOPSIS
!!
!!  call thsc_loadExternalData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which loads external data into the local data module. The external data
!!  resides in ascii or binary tables. Currently the following data is loaded:
!!
!!              1) real part of Z function derivative (from ascii table)
!!              2) imag part of Z function derivative (from ascii table)
!!
!! NOTES
!!
!!  none
!!
!!***

subroutine thsc_loadExternalData ()

  implicit none
   
  return
end subroutine thsc_loadExternalData
