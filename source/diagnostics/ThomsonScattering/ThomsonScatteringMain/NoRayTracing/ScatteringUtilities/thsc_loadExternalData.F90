!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_loadExternalData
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
!!              1) real part of W function derivative (from ascii table)
!!              2) imag part of W function derivative (from ascii table)
!!
!! NOTES
!!
!!  none
!!
!!***

subroutine thsc_loadExternalData ()

  use ThomsonScattering_data,  ONLY : thsc_idWT, &
                                      thsc_rdWT

  implicit none
   
  integer :: fileUnit
  integer :: ut_getFreeFileUnit
!
!
!   ...Open the external data files and read the data.
!
!
  fileUnit = ut_getFreeFileUnit ()
  open (fileUnit, file = 'thsc_rdWTData')
  read (fileUnit,'(2001(es16.7))') thsc_rdWT (1:2001)
  close (fileUnit)

  fileUnit = ut_getFreeFileUnit ()
  open (fileUnit, file = 'thsc_idWTData')
  read (fileUnit,'(2001(es16.7))') thsc_idWT (1:2001)
  close (fileUnit)
!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_loadExternalData
