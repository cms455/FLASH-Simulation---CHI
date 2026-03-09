!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_loadExternalData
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

  use ThomsonScattering_data,  ONLY : thsc_dZfunctionTableImag, &
                                      thsc_dZfunctionTableReal

  implicit none
   
  integer :: fileUnit
  integer :: ut_getFreeFileUnit
!
!
!   ...Open the external data files and read the data. Include the 'recl'
!      directive in the open file statement, as on some compilers the
!      default record length (in characters) is very low and the code will
!      abort.
!
!
  fileUnit = ut_getFreeFileUnit ()
  open  (fileUnit, file = 'thsc_dZFunctionDataReal', recl = 32020)
  read  (fileUnit,'(2001(es16.7))') thsc_dZfunctionTableReal (1:2001)
  close (fileUnit)

  fileUnit = ut_getFreeFileUnit ()
  open  (fileUnit, file = 'thsc_dZFunctionDataImag', recl = 32020)
  read  (fileUnit,'(2001(es16.7))') thsc_dZfunctionTableImag (1:2001)
  close (fileUnit)
!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_loadExternalData
