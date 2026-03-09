!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_setPEenergyRange
!!
!! NAME
!!
!!  xray_setPEenergyRange
!!
!! SYNOPSIS
!!
!!  call xray_setPEenergyRange ()
!!
!! DESCRIPTION
!!
!!  This routine sets the energy range (boundaries) for determining the photoelectric
!!  cross sections according to the F.Biggs and R.Lighthill report:
!!
!!       Analytical Approximations for X-Ray Cross Sections II
!!       Frank Biggs and Ruth Lighthill
!!       Weapons Effects Research Department
!!       Sandia Laboratories, December 1971
!!
!!  The data is NOT the updated data from the 1988 update of the report!
!!  This routine can only be called after all the necessary arrays have
!!  been allocated. It sets the energy ranges in three separate routines.
!!  Providing only one routine to set the entire energy ranges leads to
!!  exaggerated compilation times!
!!
!! ARGUMENTS
!!
!!***
subroutine xray_setPEenergyRange ()

  implicit none

  return
end subroutine xray_setPEenergyRange
