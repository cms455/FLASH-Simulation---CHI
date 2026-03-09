!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_setPEcoeffsAij4
!!
!! NAME
!!
!!  xray_setPEcoeffsAij4
!!
!! SYNOPSIS
!!
!!  call xray_setPEcoeffsAij4 ()
!!
!! DESCRIPTION
!!
!!  This routine sets the A(i,j,4) expansion coefficients for determining the
!!  photoelectric cross sections according to the F.Biggs and R.Lighthill report:
!!
!!       Analytical Approximations for X-Ray Cross Sections II
!!       Frank Biggs and Ruth Lighthill
!!       Weapons Effects Research Department
!!       Sandia Laboratories, December 1971
!!
!!  The data is NOT the updated data from the 1988 update of the report!
!!  This routine can only be called after all the necessary arrays have
!!  been allocated. It sets the coefficients in three separate routines.
!!  Providing only one routine to set the entire coefficients leads to
!!  exaggerated compilation times!
!!
!! ARGUMENTS
!!
!!***
subroutine xray_setPEcoeffsAij4 ()

  use xray_interface,  ONLY : xray_setPEcoeffsAij4atomsZ43,  &
                              xray_setPEcoeffsAij4atomsZ73,  &
                              xray_setPEcoeffsAij4atomsZ100

  implicit none
!
!
!   ...Set the coefficient array in three portions.
!
!
  call xray_setPEcoeffsAij4atomsZ43  ()      ! sets coefficients for atoms:  1 =< Z =< 43
  call xray_setPEcoeffsAij4atomsZ73  ()      ! sets coefficients for atoms: 44 =< Z =< 73
  call xray_setPEcoeffsAij4atomsZ100 ()      ! sets coefficients for atoms: 74 =< Z =< 100
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setPEcoeffsAij4
