!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_setPEarrayJmax
!!
!! NAME
!!
!!  xray_setPEarrayJmax
!!
!! SYNOPSIS
!!
!!  call xray_setPEarrayJmax ()
!!
!! DESCRIPTION
!!
!!  This routine sets the Jmax array for determining the photoelectric
!!  cross sections according to the F.Biggs and R.Lighthill report:
!!
!!       Analytical Approximations for X-Ray Cross Sections III
!!       Frank Biggs and Ruth Lighthill
!!       Weapons Effects Research Department
!!       Sandia Laboratories, December 1988
!!
!!  This routine can only be called after all the necessary arrays have
!!  been allocated.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  none 
!!
!!***
subroutine xray_setPEarrayJmax ()

  use xray_BiggsLighthillData,  ONLY : xray_Jmax
  use Driver_interface,         ONLY : Driver_abortFlash

  implicit none

  logical :: arrayExists
  logical :: goodShape
!
!
!   ...Check allocation and dimensions of the j-index delimiter array.
!
!
  arrayExists = allocated (xray_Jmax)

  if (.not.arrayExists) then
       call Driver_abortFlash ('[xray_setPEarrayJmax] ERROR: array xray_Jmax not allocated')
  end if

  goodShape = size (xray_Jmax) == 100

  if (.not.goodShape) then
       call Driver_abortFlash ('[xray_setPEarrayJmax] ERROR: array xray_Jmax has bad shape')
  end if
!
!
!   ...Set the j-index delimiter array
!
!
  xray_Jmax (  1) = 8
  xray_Jmax (  2) = 8
  xray_Jmax (  3) = 7
  xray_Jmax (  4) = 7
  xray_Jmax (  5) = 7
  xray_Jmax (  6) = 8
  xray_Jmax (  7) = 8
  xray_Jmax (  8) = 7
  xray_Jmax (  9) = 7
  xray_Jmax ( 10) = 9

  xray_Jmax ( 11) = 7
  xray_Jmax ( 12) = 7
  xray_Jmax ( 13) = 8
  xray_Jmax ( 14) = 7
  xray_Jmax ( 15) = 7
  xray_Jmax ( 16) = 7
  xray_Jmax ( 17) = 7
  xray_Jmax ( 18) = 7
  xray_Jmax ( 19) = 7
  xray_Jmax ( 20) = 7

  xray_Jmax ( 21) = 6
  xray_Jmax ( 22) = 6
  xray_Jmax ( 23) = 7
  xray_Jmax ( 24) = 6
  xray_Jmax ( 25) = 6
  xray_Jmax ( 26) = 7
  xray_Jmax ( 27) = 7
  xray_Jmax ( 28) = 8
  xray_Jmax ( 29) = 7
  xray_Jmax ( 30) = 9

  xray_Jmax ( 31) = 9
  xray_Jmax ( 32) = 9
  xray_Jmax ( 33) = 9
  xray_Jmax ( 34) = 9
  xray_Jmax ( 35) = 10
  xray_Jmax ( 36) = 10
  xray_Jmax ( 37) = 10
  xray_Jmax ( 38) = 10
  xray_Jmax ( 39) = 10
  xray_Jmax ( 40) = 9

  xray_Jmax ( 41) = 10
  xray_Jmax ( 42) = 10
  xray_Jmax ( 43) = 10
  xray_Jmax ( 44) = 10
  xray_Jmax ( 45) = 10
  xray_Jmax ( 46) = 10
  xray_Jmax ( 47) = 10
  xray_Jmax ( 48) = 11
  xray_Jmax ( 49) = 11
  xray_Jmax ( 50) = 11

  xray_Jmax ( 51) = 11
  xray_Jmax ( 52) = 11
  xray_Jmax ( 53) = 12
  xray_Jmax ( 54) = 12
  xray_Jmax ( 55) = 11
  xray_Jmax ( 56) = 11
  xray_Jmax ( 57) = 12
  xray_Jmax ( 58) = 13
  xray_Jmax ( 59) = 13
  xray_Jmax ( 60) = 12

  xray_Jmax ( 61) = 13
  xray_Jmax ( 62) = 11
  xray_Jmax ( 63) = 13
  xray_Jmax ( 64) = 12
  xray_Jmax ( 65) = 12
  xray_Jmax ( 66) = 12
  xray_Jmax ( 67) = 12
  xray_Jmax ( 68) = 12
  xray_Jmax ( 69) = 10
  xray_Jmax ( 70) = 10

  xray_Jmax ( 71) = 10
  xray_Jmax ( 72) = 10
  xray_Jmax ( 73) = 11
  xray_Jmax ( 74) = 11
  xray_Jmax ( 75) = 10
  xray_Jmax ( 76) = 10
  xray_Jmax ( 77) = 10
  xray_Jmax ( 78) = 11
  xray_Jmax ( 79) = 10
  xray_Jmax ( 80) = 10

  xray_Jmax ( 81) = 11
  xray_Jmax ( 82) = 11
  xray_Jmax ( 83) = 13
  xray_Jmax ( 84) = 11
  xray_Jmax ( 85) = 11
  xray_Jmax ( 86) = 11
  xray_Jmax ( 87) = 11
  xray_Jmax ( 88) = 11
  xray_Jmax ( 89) = 11
  xray_Jmax ( 90) = 10

  xray_Jmax ( 91) = 10
  xray_Jmax ( 92) = 11
  xray_Jmax ( 93) = 10
  xray_Jmax ( 94) = 11
  xray_Jmax ( 95) = 11
  xray_Jmax ( 96) = 11
  xray_Jmax ( 97) = 11
  xray_Jmax ( 98) = 11
  xray_Jmax ( 99) = 12
  xray_Jmax (100) = 12
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setPEarrayJmax
