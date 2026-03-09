!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_setAtomWeights
!!
!! NAME
!!
!!  xray_setAtomWeights
!!
!! SYNOPSIS
!!
!!  call xray_setAtomWeights ()
!!
!! DESCRIPTION
!!
!!  This routine sets the atomic weights in g/mole.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_setAtomWeights ()

  use XrayImaging_Data,   ONLY : xray_atomWeight,         &
                                 xray_totalAtomicElements

  use Driver_interface,   ONLY : Driver_abortFlash

  implicit none

  integer :: status
!
!
!   ...Allocate the atomic weight array.
!
!
  if (xray_totalAtomicElements < 100) then
      write (*,*) ' Total number of atomic elements = ',xray_totalAtomicElements
      call Driver_abortFlash ('[xray_setAtomWeights] ERROR: Number of total atomic elements should be >= 100!')
  end if

  allocate (xray_atomWeight (1:xray_totalAtomicElements), stat = status)

  if (status > 0) then
      call Driver_abortFlash ('[xray_setAtomWeights] ERROR: xray_atomWeight () allocate failed')
  end if
!
!
!   ...Set the atomic weights.
!
!
  xray_atomWeight (  1) = 1.008
  xray_atomWeight (  2) = 4.003
  xray_atomWeight (  3) = 6.941
  xray_atomWeight (  4) = 9.012
  xray_atomWeight (  5) = 10.811
  xray_atomWeight (  6) = 12.011
  xray_atomWeight (  7) = 14.007
  xray_atomWeight (  8) = 15.999
  xray_atomWeight (  9) = 18.998
  xray_atomWeight ( 10) = 20.18

  xray_atomWeight ( 11) = 22.99
  xray_atomWeight ( 12) = 24.305
  xray_atomWeight ( 13) = 26.982
  xray_atomWeight ( 14) = 28.086
  xray_atomWeight ( 15) = 30.974
  xray_atomWeight ( 16) = 32.065
  xray_atomWeight ( 17) = 35.453
  xray_atomWeight ( 18) = 39.948
  xray_atomWeight ( 19) = 39.098
  xray_atomWeight ( 20) = 40.078

  xray_atomWeight ( 21) = 44.956
  xray_atomWeight ( 22) = 47.867
  xray_atomWeight ( 23) = 50.942
  xray_atomWeight ( 24) = 51.996
  xray_atomWeight ( 25) = 54.938
  xray_atomWeight ( 26) = 55.845
  xray_atomWeight ( 27) = 58.933
  xray_atomWeight ( 28) = 58.693
  xray_atomWeight ( 29) = 63.546
  xray_atomWeight ( 30) = 65.409

  xray_atomWeight ( 31) = 69.723
  xray_atomWeight ( 32) = 72.64
  xray_atomWeight ( 33) = 74.922
  xray_atomWeight ( 34) = 78.96
  xray_atomWeight ( 35) = 79.904
  xray_atomWeight ( 36) = 83.8
  xray_atomWeight ( 37) = 85.468
  xray_atomWeight ( 38) = 87.62
  xray_atomWeight ( 39) = 88.906
  xray_atomWeight ( 40) = 91.224

  xray_atomWeight ( 41) = 92.906
  xray_atomWeight ( 42) = 95.94
  xray_atomWeight ( 43) = 98
  xray_atomWeight ( 44) = 101.07
  xray_atomWeight ( 45) = 102.906
  xray_atomWeight ( 46) = 106.42
  xray_atomWeight ( 47) = 107.868
  xray_atomWeight ( 48) = 112.411
  xray_atomWeight ( 49) = 114.818
  xray_atomWeight ( 50) = 118.71

  xray_atomWeight ( 51) = 121.76
  xray_atomWeight ( 52) = 127.6
  xray_atomWeight ( 53) = 126.904
  xray_atomWeight ( 54) = 131.293
  xray_atomWeight ( 55) = 132.905
  xray_atomWeight ( 56) = 137.327
  xray_atomWeight ( 57) = 138.905
  xray_atomWeight ( 58) = 140.116
  xray_atomWeight ( 59) = 140.908
  xray_atomWeight ( 60) = 144.242

  xray_atomWeight ( 61) = 145
  xray_atomWeight ( 62) = 150.36
  xray_atomWeight ( 63) = 151.964
  xray_atomWeight ( 64) = 157.25
  xray_atomWeight ( 65) = 158.925
  xray_atomWeight ( 66) = 162.5
  xray_atomWeight ( 67) = 164.93
  xray_atomWeight ( 68) = 167.259
  xray_atomWeight ( 69) = 168.934
  xray_atomWeight ( 70) = 173.04

  xray_atomWeight ( 71) = 174.967
  xray_atomWeight ( 72) = 178.49
  xray_atomWeight ( 73) = 180.948
  xray_atomWeight ( 74) = 183.84
  xray_atomWeight ( 75) = 186.207
  xray_atomWeight ( 76) = 190.23
  xray_atomWeight ( 77) = 192.217
  xray_atomWeight ( 78) = 195.084
  xray_atomWeight ( 79) = 196.967
  xray_atomWeight ( 80) = 200.59

  xray_atomWeight ( 81) = 204.383
  xray_atomWeight ( 82) = 207.2
  xray_atomWeight ( 83) = 208.98
  xray_atomWeight ( 84) = 209
  xray_atomWeight ( 85) = 210
  xray_atomWeight ( 86) = 222
  xray_atomWeight ( 87) = 223
  xray_atomWeight ( 88) = 226
  xray_atomWeight ( 89) = 227
  xray_atomWeight ( 90) = 232.038

  xray_atomWeight ( 91) = 231.036
  xray_atomWeight ( 92) = 238.029
  xray_atomWeight ( 93) = 237
  xray_atomWeight ( 94) = 244
  xray_atomWeight ( 95) = 243
  xray_atomWeight ( 96) = 247
  xray_atomWeight ( 97) = 247
  xray_atomWeight ( 98) = 251
  xray_atomWeight ( 99) = 252
  xray_atomWeight (100) = 257
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setAtomWeights
