!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Species/thsc_setAtomWeights
!!
!! NAME
!!
!!  thsc_setAtomWeights
!!
!! SYNOPSIS
!!
!!  call thsc_setAtomWeights ()
!!
!! DESCRIPTION
!!
!!  This routine sets the atomic weights in g/mole.
!!
!! ARGUMENTS
!!
!!***
subroutine thsc_setAtomWeights ()

  use ThomsonScattering_Data,  ONLY : thsc_atomWeight,         &
                                      thsc_totalAtomicElements

  use Driver_interface,        ONLY : Driver_abortFlash

  implicit none
!
!
!   ...Allocate the atomic weight array.
!
!
  if (thsc_totalAtomicElements < 100) then
      write (*,*) ' Total number of atomic elements = ',thsc_totalAtomicElements
      call Driver_abortFlash ('[thsc_setAtomWeights] ERROR: Number of total atomic elements should be >= 100!')
  end if

  allocate (thsc_atomWeight (1:thsc_totalAtomicElements))
!
!
!   ...Set the atomic weights.
!
!
  thsc_atomWeight (  1) = 1.008
  thsc_atomWeight (  2) = 4.003
  thsc_atomWeight (  3) = 6.941
  thsc_atomWeight (  4) = 9.012
  thsc_atomWeight (  5) = 10.811
  thsc_atomWeight (  6) = 12.011
  thsc_atomWeight (  7) = 14.007
  thsc_atomWeight (  8) = 15.999
  thsc_atomWeight (  9) = 18.998
  thsc_atomWeight ( 10) = 20.18

  thsc_atomWeight ( 11) = 22.99
  thsc_atomWeight ( 12) = 24.305
  thsc_atomWeight ( 13) = 26.982
  thsc_atomWeight ( 14) = 28.086
  thsc_atomWeight ( 15) = 30.974
  thsc_atomWeight ( 16) = 32.065
  thsc_atomWeight ( 17) = 35.453
  thsc_atomWeight ( 18) = 39.948
  thsc_atomWeight ( 19) = 39.098
  thsc_atomWeight ( 20) = 40.078

  thsc_atomWeight ( 21) = 44.956
  thsc_atomWeight ( 22) = 47.867
  thsc_atomWeight ( 23) = 50.942
  thsc_atomWeight ( 24) = 51.996
  thsc_atomWeight ( 25) = 54.938
  thsc_atomWeight ( 26) = 55.845
  thsc_atomWeight ( 27) = 58.933
  thsc_atomWeight ( 28) = 58.693
  thsc_atomWeight ( 29) = 63.546
  thsc_atomWeight ( 30) = 65.409

  thsc_atomWeight ( 31) = 69.723
  thsc_atomWeight ( 32) = 72.64
  thsc_atomWeight ( 33) = 74.922
  thsc_atomWeight ( 34) = 78.96
  thsc_atomWeight ( 35) = 79.904
  thsc_atomWeight ( 36) = 83.8
  thsc_atomWeight ( 37) = 85.468
  thsc_atomWeight ( 38) = 87.62
  thsc_atomWeight ( 39) = 88.906
  thsc_atomWeight ( 40) = 91.224

  thsc_atomWeight ( 41) = 92.906
  thsc_atomWeight ( 42) = 95.94
  thsc_atomWeight ( 43) = 98
  thsc_atomWeight ( 44) = 101.07
  thsc_atomWeight ( 45) = 102.906
  thsc_atomWeight ( 46) = 106.42
  thsc_atomWeight ( 47) = 107.868
  thsc_atomWeight ( 48) = 112.411
  thsc_atomWeight ( 49) = 114.818
  thsc_atomWeight ( 50) = 118.71

  thsc_atomWeight ( 51) = 121.76
  thsc_atomWeight ( 52) = 127.6
  thsc_atomWeight ( 53) = 126.904
  thsc_atomWeight ( 54) = 131.293
  thsc_atomWeight ( 55) = 132.905
  thsc_atomWeight ( 56) = 137.327
  thsc_atomWeight ( 57) = 138.905
  thsc_atomWeight ( 58) = 140.116
  thsc_atomWeight ( 59) = 140.908
  thsc_atomWeight ( 60) = 144.242

  thsc_atomWeight ( 61) = 145
  thsc_atomWeight ( 62) = 150.36
  thsc_atomWeight ( 63) = 151.964
  thsc_atomWeight ( 64) = 157.25
  thsc_atomWeight ( 65) = 158.925
  thsc_atomWeight ( 66) = 162.5
  thsc_atomWeight ( 67) = 164.93
  thsc_atomWeight ( 68) = 167.259
  thsc_atomWeight ( 69) = 168.934
  thsc_atomWeight ( 70) = 173.04

  thsc_atomWeight ( 71) = 174.967
  thsc_atomWeight ( 72) = 178.49
  thsc_atomWeight ( 73) = 180.948
  thsc_atomWeight ( 74) = 183.84
  thsc_atomWeight ( 75) = 186.207
  thsc_atomWeight ( 76) = 190.23
  thsc_atomWeight ( 77) = 192.217
  thsc_atomWeight ( 78) = 195.084
  thsc_atomWeight ( 79) = 196.967
  thsc_atomWeight ( 80) = 200.59

  thsc_atomWeight ( 81) = 204.383
  thsc_atomWeight ( 82) = 207.2
  thsc_atomWeight ( 83) = 208.98
  thsc_atomWeight ( 84) = 209
  thsc_atomWeight ( 85) = 210
  thsc_atomWeight ( 86) = 222
  thsc_atomWeight ( 87) = 223
  thsc_atomWeight ( 88) = 226
  thsc_atomWeight ( 89) = 227
  thsc_atomWeight ( 90) = 232.038

  thsc_atomWeight ( 91) = 231.036
  thsc_atomWeight ( 92) = 238.029
  thsc_atomWeight ( 93) = 237
  thsc_atomWeight ( 94) = 244
  thsc_atomWeight ( 95) = 243
  thsc_atomWeight ( 96) = 247
  thsc_atomWeight ( 97) = 247
  thsc_atomWeight ( 98) = 251
  thsc_atomWeight ( 99) = 252
  thsc_atomWeight (100) = 257
!
!
!   ...Ready! 
!
!
  return
end subroutine thsc_setAtomWeights
