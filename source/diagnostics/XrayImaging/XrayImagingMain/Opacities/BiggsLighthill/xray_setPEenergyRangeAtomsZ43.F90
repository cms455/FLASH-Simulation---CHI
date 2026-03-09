!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_setPEenergyRangeAtomsZ43
!!
!! NAME
!!
!!  xray_setPEenergyRangeAtomsZ43
!!
!! SYNOPSIS
!!
!!  call xray_setPEenergyRangeAtomsZ43 ()
!!
!! DESCRIPTION
!!
!!  This routine sets the energy range (boundaries) for determining the photoelectric
!!  cross sections according to the F.Biggs and R.Lighthill report:
!!
!!       Analytical Approximations for X-Ray Cross Sections III
!!       Frank Biggs and Ruth Lighthill
!!       Weapons Effects Research Department
!!       Sandia Laboratories, December 1988
!!
!!  The atomic elements set in this routine are in the range: 1 =< Z =< 43.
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
subroutine xray_setPEenergyRangeAtomsZ43 ()

  use xray_BiggsLighthillData,  ONLY : xray_PEenergyRange
  use Driver_interface,         ONLY : Driver_abortFlash

  implicit none

  logical :: arrayExists
  logical :: goodShape
!
!
!   ...Check allocation and dimensions of the energy range array.
!
!
  arrayExists = allocated (xray_PEenergyRange)

  if (.not.arrayExists) then
       call Driver_abortFlash ('[xray_setPEenergyRangeAtomsZ43] ERROR: array xray_PEenergyRange not allocated')
  end if

  goodShape =       (size (xray_PEenergyRange,1) == 2)   &
              .and. (size (xray_PEenergyRange,2) == 13)  &
              .and. (size (xray_PEenergyRange,3) == 100)

  if (.not.goodShape) then
       call Driver_abortFlash ('[xray_setPEenergyRangeAtomsZ43] ERROR: array xray_PEenergyRange has bad shape')
  end if
!
!
!   ...Set the energy range array. Last index denotes the
!      atomic order number Z.
!
!
  xray_PEenergyRange (1:2, 1,  1) = (/    0.0100,    0.0140/)   !      - K
  xray_PEenergyRange (1:2, 2,  1) = (/    0.0140,    0.1000/)   !    K -
  xray_PEenergyRange (1:2, 3,  1) = (/    0.1000,    0.8000/)   !
  xray_PEenergyRange (1:2, 4,  1) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 5,  1) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 6,  1) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 7,  1) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 8,  1) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  2) = (/    0.0100,    0.0250/)   !      - K
  xray_PEenergyRange (1:2, 2,  2) = (/    0.0250,    0.1500/)   !    K -
  xray_PEenergyRange (1:2, 3,  2) = (/    0.1500,    0.8000/)   !
  xray_PEenergyRange (1:2, 4,  2) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 5,  2) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 6,  2) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 7,  2) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 8,  2) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  3) = (/    0.0100,    0.0550/)   !      - K
  xray_PEenergyRange (1:2, 2,  3) = (/    0.0550,    0.8000/)   !    K -
  xray_PEenergyRange (1:2, 3,  3) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 4,  3) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 5,  3) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6,  3) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7,  3) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  4) = (/    0.0100,    0.1110/)   !      - K
  xray_PEenergyRange (1:2, 2,  4) = (/    0.1110,    0.8000/)   !    K -
  xray_PEenergyRange (1:2, 3,  4) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 4,  4) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 5,  4) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6,  4) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7,  4) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  5) = (/    0.0100,    0.1880/)   !      - K
  xray_PEenergyRange (1:2, 2,  5) = (/    0.1880,    0.8000/)   !    K -
  xray_PEenergyRange (1:2, 3,  5) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 4,  5) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 5,  5) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6,  5) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7,  5) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  6) = (/    0.0100,    0.0457/)   !
  xray_PEenergyRange (1:2, 2,  6) = (/    0.0457,    0.2840/)   !      - K
  xray_PEenergyRange (1:2, 3,  6) = (/    0.2840,    0.8000/)   !    K -
  xray_PEenergyRange (1:2, 4,  6) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 5,  6) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 6,  6) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 7,  6) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 8,  6) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  7) = (/    0.0100,    0.0404/)   !
  xray_PEenergyRange (1:2, 2,  7) = (/    0.0404,    0.4016/)   !      - K
  xray_PEenergyRange (1:2, 3,  7) = (/    0.4016,    0.8000/)   !    K -
  xray_PEenergyRange (1:2, 4,  7) = (/    0.8000,    4.0000/)   !
  xray_PEenergyRange (1:2, 5,  7) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 6,  7) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 7,  7) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 8,  7) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  8) = (/    0.0100,    0.0483/)   !
  xray_PEenergyRange (1:2, 2,  8) = (/    0.0483,    0.5320/)   !      - K
  xray_PEenergyRange (1:2, 3,  8) = (/    0.5320,    4.0000/)   !    K -
  xray_PEenergyRange (1:2, 4,  8) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 5,  8) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6,  8) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7,  8) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1,  9) = (/    0.0100,    0.0724/)   !
  xray_PEenergyRange (1:2, 2,  9) = (/    0.0724,    0.6870/)   !      - K
  xray_PEenergyRange (1:2, 3,  9) = (/    0.6870,    4.0000/)   !    K -
  xray_PEenergyRange (1:2, 4,  9) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 5,  9) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6,  9) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7,  9) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 10) = (/    0.0100,    0.0183/)   !      - L3
  xray_PEenergyRange (1:2, 2, 10) = (/    0.0183,    0.0450/)   !   L3 - L1
  xray_PEenergyRange (1:2, 3, 10) = (/    0.0450,    0.1240/)   !   L1 -
  xray_PEenergyRange (1:2, 4, 10) = (/    0.1240,    0.8670/)   !      - K
  xray_PEenergyRange (1:2, 5, 10) = (/    0.8670,    4.0000/)   !    K -
  xray_PEenergyRange (1:2, 6, 10) = (/    4.0000,   20.0000/)   !
  xray_PEenergyRange (1:2, 7, 10) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 8, 10) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 10) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 11) = (/    0.0100,    0.0310/)   !      - L3
  xray_PEenergyRange (1:2, 2, 11) = (/    0.0310,    0.0630/)   !   L3 - L1
  xray_PEenergyRange (1:2, 3, 11) = (/    0.0630,    1.0730/)   !   L1 - K
  xray_PEenergyRange (1:2, 4, 11) = (/    1.0730,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 11) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 11) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 11) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 12) = (/    0.0100,    0.0510/)   !      - L3
  xray_PEenergyRange (1:2, 2, 12) = (/    0.0510,    0.1230/)   !   L3 -
  xray_PEenergyRange (1:2, 3, 12) = (/    0.1230,    1.3050/)   !      - K
  xray_PEenergyRange (1:2, 4, 12) = (/    1.3050,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 12) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 12) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 12) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 13) = (/    0.0100,    0.0159/)   !
  xray_PEenergyRange (1:2, 2, 13) = (/    0.0159,    0.0730/)   !      - L3
  xray_PEenergyRange (1:2, 3, 13) = (/    0.0730,    0.1177/)   !   L3 - L1
  xray_PEenergyRange (1:2, 4, 13) = (/    0.1177,    1.5600/)   !   L1 - K
  xray_PEenergyRange (1:2, 5, 13) = (/    1.5600,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 6, 13) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 7, 13) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 8, 13) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 14) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 14) = (/    0.0305,    0.0990/)   !      - L3
  xray_PEenergyRange (1:2, 3, 14) = (/    0.0990,    1.8390/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 14) = (/    1.8390,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 14) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 14) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 14) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 15) = (/    0.0100,    0.0306/)   !
  xray_PEenergyRange (1:2, 2, 15) = (/    0.0306,    0.1320/)   !      - L3
  xray_PEenergyRange (1:2, 3, 15) = (/    0.1320,    2.1440/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 15) = (/    2.1440,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 15) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 15) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 15) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 16) = (/    0.0100,    0.0341/)   !
  xray_PEenergyRange (1:2, 2, 16) = (/    0.0341,    0.1650/)   !      - L3
  xray_PEenergyRange (1:2, 3, 16) = (/    0.1650,    2.4720/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 16) = (/    2.4720,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 16) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 16) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 16) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 17) = (/    0.0100,    0.0436/)   !
  xray_PEenergyRange (1:2, 2, 17) = (/    0.0436,    0.2000/)   !      - L3
  xray_PEenergyRange (1:2, 3, 17) = (/    0.2000,    2.8240/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 17) = (/    2.8240,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 17) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 17) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 17) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 18) = (/    0.0100,    0.0302/)   !
  xray_PEenergyRange (1:2, 2, 18) = (/    0.0302,    0.2450/)   !      - L3
  xray_PEenergyRange (1:2, 3, 18) = (/    0.2450,    3.2030/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 18) = (/    3.2030,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 18) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 18) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 18) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 19) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 19) = (/    0.0305,    0.2940/)   !      - L3
  xray_PEenergyRange (1:2, 3, 19) = (/    0.2940,    3.6070/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 19) = (/    3.6070,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 19) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 19) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 19) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 20) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 20) = (/    0.0305,    0.3460/)   !      - L3
  xray_PEenergyRange (1:2, 3, 20) = (/    0.3460,    4.0370/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 20) = (/    4.0370,   20.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 20) = (/   20.0000,  100.0000/)   !
  xray_PEenergyRange (1:2, 6, 20) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 20) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 21) = (/    0.0100,    0.0320/)   !      - M3
  xray_PEenergyRange (1:2, 2, 21) = (/    0.0320,    0.4020/)   !   M3 - L3
  xray_PEenergyRange (1:2, 3, 21) = (/    0.4020,    4.4910/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 21) = (/    4.4910,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 21) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 6, 21) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 22) = (/    0.0100,    0.1000/)   !
  xray_PEenergyRange (1:2, 2, 22) = (/    0.1000,    0.4560/)   !      - L3
  xray_PEenergyRange (1:2, 3, 22) = (/    0.4560,    4.9660/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 22) = (/    4.9660,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 22) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 6, 22) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 23) = (/    0.0100,    0.1200/)   !
  xray_PEenergyRange (1:2, 2, 23) = (/    0.1200,    0.5130/)   !      - L3
  xray_PEenergyRange (1:2, 3, 23) = (/    0.5130,    0.6280/)   !   L3 - L1
  xray_PEenergyRange (1:2, 4, 23) = (/    0.6280,    5.4650/)   !   L1 - K
  xray_PEenergyRange (1:2, 5, 23) = (/    5.4650,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 6, 23) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 23) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 24) = (/    0.0100,    0.1060/)   !
  xray_PEenergyRange (1:2, 2, 24) = (/    0.1060,    0.5750/)   !      - L3
  xray_PEenergyRange (1:2, 3, 24) = (/    0.5750,    5.9890/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 24) = (/    5.9890,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 24) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 6, 24) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 25) = (/    0.0100,    0.1000/)   !
  xray_PEenergyRange (1:2, 2, 25) = (/    0.1000,    0.6400/)   !      - L3
  xray_PEenergyRange (1:2, 3, 25) = (/    0.6400,    6.5390/)   !   L3 - K
  xray_PEenergyRange (1:2, 4, 25) = (/    6.5390,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 5, 25) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 6, 25) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 26) = (/    0.0100,    0.0240/)   !
  xray_PEenergyRange (1:2, 2, 26) = (/    0.0240,    0.1200/)   !
  xray_PEenergyRange (1:2, 3, 26) = (/    0.1200,    0.7080/)   !      - L3
  xray_PEenergyRange (1:2, 4, 26) = (/    0.7080,    7.1120/)   !   L3 - K
  xray_PEenergyRange (1:2, 5, 26) = (/    7.1120,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 6, 26) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 26) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 27) = (/    0.0100,    0.0308/)   !
  xray_PEenergyRange (1:2, 2, 27) = (/    0.0308,    0.0930/)   !
  xray_PEenergyRange (1:2, 3, 27) = (/    0.0930,    0.7790/)   !      - L3
  xray_PEenergyRange (1:2, 4, 27) = (/    0.7790,    7.7090/)   !   L3 - K
  xray_PEenergyRange (1:2, 5, 27) = (/    7.7090,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 6, 27) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 27) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 28) = (/    0.0100,    0.1000/)   !
  xray_PEenergyRange (1:2, 2, 28) = (/    0.1000,    0.8540/)   !      - L3
  xray_PEenergyRange (1:2, 3, 28) = (/    0.8540,    0.8710/)   !   L3 - L2
  xray_PEenergyRange (1:2, 4, 28) = (/    0.8710,    1.0080/)   !   L2 - L1
  xray_PEenergyRange (1:2, 5, 28) = (/    1.0080,    8.3320/)   !   L1 - K
  xray_PEenergyRange (1:2, 6, 28) = (/    8.3320,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 7, 28) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 8, 28) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 29) = (/    0.0100,    0.1000/)   !
  xray_PEenergyRange (1:2, 2, 29) = (/    0.1000,    0.9330/)   !      - L3
  xray_PEenergyRange (1:2, 3, 29) = (/    0.9330,    1.0960/)   !   L3 - L1
  xray_PEenergyRange (1:2, 4, 29) = (/    1.0960,    8.9810/)   !   L1 - K
  xray_PEenergyRange (1:2, 5, 29) = (/    8.9810,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 6, 29) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 7, 29) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 30) = (/    0.0100,    0.0307/)   !
  xray_PEenergyRange (1:2, 2, 30) = (/    0.0307,    0.1090/)   !
  xray_PEenergyRange (1:2, 3, 30) = (/    0.1090,    1.0200/)   !      - L3
  xray_PEenergyRange (1:2, 4, 30) = (/    1.0200,    1.0430/)   !   L3 - L2
  xray_PEenergyRange (1:2, 5, 30) = (/    1.0430,    1.1930/)   !   L2 - L1
  xray_PEenergyRange (1:2, 6, 30) = (/    1.1930,    9.6590/)   !   L1 - K
  xray_PEenergyRange (1:2, 7, 30) = (/    9.6590,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 8, 30) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 30) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 31) = (/    0.0100,    0.0278/)   !
  xray_PEenergyRange (1:2, 2, 31) = (/    0.0278,    0.0760/)   !
  xray_PEenergyRange (1:2, 3, 31) = (/    0.0760,    1.1150/)   !      - L3
  xray_PEenergyRange (1:2, 4, 31) = (/    1.1150,    1.1420/)   !   L3 - L2
  xray_PEenergyRange (1:2, 5, 31) = (/    1.1420,    1.2980/)   !   L2 - L1
  xray_PEenergyRange (1:2, 6, 31) = (/    1.2980,   10.3670/)   !   L1 - K
  xray_PEenergyRange (1:2, 7, 31) = (/   10.3670,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 8, 31) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 31) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 32) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 32) = (/    0.0305,    0.1000/)   !
  xray_PEenergyRange (1:2, 3, 32) = (/    0.1000,    1.2170/)   !      - L3
  xray_PEenergyRange (1:2, 4, 32) = (/    1.2170,    1.2480/)   !   L3 - L2
  xray_PEenergyRange (1:2, 5, 32) = (/    1.2480,    1.4130/)   !   L2 - L1
  xray_PEenergyRange (1:2, 6, 32) = (/    1.4130,   11.1040/)   !   L1 - K
  xray_PEenergyRange (1:2, 7, 32) = (/   11.1040,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 8, 32) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 32) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 33) = (/    0.0100,    0.0371/)   !
  xray_PEenergyRange (1:2, 2, 33) = (/    0.0371,    0.1000/)   !
  xray_PEenergyRange (1:2, 3, 33) = (/    0.1000,    1.3230/)   !      - L3
  xray_PEenergyRange (1:2, 4, 33) = (/    1.3230,    1.3590/)   !   L3 - L2
  xray_PEenergyRange (1:2, 5, 33) = (/    1.3590,    1.5290/)   !   L2 - L1
  xray_PEenergyRange (1:2, 6, 33) = (/    1.5290,   11.8670/)   !   L1 - K
  xray_PEenergyRange (1:2, 7, 33) = (/   11.8670,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 8, 33) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 33) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 34) = (/    0.0100,    0.0371/)   !
  xray_PEenergyRange (1:2, 2, 34) = (/    0.0371,    0.1140/)   !
  xray_PEenergyRange (1:2, 3, 34) = (/    0.1140,    1.4340/)   !      - L3
  xray_PEenergyRange (1:2, 4, 34) = (/    1.4340,    1.4750/)   !   L3 - L2
  xray_PEenergyRange (1:2, 5, 34) = (/    1.4750,    1.6520/)   !   L2 - L1
  xray_PEenergyRange (1:2, 6, 34) = (/    1.6520,   12.6580/)   !   L1 - K
  xray_PEenergyRange (1:2, 7, 34) = (/   12.6580,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 8, 34) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 34) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 35) = (/    0.0100,    0.0350/)   !
  xray_PEenergyRange (1:2, 2, 35) = (/    0.0350,    0.1000/)   !
  xray_PEenergyRange (1:2, 3, 35) = (/    0.1000,    0.5000/)   !
  xray_PEenergyRange (1:2, 4, 35) = (/    0.5000,    1.5510/)   !      - L3
  xray_PEenergyRange (1:2, 5, 35) = (/    1.5510,    1.5970/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 35) = (/    1.5970,    1.7820/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 35) = (/    1.7820,   13.4740/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 35) = (/   13.4740,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 35) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 35) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 36) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 36) = (/    0.0305,    0.0970/)   !
  xray_PEenergyRange (1:2, 3, 36) = (/    0.0970,    0.3000/)   !
  xray_PEenergyRange (1:2, 4, 36) = (/    0.3000,    1.6750/)   !      - L3
  xray_PEenergyRange (1:2, 5, 36) = (/    1.6750,    1.7270/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 36) = (/    1.7270,    1.9210/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 36) = (/    1.9210,   14.3230/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 36) = (/   14.3230,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 36) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 36) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 37) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 37) = (/    0.0305,    0.1110/)   !      - M5
  xray_PEenergyRange (1:2, 3, 37) = (/    0.1110,    0.3000/)   !   M5 -
  xray_PEenergyRange (1:2, 4, 37) = (/    0.3000,    1.8050/)   !      - L3
  xray_PEenergyRange (1:2, 5, 37) = (/    1.8050,    1.8630/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 37) = (/    1.8630,    2.0650/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 37) = (/    2.0650,   15.2000/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 37) = (/   15.2000,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 37) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 37) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 38) = (/    0.0100,    0.0307/)   !
  xray_PEenergyRange (1:2, 2, 38) = (/    0.0307,    0.1330/)   !      - M5
  xray_PEenergyRange (1:2, 3, 38) = (/    0.1330,    0.3000/)   !   M5 -
  xray_PEenergyRange (1:2, 4, 38) = (/    0.3000,    1.9400/)   !      - L3
  xray_PEenergyRange (1:2, 5, 38) = (/    1.9400,    2.0070/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 38) = (/    2.0070,    2.2160/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 38) = (/    2.2160,   16.1050/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 38) = (/   16.1050,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 38) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 38) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 39) = (/    0.0100,    0.0232/)   !
  xray_PEenergyRange (1:2, 2, 39) = (/    0.0232,    0.1677/)   !
  xray_PEenergyRange (1:2, 3, 39) = (/    0.1677,    0.8000/)   !
  xray_PEenergyRange (1:2, 4, 39) = (/    0.8000,    2.0790/)   !      - L3
  xray_PEenergyRange (1:2, 5, 39) = (/    2.0790,    2.1550/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 39) = (/    2.1550,    2.3730/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 39) = (/    2.3730,   17.0380/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 39) = (/   17.0380,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 39) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 39) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 40) = (/    0.0100,    0.1800/)   !      - M5
  xray_PEenergyRange (1:2, 2, 40) = (/    0.1800,    0.5000/)   !   M5 -
  xray_PEenergyRange (1:2, 3, 40) = (/    0.5000,    2.2230/)   !      - L3
  xray_PEenergyRange (1:2, 4, 40) = (/    2.2230,    2.3070/)   !   L3 - L2
  xray_PEenergyRange (1:2, 5, 40) = (/    2.3070,    2.5330/)   !   L2 - L1
  xray_PEenergyRange (1:2, 6, 40) = (/    2.5330,   17.9980/)   !   L1 - K
  xray_PEenergyRange (1:2, 7, 40) = (/   17.9980,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 8, 40) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2, 9, 40) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 41) = (/    0.0100,    0.0297/)   !
  xray_PEenergyRange (1:2, 2, 41) = (/    0.0297,    0.2083/)   !
  xray_PEenergyRange (1:2, 3, 41) = (/    0.2083,    0.9000/)   !
  xray_PEenergyRange (1:2, 4, 41) = (/    0.9000,    2.3700/)   !      - L3
  xray_PEenergyRange (1:2, 5, 41) = (/    2.3700,    2.4640/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 41) = (/    2.4640,    2.6980/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 41) = (/    2.6980,   18.9860/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 41) = (/   18.9860,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 41) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 41) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 42) = (/    0.0100,    0.0300/)   !
  xray_PEenergyRange (1:2, 2, 42) = (/    0.0300,    0.2290/)   !      - M5
  xray_PEenergyRange (1:2, 3, 42) = (/    0.2290,    0.8000/)   !   M5 -
  xray_PEenergyRange (1:2, 4, 42) = (/    0.8000,    2.5210/)   !      - L3
  xray_PEenergyRange (1:2, 5, 42) = (/    2.5210,    2.6250/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 42) = (/    2.6250,    2.8670/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 42) = (/    2.8670,   20.0000/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 42) = (/   20.0000,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 42) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 42) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 43) = (/    0.0100,    0.0680/)   !
  xray_PEenergyRange (1:2, 2, 43) = (/    0.0680,    0.2530/)   !      - M5
  xray_PEenergyRange (1:2, 3, 43) = (/    0.2530,    0.4250/)   !   M5 - M3
  xray_PEenergyRange (1:2, 4, 43) = (/    0.4250,    2.6770/)   !   M3 - L3
  xray_PEenergyRange (1:2, 5, 43) = (/    2.6770,    2.7930/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 43) = (/    2.7930,    3.0430/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 43) = (/    3.0430,   21.0440/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 43) = (/   21.0440,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 43) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 43) = (/  500.0000,10000.0000/)   !
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setPEenergyRangeAtomsZ43
