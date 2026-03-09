!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_setPEenergyRangeAtomsZ73
!!
!! NAME
!!
!!  xray_setPEenergyRangeAtomsZ73
!!
!! SYNOPSIS
!!
!!  call xray_setPEenergyRangeAtomsZ73 ()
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
!!  The atomic elements set in this routine are in the range: 44 =< Z =< 73.
!!  This routine can only be called after all the necessary arrays have
!!  been allocated.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_setPEenergyRangeAtomsZ73 ()

  use xray_BiggsLighthillData,   ONLY : xray_PEenergyRange
  use Driver_interface,          ONLY : Driver_abortFlash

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
       call Driver_abortFlash ('[xray_setPEenergyRangeAtomsZ73] ERROR: array xray_PEenergyRange not allocated')
  end if

  goodShape =       (size (xray_PEenergyRange,1) == 2)   &
              .and. (size (xray_PEenergyRange,2) == 13)  &
              .and. (size (xray_PEenergyRange,3) == 100)

  if (.not.goodShape) then
       call Driver_abortFlash ('[xray_setPEenergyRangeAtomsZ73] ERROR: array xray_PEenergyRange has bad shape')
  end if
!
!
!   ...Set the energy range array. Last index denotes the
!      atomic order number Z.
!
!
  xray_PEenergyRange (1:2, 1, 44) = (/    0.0100,    0.0716/)   !
  xray_PEenergyRange (1:2, 2, 44) = (/    0.0716,    0.2794/)   !      - M5
  xray_PEenergyRange (1:2, 3, 44) = (/    0.2794,    0.4606/)   !   M5 - M3
  xray_PEenergyRange (1:2, 4, 44) = (/    0.4606,    2.8380/)   !   M3 - L3
  xray_PEenergyRange (1:2, 5, 44) = (/    2.8380,    2.9670/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 44) = (/    2.9670,    3.2240/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 44) = (/    3.2240,   22.1170/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 44) = (/   22.1170,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 44) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 44) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 45) = (/    0.0100,    0.0720/)   !
  xray_PEenergyRange (1:2, 2, 45) = (/    0.0720,    0.3070/)   !      - M5
  xray_PEenergyRange (1:2, 3, 45) = (/    0.3070,    0.4962/)   !   M5 - M3
  xray_PEenergyRange (1:2, 4, 45) = (/    0.4962,    3.0040/)   !   M3 - L3
  xray_PEenergyRange (1:2, 5, 45) = (/    3.0040,    3.1460/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 45) = (/    3.1460,    3.4120/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 45) = (/    3.4120,   23.2200/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 45) = (/   23.2200,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 45) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 45) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 46) = (/    0.0100,    0.0700/)   !
  xray_PEenergyRange (1:2, 2, 46) = (/    0.0700,    0.3350/)   !      - M5
  xray_PEenergyRange (1:2, 3, 46) = (/    0.3350,    0.5315/)   !   M5 - M3
  xray_PEenergyRange (1:2, 4, 46) = (/    0.5315,    3.1740/)   !   M3 - L3
  xray_PEenergyRange (1:2, 5, 46) = (/    3.1740,    3.3300/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 46) = (/    3.3300,    3.6050/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 46) = (/    3.6050,   24.3500/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 46) = (/   24.3500,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 46) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 46) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 47) = (/    0.0100,    0.0860/)   !
  xray_PEenergyRange (1:2, 2, 47) = (/    0.0860,    0.3670/)   !      - M5
  xray_PEenergyRange (1:2, 3, 47) = (/    0.3670,    0.5714/)   !   M5 - M3
  xray_PEenergyRange (1:2, 4, 47) = (/    0.5714,    3.3510/)   !   M3 - L3
  xray_PEenergyRange (1:2, 5, 47) = (/    3.3510,    3.5240/)   !   L3 - L2
  xray_PEenergyRange (1:2, 6, 47) = (/    3.5240,    3.8060/)   !   L2 - L1
  xray_PEenergyRange (1:2, 7, 47) = (/    3.8060,   25.5140/)   !   L1 - K
  xray_PEenergyRange (1:2, 8, 47) = (/   25.5140,  100.0000/)   !    K -
  xray_PEenergyRange (1:2, 9, 47) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,10, 47) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 48) = (/    0.0100,    0.0300/)   !
  xray_PEenergyRange (1:2, 2, 48) = (/    0.0300,    0.0980/)   !
  xray_PEenergyRange (1:2, 3, 48) = (/    0.0980,    0.4040/)   !      - M5
  xray_PEenergyRange (1:2, 4, 48) = (/    0.4040,    0.6165/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 48) = (/    0.6165,    3.5370/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 48) = (/    3.5370,    3.7270/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 48) = (/    3.7270,    4.0180/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 48) = (/    4.0180,   26.7110/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 48) = (/   26.7110,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 48) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 48) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 49) = (/    0.0100,    0.0310/)   !
  xray_PEenergyRange (1:2, 2, 49) = (/    0.0310,    0.1030/)   !
  xray_PEenergyRange (1:2, 3, 49) = (/    0.1030,    0.4430/)   !      - M5
  xray_PEenergyRange (1:2, 4, 49) = (/    0.4430,    0.7020/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 49) = (/    0.7020,    3.7300/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 49) = (/    3.7300,    3.9380/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 49) = (/    3.9380,    4.2380/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 49) = (/    4.2380,   27.9400/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 49) = (/   27.9400,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 49) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 49) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 50) = (/    0.0100,    0.0318/)   !
  xray_PEenergyRange (1:2, 2, 50) = (/    0.0318,    0.0930/)   !
  xray_PEenergyRange (1:2, 3, 50) = (/    0.0930,    0.4850/)   !      - M5
  xray_PEenergyRange (1:2, 4, 50) = (/    0.4850,    0.7140/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 50) = (/    0.7140,    3.9290/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 50) = (/    3.9290,    4.1560/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 50) = (/    4.1560,    4.4650/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 50) = (/    4.4650,   29.2000/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 50) = (/   29.2000,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 50) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 50) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 51) = (/    0.0100,    0.0304/)   !
  xray_PEenergyRange (1:2, 2, 51) = (/    0.0304,    0.0960/)   !
  xray_PEenergyRange (1:2, 3, 51) = (/    0.0960,    0.5280/)   !      - M5
  xray_PEenergyRange (1:2, 4, 51) = (/    0.5280,    0.7660/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 51) = (/    0.7660,    4.1320/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 51) = (/    4.1320,    4.3810/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 51) = (/    4.3810,    4.6980/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 51) = (/    4.6980,   30.4910/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 51) = (/   30.4910,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 51) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 51) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 52) = (/    0.0100,    0.0528/)   !
  xray_PEenergyRange (1:2, 2, 52) = (/    0.0528,    0.1060/)   !
  xray_PEenergyRange (1:2, 3, 52) = (/    0.1060,    0.5720/)   !      - M5
  xray_PEenergyRange (1:2, 4, 52) = (/    0.5720,    1.0060/)   !   M5 - M1
  xray_PEenergyRange (1:2, 5, 52) = (/    1.0060,    4.3410/)   !   M1 - L3
  xray_PEenergyRange (1:2, 6, 52) = (/    4.3410,    4.6120/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 52) = (/    4.6120,    4.9390/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 52) = (/    4.9390,   31.8140/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 52) = (/   31.8140,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 52) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 52) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 53) = (/    0.0100,    0.0340/)   !
  xray_PEenergyRange (1:2, 2, 53) = (/    0.0340,    0.1030/)   !
  xray_PEenergyRange (1:2, 3, 53) = (/    0.1030,    0.6190/)   !      - M5
  xray_PEenergyRange (1:2, 4, 53) = (/    0.6190,    0.9310/)   !   M5 - M2
  xray_PEenergyRange (1:2, 5, 53) = (/    0.9310,    1.0720/)   !   M2 - M1
  xray_PEenergyRange (1:2, 6, 53) = (/    1.0720,    4.5570/)   !   M1 - L3
  xray_PEenergyRange (1:2, 7, 53) = (/    4.5570,    4.8520/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 53) = (/    4.8520,    5.1880/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 53) = (/    5.1880,   33.1700/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 53) = (/   33.1700,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 53) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,12, 53) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 54) = (/    0.0100,    0.0515/)   !
  xray_PEenergyRange (1:2, 2, 54) = (/    0.0515,    0.1073/)   !
  xray_PEenergyRange (1:2, 3, 54) = (/    0.1073,    0.6720/)   !      - M5
  xray_PEenergyRange (1:2, 4, 54) = (/    0.6720,    0.9360/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 54) = (/    0.9360,    1.1430/)   !   M3 - M1
  xray_PEenergyRange (1:2, 6, 54) = (/    1.1430,    4.7820/)   !   M1 - L3
  xray_PEenergyRange (1:2, 7, 54) = (/    4.7820,    5.1020/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 54) = (/    5.1020,    5.4450/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 54) = (/    5.4450,   34.5610/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 54) = (/   34.5610,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 54) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,12, 54) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 55) = (/    0.0100,    0.0704/)   !
  xray_PEenergyRange (1:2, 2, 55) = (/    0.0704,    0.1110/)   !
  xray_PEenergyRange (1:2, 3, 55) = (/    0.1110,    0.7260/)   !      - M5
  xray_PEenergyRange (1:2, 4, 55) = (/    0.7260,    1.0650/)   !   M5 - M2
  xray_PEenergyRange (1:2, 5, 55) = (/    1.0650,    5.0120/)   !   M2 - L3
  xray_PEenergyRange (1:2, 6, 55) = (/    5.0120,    5.3600/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 55) = (/    5.3600,    5.7130/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 55) = (/    5.7130,   35.9850/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 55) = (/   35.9850,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 55) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 55) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 56) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 56) = (/    0.0305,    0.0900/)   !      - N5
  xray_PEenergyRange (1:2, 3, 56) = (/    0.0900,    0.7800/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 56) = (/    0.7800,    1.1350/)   !   M5 - M2
  xray_PEenergyRange (1:2, 5, 56) = (/    1.1350,    5.2470/)   !   M2 - L3
  xray_PEenergyRange (1:2, 6, 56) = (/    5.2470,    5.6230/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 56) = (/    5.6230,    5.9870/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 56) = (/    5.9870,   37.4410/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 56) = (/   37.4410,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 56) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 56) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 57) = (/    0.0100,    0.0400/)   !
  xray_PEenergyRange (1:2, 2, 57) = (/    0.0400,    0.1300/)   !
  xray_PEenergyRange (1:2, 3, 57) = (/    0.1300,    0.8320/)   !      - M5
  xray_PEenergyRange (1:2, 4, 57) = (/    0.8320,    1.1240/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 57) = (/    1.1240,    1.2040/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 57) = (/    1.2040,    5.4840/)   !   M2 - L3
  xray_PEenergyRange (1:2, 7, 57) = (/    5.4840,    5.8910/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 57) = (/    5.8910,    6.2660/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 57) = (/    6.2660,   38.9250/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 57) = (/   38.9250,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 57) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,12, 57) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 58) = (/    0.0100,    0.0530/)   !
  xray_PEenergyRange (1:2, 2, 58) = (/    0.0530,    0.1100/)   !      - N5
  xray_PEenergyRange (1:2, 3, 58) = (/    0.1100,    0.8830/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 58) = (/    0.8830,    1.1850/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 58) = (/    1.1850,    1.2730/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 58) = (/    1.2730,    1.4350/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 58) = (/    1.4350,    5.7230/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 58) = (/    5.7230,    6.1640/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 58) = (/    6.1640,    6.5490/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 58) = (/    6.5490,   40.4430/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 58) = (/   40.4430,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 58) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,13, 58) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 59) = (/    0.0100,    0.0400/)   !
  xray_PEenergyRange (1:2, 2, 59) = (/    0.0400,    0.1130/)   !      - N5
  xray_PEenergyRange (1:2, 3, 59) = (/    0.1130,    0.9310/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 59) = (/    0.9310,    1.2420/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 59) = (/    1.2420,    1.3370/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 59) = (/    1.3370,    1.5050/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 59) = (/    1.5050,    5.9640/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 59) = (/    5.9640,    6.4400/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 59) = (/    6.4400,    6.8350/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 59) = (/    6.8350,   41.9910/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 59) = (/   41.9910,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 59) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,13, 59) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 60) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 60) = (/    0.0305,    0.1170/)   !      - N5
  xray_PEenergyRange (1:2, 3, 60) = (/    0.1170,    0.9780/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 60) = (/    0.9780,    1.2980/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 60) = (/    1.2980,    1.5750/)   !   M3 - M1
  xray_PEenergyRange (1:2, 6, 60) = (/    1.5750,    6.2080/)   !   M1 - L3
  xray_PEenergyRange (1:2, 7, 60) = (/    6.2080,    6.7220/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 60) = (/    6.7220,    7.1280/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 60) = (/    7.1280,   43.5690/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 60) = (/   43.5690,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 60) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,12, 60) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 61) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 61) = (/    0.0305,    0.1220/)   !      - N5
  xray_PEenergyRange (1:2, 3, 61) = (/    0.1220,    1.0270/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 61) = (/    1.0270,    1.3570/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 61) = (/    1.3570,    1.4710/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 61) = (/    1.4710,    1.6480/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 61) = (/    1.6480,    6.4590/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 61) = (/    6.4590,    7.0130/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 61) = (/    7.0130,    7.4280/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 61) = (/    7.4280,   45.1840/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 61) = (/   45.1840,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 61) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,13, 61) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 62) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 62) = (/    0.0305,    0.1280/)   !      - N5
  xray_PEenergyRange (1:2, 3, 62) = (/    0.1280,    1.0780/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 62) = (/    1.0780,    1.4190/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 62) = (/    1.4190,    6.7160/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 62) = (/    6.7160,    7.3120/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 62) = (/    7.3120,    7.7360/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 62) = (/    7.7360,   46.8340/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 62) = (/   46.8340,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 62) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,11, 62) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 63) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 63) = (/    0.0305,    0.1340/)   !      - N5
  xray_PEenergyRange (1:2, 3, 63) = (/    0.1340,    1.1310/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 63) = (/    1.1310,    1.4810/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 63) = (/    1.4810,    1.6140/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 63) = (/    1.6140,    1.8000/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 63) = (/    1.8000,    6.9770/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 63) = (/    6.9770,    7.6180/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 63) = (/    7.6180,    8.0520/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 63) = (/    8.0520,   48.5190/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 63) = (/   48.5190,  100.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 63) = (/  100.0000,  500.0000/)   !
  xray_PEenergyRange (1:2,13, 63) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 64) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 64) = (/    0.0305,    0.1400/)   !      - N5
  xray_PEenergyRange (1:2, 3, 64) = (/    0.1400,    1.1850/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 64) = (/    1.1850,    1.5440/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 64) = (/    1.5440,    1.6880/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 64) = (/    1.6880,    1.8810/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 64) = (/    1.8810,    7.2430/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 64) = (/    7.2430,    7.9300/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 64) = (/    7.9300,    8.3750/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 64) = (/    8.3750,   50.2390/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 64) = (/   50.2390,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 64) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 65) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 65) = (/    0.0305,    0.1470/)   !      - N5
  xray_PEenergyRange (1:2, 3, 65) = (/    0.1470,    1.2400/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 65) = (/    1.2400,    1.6100/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 65) = (/    1.6100,    1.7650/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 65) = (/    1.7650,    1.9630/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 65) = (/    1.9630,    7.5140/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 65) = (/    7.5140,    8.2520/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 65) = (/    8.2520,    8.7080/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 65) = (/    8.7080,   51.9960/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 65) = (/   51.9960,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 65) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 66) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 66) = (/    0.0305,    0.1540/)   !      - N5
  xray_PEenergyRange (1:2, 3, 66) = (/    0.1540,    1.2950/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 66) = (/    1.2950,    1.6760/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 66) = (/    1.6760,    1.8420/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 66) = (/    1.8420,    2.0460/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 66) = (/    2.0460,    7.7900/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 66) = (/    7.7900,    8.5800/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 66) = (/    8.5800,    9.0460/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 66) = (/    9.0460,   53.7880/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 66) = (/   53.7880,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 66) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 67) = (/    0.0100,    0.0426/)   !
  xray_PEenergyRange (1:2, 2, 67) = (/    0.0426,    0.1610/)   !      - N5
  xray_PEenergyRange (1:2, 3, 67) = (/    0.1610,    1.3510/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 67) = (/    1.3510,    1.7430/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 67) = (/    1.7430,    1.9230/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 67) = (/    1.9230,    2.1300/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 67) = (/    2.1300,    8.0720/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 67) = (/    8.0720,    8.9180/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 67) = (/    8.9180,    9.3940/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 67) = (/    9.3940,   55.6180/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 67) = (/   55.6180,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 67) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 68) = (/    0.0100,    0.0322/)   !
  xray_PEenergyRange (1:2, 2, 68) = (/    0.0322,    0.1690/)   !      - N5
  xray_PEenergyRange (1:2, 3, 68) = (/    0.1690,    1.4090/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 68) = (/    1.4090,    1.8120/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 68) = (/    1.8120,    2.0060/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 68) = (/    2.0060,    2.2170/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 68) = (/    2.2170,    8.3580/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 68) = (/    8.3580,    9.2640/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 68) = (/    9.2640,    9.7520/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 68) = (/    9.7520,   57.4860/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 68) = (/   57.4860,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 68) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 69) = (/    0.0100,    0.0310/)   !
  xray_PEenergyRange (1:2, 2, 69) = (/    0.0310,    0.1800/)   !      - N5
  xray_PEenergyRange (1:2, 3, 69) = (/    0.1800,    1.4680/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 69) = (/    1.4680,    1.8810/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 69) = (/    1.8810,    8.6480/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 69) = (/    8.6480,    9.6170/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 69) = (/    9.6170,   10.1160/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 69) = (/   10.1160,   59.3900/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 69) = (/   59.3900,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 69) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 70) = (/    0.0100,    0.0750/)   !
  xray_PEenergyRange (1:2, 2, 70) = (/    0.0750,    0.1850/)   !      - N5
  xray_PEenergyRange (1:2, 3, 70) = (/    0.1850,    1.5280/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 70) = (/    1.5280,    1.9500/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 70) = (/    1.9500,    8.9430/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 70) = (/    8.9430,    9.9780/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 70) = (/    9.9780,   10.4890/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 70) = (/   10.4890,   61.3320/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 70) = (/   61.3320,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 70) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 71) = (/    0.0100,    0.0900/)   !
  xray_PEenergyRange (1:2, 2, 71) = (/    0.0900,    0.1950/)   !      - N5
  xray_PEenergyRange (1:2, 3, 71) = (/    0.1950,    1.5880/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 71) = (/    1.5880,    2.0240/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 71) = (/    2.0240,    9.2450/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 71) = (/    9.2450,   10.3490/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 71) = (/   10.3490,   10.8740/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 71) = (/   10.8740,   63.3160/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 71) = (/   63.3160,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 71) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 72) = (/    0.0100,    0.0512/)   !
  xray_PEenergyRange (1:2, 2, 72) = (/    0.0512,    0.2130/)   !      - N5
  xray_PEenergyRange (1:2, 3, 72) = (/    0.2130,    1.6620/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 72) = (/    1.6620,    2.1080/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 72) = (/    2.1080,    9.5600/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 72) = (/    9.5600,   10.7390/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 72) = (/   10.7390,   11.2720/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 72) = (/   11.2720,   65.3450/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 72) = (/   65.3450,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 72) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 73) = (/    0.0100,    0.0233/)   !
  xray_PEenergyRange (1:2, 2, 73) = (/    0.0233,    0.0428/)   !
  xray_PEenergyRange (1:2, 3, 73) = (/    0.0428,    0.2290/)   !      - N5
  xray_PEenergyRange (1:2, 4, 73) = (/    0.2290,    1.7350/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 73) = (/    1.7350,    2.1940/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 73) = (/    2.1940,    9.8800/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 73) = (/    9.8800,   11.1360/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 73) = (/   11.1360,   11.6800/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 73) = (/   11.6800,   67.4160/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 73) = (/   67.4160,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 73) = (/  500.0000,10000.0000/)   !
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setPEenergyRangeAtomsZ73
