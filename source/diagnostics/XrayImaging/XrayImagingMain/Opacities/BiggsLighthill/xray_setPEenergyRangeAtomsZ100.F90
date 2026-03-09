!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_setPEenergyRangeAtomsZ100
!!
!! NAME
!!
!!  xray_setPEenergyRangeAtomsZ100
!!
!! SYNOPSIS
!!
!!  call xray_setPEenergyRangeAtomsZ100 ()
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
!!  The atomic elements set in this routine are in the range: 74 =< Z =< 100.
!!  The data is NOT the updated data from the 1988 update of the report!
!!  This routine can only be called after all the necessary arrays have
!!  been allocated.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_setPEenergyRangeAtomsZ100 ()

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
       call Driver_abortFlash ('[xray_setPEenergyRangeAtomsZ100] ERROR: array xray_PEenergyRange not allocated')
  end if

  goodShape =       (size (xray_PEenergyRange,1) == 2)   &
              .and. (size (xray_PEenergyRange,2) == 13)  &
              .and. (size (xray_PEenergyRange,3) == 100)

  if (.not.goodShape) then
       call Driver_abortFlash ('[xray_setPEenergyRangeAtomsZ100] ERROR: array xray_PEenergyRange has bad shape')
  end if
!
!
!   ...Set the energy range array. Last index denotes the
!      atomic order number Z.
!
!
  xray_PEenergyRange (1:2, 1, 74) = (/    0.0100,    0.0310/)   !
  xray_PEenergyRange (1:2, 2, 74) = (/    0.0310,    0.0493/)   !
  xray_PEenergyRange (1:2, 3, 74) = (/    0.0493,    0.2450/)   !      - N5
  xray_PEenergyRange (1:2, 4, 74) = (/    0.2450,    1.8090/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 74) = (/    1.8090,    2.2810/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 74) = (/    2.2810,   10.2040/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 74) = (/   10.2040,   11.5410/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 74) = (/   11.5410,   12.0980/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 74) = (/   12.0980,   69.5250/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 74) = (/   69.5250,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 74) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 75) = (/    0.0100,    0.0384/)   !
  xray_PEenergyRange (1:2, 2, 75) = (/    0.0384,    0.2600/)   !      - N5
  xray_PEenergyRange (1:2, 3, 75) = (/    0.2600,    1.8830/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 75) = (/    1.8830,    2.3680/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 75) = (/    2.3680,   10.5340/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 75) = (/   10.5340,   11.9570/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 75) = (/   11.9570,   12.5280/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 75) = (/   12.5280,   71.6760/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 75) = (/   71.6760,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 75) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 76) = (/    0.0100,    0.0464/)   !
  xray_PEenergyRange (1:2, 2, 76) = (/    0.0464,    0.2720/)   !      - N5
  xray_PEenergyRange (1:2, 3, 76) = (/    0.2720,    1.9600/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 76) = (/    1.9600,    2.4570/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 76) = (/    2.4570,   10.8710/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 76) = (/   10.8710,   12.3850/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 76) = (/   12.3850,   12.9690/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 76) = (/   12.9690,   73.8710/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 76) = (/   73.8710,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 76) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 77) = (/    0.0100,    0.0480/)   !
  xray_PEenergyRange (1:2, 2, 77) = (/    0.0480,    0.2950/)   !      - N5
  xray_PEenergyRange (1:2, 3, 77) = (/    0.2950,    2.0400/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 77) = (/    2.0400,    2.5510/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 77) = (/    2.5510,   11.2150/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 77) = (/   11.2150,   12.8240/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 77) = (/   12.8240,   13.4190/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 77) = (/   13.4190,   76.1110/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 77) = (/   76.1110,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 77) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 78) = (/    0.0100,    0.0226/)   !
  xray_PEenergyRange (1:2, 2, 78) = (/    0.0226,    0.0735/)   !
  xray_PEenergyRange (1:2, 3, 78) = (/    0.0735,    0.3130/)   !      - N5
  xray_PEenergyRange (1:2, 4, 78) = (/    0.3130,    2.1220/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 78) = (/    2.1220,    2.6450/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 78) = (/    2.6450,   11.5640/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 78) = (/   11.5640,   13.2730/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 78) = (/   13.2730,   13.8800/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 78) = (/   13.8800,   78.3950/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 78) = (/   78.3950,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 78) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 79) = (/    0.0100,    0.0700/)   !
  xray_PEenergyRange (1:2, 2, 79) = (/    0.0700,    0.3340/)   !      - N5
  xray_PEenergyRange (1:2, 3, 79) = (/    0.3340,    2.2060/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 79) = (/    2.2060,    2.7430/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 79) = (/    2.7430,   11.9190/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 79) = (/   11.9190,   13.7340/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 79) = (/   13.7340,   14.3530/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 79) = (/   14.3530,   80.7250/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 79) = (/   80.7250,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 79) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 80) = (/    0.0100,    0.0900/)   !
  xray_PEenergyRange (1:2, 2, 80) = (/    0.0900,    0.3600/)   !      - N5
  xray_PEenergyRange (1:2, 3, 80) = (/    0.3600,    2.2950/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 80) = (/    2.2950,    2.8470/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 80) = (/    2.8470,   12.2830/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 80) = (/   12.2830,   14.2090/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 80) = (/   14.2090,   14.8420/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 80) = (/   14.8420,   83.1020/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 80) = (/   83.1020,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 80) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 81) = (/    0.0100,    0.0313/)   !
  xray_PEenergyRange (1:2, 2, 81) = (/    0.0313,    0.0985/)   !
  xray_PEenergyRange (1:2, 3, 81) = (/    0.0985,    0.3860/)   !
  xray_PEenergyRange (1:2, 4, 81) = (/    0.3860,    2.3890/)   !      - M5
  xray_PEenergyRange (1:2, 5, 81) = (/    2.3890,    2.9560/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 81) = (/    2.9560,   12.6560/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 81) = (/   12.6560,   14.6970/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 81) = (/   14.6970,   15.3460/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 81) = (/   15.3460,   85.5300/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 81) = (/   85.5300,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 81) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 82) = (/    0.0100,    0.0311/)   !
  xray_PEenergyRange (1:2, 2, 82) = (/    0.0311,    0.0950/)   !
  xray_PEenergyRange (1:2, 3, 82) = (/    0.0950,    0.4130/)   !
  xray_PEenergyRange (1:2, 4, 82) = (/    0.4130,    2.4840/)   !      - M5
  xray_PEenergyRange (1:2, 5, 82) = (/    2.4840,    3.0660/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 82) = (/    3.0660,   13.0350/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 82) = (/   13.0350,   15.2000/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 82) = (/   15.2000,   15.8610/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 82) = (/   15.8610,   88.0040/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 82) = (/   88.0040,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 82) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 83) = (/    0.0100,    0.0240/)   !      - O5
  xray_PEenergyRange (1:2, 2, 83) = (/    0.0240,    0.0260/)   !   O5 - O4
  xray_PEenergyRange (1:2, 3, 83) = (/    0.0260,    0.0379/)   !   O4 -
  xray_PEenergyRange (1:2, 4, 83) = (/    0.0379,    0.1136/)   !
  xray_PEenergyRange (1:2, 5, 83) = (/    0.1136,    0.3620/)   !
  xray_PEenergyRange (1:2, 6, 83) = (/    0.3620,    2.5810/)   !      - M5
  xray_PEenergyRange (1:2, 7, 83) = (/    2.5810,    3.1770/)   !   M5 - M3
  xray_PEenergyRange (1:2, 8, 83) = (/    3.1770,   13.4200/)   !   M3 - L3
  xray_PEenergyRange (1:2, 9, 83) = (/   13.4200,   15.7140/)   !   L3 - L2
  xray_PEenergyRange (1:2,10, 83) = (/   15.7140,   16.3910/)   !   L2 - L1
  xray_PEenergyRange (1:2,11, 83) = (/   16.3910,   90.5260/)   !   L1 - K
  xray_PEenergyRange (1:2,12, 83) = (/   90.5260,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,13, 83) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 84) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 84) = (/    0.0305,    0.0700/)   !
  xray_PEenergyRange (1:2, 3, 84) = (/    0.0700,    0.2415/)   !
  xray_PEenergyRange (1:2, 4, 84) = (/    0.2415,    2.6830/)   !      - M5
  xray_PEenergyRange (1:2, 5, 84) = (/    2.6830,    3.3020/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 84) = (/    3.3020,   13.8140/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 84) = (/   13.8140,   16.2440/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 84) = (/   16.2440,   16.9360/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 84) = (/   16.9360,   93.1050/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 84) = (/   93.1050,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 84) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 85) = (/    0.0100,    0.0305/)   !
  xray_PEenergyRange (1:2, 2, 85) = (/    0.0305,    0.0720/)   !
  xray_PEenergyRange (1:2, 3, 85) = (/    0.0720,    0.2440/)   !
  xray_PEenergyRange (1:2, 4, 85) = (/    0.2440,    2.7870/)   !      - M5
  xray_PEenergyRange (1:2, 5, 85) = (/    2.7870,    3.4260/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 85) = (/    3.4260,   14.2140/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 85) = (/   14.2140,   16.7850/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 85) = (/   16.7850,   17.4910/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 85) = (/   17.4910,   95.7300/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 85) = (/   95.7300,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 85) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 86) = (/    0.0100,    0.0466/)   !
  xray_PEenergyRange (1:2, 2, 86) = (/    0.0466,    0.0930/)   !
  xray_PEenergyRange (1:2, 3, 86) = (/    0.0930,    0.3050/)   !
  xray_PEenergyRange (1:2, 4, 86) = (/    0.3050,    2.8920/)   !      - M5
  xray_PEenergyRange (1:2, 5, 86) = (/    2.8920,    3.5380/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 86) = (/    3.5380,   14.6190/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 86) = (/   14.6190,   17.3370/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 86) = (/   17.3370,   18.0550/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 86) = (/   18.0550,   98.4040/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 86) = (/   98.4040,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 86) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 87) = (/    0.0100,    0.0494/)   !
  xray_PEenergyRange (1:2, 2, 87) = (/    0.0494,    0.1960/)   !
  xray_PEenergyRange (1:2, 3, 87) = (/    0.1960,    0.5250/)   !
  xray_PEenergyRange (1:2, 4, 87) = (/    0.5250,    3.0000/)   !      - M5
  xray_PEenergyRange (1:2, 5, 87) = (/    3.0000,    3.6640/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 87) = (/    3.6640,   15.0300/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 87) = (/   15.0300,   17.9040/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 87) = (/   17.9040,   18.6390/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 87) = (/   18.6390,  101.1370/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 87) = (/  101.1370,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 87) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 88) = (/    0.0100,    0.0579/)   !
  xray_PEenergyRange (1:2, 2, 88) = (/    0.0579,    0.1500/)   !
  xray_PEenergyRange (1:2, 3, 88) = (/    0.1500,    0.3960/)   !
  xray_PEenergyRange (1:2, 4, 88) = (/    0.3960,    3.1090/)   !      - M5
  xray_PEenergyRange (1:2, 5, 88) = (/    3.1090,    3.7910/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 88) = (/    3.7910,   15.4460/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 88) = (/   15.4460,   18.4840/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 88) = (/   18.4840,   19.2370/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 88) = (/   19.2370,  103.9220/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 88) = (/  103.9220,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 88) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 89) = (/    0.0100,    0.0712/)   !
  xray_PEenergyRange (1:2, 2, 89) = (/    0.0712,    0.2160/)   !
  xray_PEenergyRange (1:2, 3, 89) = (/    0.2160,    0.3750/)   !
  xray_PEenergyRange (1:2, 4, 89) = (/    0.3750,    3.2190/)   !      - M5
  xray_PEenergyRange (1:2, 5, 89) = (/    3.2190,    3.9090/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 89) = (/    3.9090,   15.8700/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 89) = (/   15.8700,   19.0830/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 89) = (/   19.0830,   19.8450/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 89) = (/   19.8450,  106.7590/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 89) = (/  106.7590,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 89) = (/  500.0000,10000.0000/)   !
 
  xray_PEenergyRange (1:2, 1, 90) = (/    0.0100,    0.0879/)   !      - O5
  xray_PEenergyRange (1:2, 2, 90) = (/    0.0879,    0.6760/)   !   O5 - N5
  xray_PEenergyRange (1:2, 3, 90) = (/    0.6760,    3.3320/)   !   N5 - M5
  xray_PEenergyRange (1:2, 4, 90) = (/    3.3320,    4.0460/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 90) = (/    4.0460,   16.3000/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 90) = (/   16.3000,   19.6930/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 90) = (/   19.6930,   20.4660/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 90) = (/   20.4660,  109.6510/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 90) = (/  109.6510,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 90) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 91) = (/    0.0100,    0.0940/)   !      - O5
  xray_PEenergyRange (1:2, 2, 91) = (/    0.0940,    0.3710/)   !   O5 -
  xray_PEenergyRange (1:2, 3, 91) = (/    0.3710,    3.4420/)   !      - M5
  xray_PEenergyRange (1:2, 4, 91) = (/    3.4420,    4.1740/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 91) = (/    4.1740,   16.7330/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 91) = (/   16.7330,   20.3140/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 91) = (/   20.3140,   21.1050/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 91) = (/   21.1050,  112.6010/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 91) = (/  112.6010,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 91) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 92) = (/    0.0100,    0.0171/)
  xray_PEenergyRange (1:2, 2, 92) = (/    0.0171,    0.0963/)   !      - O5
  xray_PEenergyRange (1:2, 3, 92) = (/    0.0963,    0.6170/)   !   O5 -
  xray_PEenergyRange (1:2, 4, 92) = (/    0.6170,    3.5520/)   !      - M5
  xray_PEenergyRange (1:2, 5, 92) = (/    3.5520,    4.3040/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 92) = (/    4.3040,   17.1700/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 92) = (/   17.1700,   20.9480/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 92) = (/   20.9480,   21.7590/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 92) = (/   21.7590,  115.6060/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 92) = (/  115.6060,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 92) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 93) = (/    0.0100,    0.1013/)   !      - O5
  xray_PEenergyRange (1:2, 2, 93) = (/    0.1013,    0.4310/)   !   O5 -
  xray_PEenergyRange (1:2, 3, 93) = (/    0.4310,    3.6640/)   !      - M5
  xray_PEenergyRange (1:2, 4, 93) = (/    3.6640,    4.4350/)   !   M5 - M3
  xray_PEenergyRange (1:2, 5, 93) = (/    4.4350,   17.6130/)   !   M3 - L3
  xray_PEenergyRange (1:2, 6, 93) = (/   17.6130,   21.6000/)   !   L3 - L2
  xray_PEenergyRange (1:2, 7, 93) = (/   21.6000,   22.4270/)   !   L2 - L1
  xray_PEenergyRange (1:2, 8, 93) = (/   22.4270,  118.6700/)   !   L1 - K
  xray_PEenergyRange (1:2, 9, 93) = (/  118.6700,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,10, 93) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 94) = (/    0.0100,    0.0306/)
  xray_PEenergyRange (1:2, 2, 94) = (/    0.0306,    0.1054/)   !      - O5
  xray_PEenergyRange (1:2, 3, 94) = (/    0.1054,    0.4050/)   !   O5 -
  xray_PEenergyRange (1:2, 4, 94) = (/    0.4050,    3.7780/)   !      - M5
  xray_PEenergyRange (1:2, 5, 94) = (/    3.7780,    4.5560/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 94) = (/    4.5560,   18.0630/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 94) = (/   18.0630,   22.2700/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 94) = (/   22.2700,   23.1090/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 94) = (/   23.1090,  121.7970/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 94) = (/  121.7970,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 94) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 95) = (/    0.0100,    0.1030/)   !      - O5
  xray_PEenergyRange (1:2, 2, 95) = (/    0.1030,    0.4980/)   !   O5 -
  xray_PEenergyRange (1:2, 3, 95) = (/    0.4980,    0.8280/)   !      - N5
  xray_PEenergyRange (1:2, 4, 95) = (/    0.8280,    3.8870/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 95) = (/    3.8870,    4.6670/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 95) = (/    4.6670,   18.5190/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 95) = (/   18.5190,   22.9580/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 95) = (/   22.9580,   23.8120/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 95) = (/   23.8120,  124.9900/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 95) = (/  124.9900,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 95) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 96) = (/    0.0100,    0.1000/)   !      - O5
  xray_PEenergyRange (1:2, 2, 96) = (/    0.1000,    0.4980/)   !   O5 -
  xray_PEenergyRange (1:2, 3, 96) = (/    0.4980,    0.8530/)   !      - N5
  xray_PEenergyRange (1:2, 4, 96) = (/    0.8530,    3.9710/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 96) = (/    3.9710,    4.7970/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 96) = (/    4.7970,   18.9820/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 96) = (/   18.9820,   23.6630/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 96) = (/   23.6630,   24.5350/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 96) = (/   24.5350,  128.2530/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 96) = (/  128.2530,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 96) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 97) = (/    0.0100,    0.1000/)   !      - O5
  xray_PEenergyRange (1:2, 2, 97) = (/    0.1000,    0.5310/)   !   O5 -
  xray_PEenergyRange (1:2, 3, 97) = (/    0.5310,    0.8770/)   !      - N5
  xray_PEenergyRange (1:2, 4, 97) = (/    0.8770,    4.1320/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 97) = (/    4.1320,    4.9770/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 97) = (/    4.9770,   19.4520/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 97) = (/   19.4520,   24.3850/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 97) = (/   24.3850,   25.2750/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 97) = (/   25.2750,  131.5900/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 97) = (/  131.5900,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 97) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 98) = (/    0.0100,    0.1000/)   !      - O5
  xray_PEenergyRange (1:2, 2, 98) = (/    0.1000,    0.5480/)   !   O5 -
  xray_PEenergyRange (1:2, 3, 98) = (/    0.5480,    0.9020/)   !      - N5
  xray_PEenergyRange (1:2, 4, 98) = (/    0.9020,    4.2540/)   !   N5 - M5
  xray_PEenergyRange (1:2, 5, 98) = (/    4.2540,    5.1090/)   !   M5 - M3
  xray_PEenergyRange (1:2, 6, 98) = (/    5.1090,   19.9290/)   !   M3 - L3
  xray_PEenergyRange (1:2, 7, 98) = (/   19.9290,   25.1250/)   !   L3 - L2
  xray_PEenergyRange (1:2, 8, 98) = (/   25.1250,   26.0300/)   !   L2 - L1
  xray_PEenergyRange (1:2, 9, 98) = (/   26.0300,  135.0050/)   !   L1 - K
  xray_PEenergyRange (1:2,10, 98) = (/  135.0050,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,11, 98) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1, 99) = (/    0.0100,    0.9270/)   !      - N5
  xray_PEenergyRange (1:2, 2, 99) = (/    0.9270,    4.3780/)   !   N5 - M5
  xray_PEenergyRange (1:2, 3, 99) = (/    4.3780,    4.6300/)   !   M5 - M4
  xray_PEenergyRange (1:2, 4, 99) = (/    4.6300,    5.2590/)   !   M4 - M3
  xray_PEenergyRange (1:2, 5, 99) = (/    5.2590,    6.5740/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6, 99) = (/    6.5740,    6.9770/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7, 99) = (/    6.9770,   20.4140/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8, 99) = (/   20.4140,   26.0200/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9, 99) = (/   26.0200,   26.9000/)   !   L2 - L1
  xray_PEenergyRange (1:2,10, 99) = (/   26.9000,  139.4900/)   !   L1 - K
  xray_PEenergyRange (1:2,11, 99) = (/  139.4900,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12, 99) = (/  500.0000,10000.0000/)   !

  xray_PEenergyRange (1:2, 1,100) = (/    0.0100,    0.9520/)   !      - N5
  xray_PEenergyRange (1:2, 2,100) = (/    0.9520,    4.4980/)   !   N5 - M5
  xray_PEenergyRange (1:2, 3,100) = (/    4.4980,    4.7660/)   !   M5 - M4
  xray_PEenergyRange (1:2, 4,100) = (/    4.7660,    5.3970/)   !   M4 - M3
  xray_PEenergyRange (1:2, 5,100) = (/    5.3970,    6.7930/)   !   M3 - M2
  xray_PEenergyRange (1:2, 6,100) = (/    6.7930,    7.2050/)   !   M2 - M1
  xray_PEenergyRange (1:2, 7,100) = (/    7.2050,   20.9070/)   !   M1 - L3
  xray_PEenergyRange (1:2, 8,100) = (/   20.9070,   26.8100/)   !   L3 - L2
  xray_PEenergyRange (1:2, 9,100) = (/   26.8100,   27.7000/)   !   L2 - L1
  xray_PEenergyRange (1:2,10,100) = (/   27.7000,  143.0900/)   !   L1 - K
  xray_PEenergyRange (1:2,11,100) = (/  143.0900,  500.0000/)   !    K -
  xray_PEenergyRange (1:2,12,100) = (/  500.0000,10000.0000/)   !
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setPEenergyRangeAtomsZ100
