!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_writeCompletePEdata
!!
!! NAME
!!
!!  xray_writeCompletePEdata
!!
!! SYNOPSIS
!!
!!  call xray_writeCompletePEdata ()
!!
!! DESCRIPTION
!!
!!  This routine writes all the current atomic elements data for determining the photoelectric cross
!!  sections to a specific file. The routine is meant for checking purpose only.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_writeCompletePEdata ()

  use XrayImaging_Data,         ONLY : xray_atomName,            &
                                       xray_totalAtomicElements

  use xray_BiggsLighthillData,  ONLY : xray_Aij4,          &
                                       xray_Jmax,          &
                                       xray_PEenergyRange

  use Driver_interface,         ONLY : Driver_abortFlash

  implicit none

  integer :: fileUnit, ut_getFreeFileUnit
  integer :: j,Z
  integer :: jmax
!
!
!   ...Do the printout.
!
!
  fileUnit = ut_getFreeFileUnit ()

  open (unit = fileUnit, &
        file = "Biggs_and_Lighthill_PE_data.txt", &
        form = 'formatted')

  write (fileUnit,*)
  write (fileUnit,*) '   Biggs & Lighthill Elements Photoelectron Cross Section Data'
  write (fileUnit,*) '   ==========================================================='
  write (fileUnit,*)

  do Z = 1,xray_totalAtomicElements

     write (fileUnit,*)
     write (fileUnit,'(2X,I3,2X,A12)')       Z, xray_atomName (Z)
     write (fileUnit,'(4X,A1,      6X,A5,3X,   3X,A6,2X,  4(1X,A9,1X))') &
                          'J',       'START',   'FINISH','A (I,J,1)','A (I,J,2)','A (I,J,3)','A (I,J,4)'
     write (fileUnit,*) '   ---------------------------------------------------------------------'

     jmax = xray_Jmax (Z)

     do j = 1,jmax
        write (fileUnit,'(3X,I2,   2(1X,F10.4,1X),                 4(1X,ES10.3))') &
                              j,   xray_PEenergyRange (1:2,j,Z),   xray_Aij4 (1:4,j,Z)
     end do

  end do

  close (fileUnit)
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_writeCompletePEdata
