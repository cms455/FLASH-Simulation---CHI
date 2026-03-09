!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_initBiggsLighthill
!!
!! NAME
!!
!!  xray_initBiggsLighthill
!!
!! SYNOPSIS
!!
!!  call xray_initBiggsLighthill ()
!!
!! DESCRIPTION
!!
!!  Inititalizes the Biggs Lighthill opacity section of the X-ray imaging unit.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_initBiggsLighthill ()

  use Driver_interface,         ONLY : Driver_abortFlash

  use XrayImaging_Data,         ONLY : xray_totalAtomicElements
                                  
  use xray_BiggsLighthillData,  ONLY : xray_Aij4,          &
                                       xray_Jmax,          &
                                       xray_PEenergyRange
                                  
  use xray_interface,           ONLY : xray_setPEcoeffsAij4,  &
                                       xray_setPEarrayJmax,   &
                                       xray_setPEenergyRange

  implicit none

  integer :: maxJmax
  integer :: status
!
!
!   ...Allocate the Biggs Lighthill arrays:
!
!           1) j-index delimiter array
!                  load the j-index delimiter array -> determine overall maximum
!           2) photoelectric cross section A(i,j,4) coefficient array
!           3) photoelectronic energy range array
!
!
  allocate (xray_Jmax (1:xray_totalAtomicElements), stat = status)

  if (status > 0) then
      call Driver_abortFlash ('[xray_initBiggsLighthill] ERROR: xray_Jmax () allocate failed')
  end if

  call xray_setPEarrayJmax ()

  maxJmax = maxval (xray_Jmax)

  allocate (xray_Aij4 (1:4,1:maxJmax,1:xray_totalAtomicElements), stat = status)

  if (status > 0) then
      call Driver_abortFlash ('[xray_initBiggsLighthill] ERROR: xray_Aij4 () allocate failed')
  end if

  allocate (xray_PEenergyRange (1:2,1:maxJmax,1:xray_totalAtomicElements), stat = status)

  if (status > 0) then
      call Driver_abortFlash ('[xray_initBiggsLighthill] ERROR: xray_PEenergyRange () allocate failed')
  end if
!
!
!   ...Load the rest of the data into the arrays.
!
!
  call xray_setPEcoeffsAij4  ()
  call xray_setPEenergyRange ()
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_initBiggsLighthill
