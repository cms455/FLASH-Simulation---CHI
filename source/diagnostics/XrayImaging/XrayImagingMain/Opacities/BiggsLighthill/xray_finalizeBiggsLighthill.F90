!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_finalizeBiggsLighthill
!!
!! NAME
!!
!!  xray_finalizeBiggsLighthill
!!
!! SYNOPSIS
!!
!!  call xray_finalizeBiggsLighthill ()
!!
!! DESCRIPTION
!!
!!  Finalizes the Biggs Lighthill opacity section of the X-ray imaging unit.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_finalizeBiggsLighthill ()

  use xray_BiggsLighthillData,  ONLY : xray_Aij4,          &
                                       xray_Jmax,          &
                                       xray_PEenergyRange
  implicit none
!
!
!   ...Deallocate the arrays.
!
!
  if (allocated (xray_Aij4)         ) deallocate (xray_Aij4)
  if (allocated (xray_Jmax)         ) deallocate (xray_Jmax)
  if (allocated (xray_PEenergyRange)) deallocate (xray_PEenergyRange)
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_finalizeBiggsLighthill
