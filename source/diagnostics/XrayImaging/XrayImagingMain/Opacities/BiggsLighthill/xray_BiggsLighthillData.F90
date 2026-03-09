!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Opacities/BiggsLighthill/xray_BiggsLighthillData
!!
!! NAME
!!
!!  xray_BiggsLighthillData
!!
!! SYNOPSIS
!!
!!  use xray_BiggsLighthillData
!!
!! DESCRIPTION
!!
!!  Defines and stores the local data for the Biggs Lighthill opacities.
!!
!! PARAMETERS
!!
!!  none
!!  
!!***
module xray_BiggsLighthillData
  
  implicit none

  integer,            allocatable, save :: xray_Jmax           (:)
  real,               allocatable, save :: xray_Aij4           (:,:,:)
  real,               allocatable, save :: xray_PEenergyRange  (:,:,:)

end module xray_BiggsLighthillData
