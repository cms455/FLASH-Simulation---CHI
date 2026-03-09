!!****if* source/diagnostics/XrayImaging/localAPI/xray_createXrays2DCyl3D
!!
!! NAME
!!
!!  xray_createXrays2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_createXrays2DCyl3D (integer, intent (in) :: blockCount,
!!                                integer, intent (in) :: blockList (:),
!!                                real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates 3D X-rays and places them in their initial 2D cylindrical blocks for 2D cylindrical
!!  geometries. On exit, all X-rays hitting the 2D cylindrical domain boundary have been generated
!!  for the current processor. Their block ID's are not ordered. Each X-ray will originate from
!!  the SAME detector. The X-ray attenuation will also be initialized here.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!***

subroutine xray_createXrays2DCyl3D (blockCount, blockList, timeSimulation)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeSimulation

  return
end subroutine xray_createXrays2DCyl3D
