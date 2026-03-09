!!****if* source/diagnostics/XrayImaging/localAPI/xray_createXrays3DRec
!!
!! NAME
!!
!!  xray_createXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_createXrays3DRec (integer, intent (in) :: blockCount,
!!                              integer, intent (in) :: blockList (:),
!!                              real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates X-rays and places them in their initial blocks for those geometries consisting
!!  formally of 3D rectangular grids (cartesian). On exit, all X-rays hitting the domain boundary
!!  have been generated for the current processor. Their block ID's are not ordered.
!!  Each X-ray will originate from the SAME detector. The X-ray attenuation will also be
!!  initialized here.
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

subroutine xray_createXrays3DRec (blockCount, blockList, timeSimulation)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeSimulation

  return
end subroutine xray_createXrays3DRec
