!!****if* source/diagnostics/XrayImaging/localAPI/xray_createXrays
!!
!! NAME
!!
!!  xray_createXrays
!!
!! SYNOPSIS
!!
!!  call xray_createXrays (integer, intent (in) :: blockCount,
!!                         integer, intent (in) :: blockList (:),
!!                         real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  X-ray creation routine. This routine calls the appropriate subroutines according to
!!  the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeSimulation : current simulation time
!!
!!***

subroutine xray_createXrays (blockCount, blockList, timeSimulation)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeSimulation

  return
end subroutine xray_createXrays
