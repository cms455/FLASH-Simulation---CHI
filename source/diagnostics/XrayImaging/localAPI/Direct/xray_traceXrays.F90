!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_traceXrays
!!
!! NAME
!!
!!  xray_traceXrays
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays (integer, intent (in) :: blockCount, 
!!                        integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Follows the collection of all X-rays at this stage through all blocks on the
!!  current processor. This routine calls the appropriate subroutines according to
!!  the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  blockCount : Number of blocks on current processor
!!  blockList  : All block ID numbers
!!
!!***

subroutine xray_traceXrays (blockCount, blockList) 

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine xray_traceXrays
