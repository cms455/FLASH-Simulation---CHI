!!****if* source/diagnostics/XrayImaging/localAPI/xray_updateXrays
!!
!! NAME
!!
!!  xray_updateXrays
!!
!! SYNOPSIS
!!
!!  call xray_updateXrays (logical (in) :: doMove)
!!
!! DESCRIPTION
!!
!!  This routine updates the block ID info of the current set of X-rays.
!!  It consists of four stages:
!!
!!                   i) sort X-ray array on old block ID
!!                  ii) move X-ray array to new block ID
!!                 iii) sort X-ray array on new block ID
!!                  iv) extract new block ID info
!!
!!  When it is certain, that the old blockID's are still valid, then
!!  there is the option of calling this routine and having it execute
!!  only steps i) and iv). All nonexistent X-rays will be removed (i.e.
!!  placed at the very end of the X-rays array).
!!
!! ARGUMENTS
!!
!!  doMove : logical keyword to invoke movement of the X-rays (if false -> no move)
!!
!! NOTES
!!
!!***

subroutine xray_updateXrays (doMove)

  implicit none

  logical, intent (in) :: doMove

  return
end subroutine xray_updateXrays
