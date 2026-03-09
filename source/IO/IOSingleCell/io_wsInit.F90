!!****if* source/IO/IOSingleCell/io_wsInit
!!
!! NAME
!!
!!  io_wsInit
!!
!! SYNOPSIS
!!
!!  call io_wsInit()
!!
!! DESCRIPTION
!!
!!  Initialize private data of the IOSingleCell subunit
!!
!! ARGUMENTS
!!
!!   No arguments
!!
!!
!!
!!***

#include "constants.h"

subroutine io_wsInit()

  use Driver_interface, ONLY : Driver_getMype, Driver_getNumProcs, Driver_getComm
  use PhysicalConstants_interface, ONLY: PhysicalConstants_get

  use io_wsData, ONLY : io_globalComm, io_globalMe, io_globalNumProcs
  use io_wsData, ONLY : io_meshComm, io_meshMe, io_meshNumProcs
  use io_wsData, ONLY : io_meshAcrossComm, io_meshAcrossMe, io_meshAcrossNumProcs

  use io_wsData, ONLY : io_wsDoLuminosity

  use io_wsData, ONLY : io_wsSpeedlt

  use io_wsData, ONLY : io_wsGcMaskSize, io_wsGcMask

  implicit none


  io_wsDoLuminosity = .TRUE.
  call Driver_getMype(GLOBAL_COMM, io_globalMe)
  call Driver_getNumProcs(GLOBAL_COMM, io_globalNumProcs)
  call Driver_getComm(GLOBAL_COMM, io_globalComm)

  call Driver_getMype(MESH_COMM, io_meshMe)
  call Driver_getNumProcs(MESH_COMM, io_meshNumProcs)
  call Driver_getComm(MESH_COMM, io_meshComm)

  call Driver_getMype(MESH_ACROSS_COMM, io_meshAcrossMe)
  call Driver_getNumProcs(MESH_ACROSS_COMM, io_meshAcrossNumProcs)
  call Driver_getComm(MESH_ACROSS_COMM, io_meshAcrossComm)

  call PhysicalConstants_get("speed of light", io_wsSpeedlt)


end subroutine io_wsInit
