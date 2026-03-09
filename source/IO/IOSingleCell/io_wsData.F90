!!****if* source/IO/IOSingleCell/io_wsData
!!
!! NAME
!!  io_wsData
!!
!! SYNOPSIS
!!
!!  use io_wsData
!!
!! DESCRIPTION 
!!  
!!  Module containing private data of the IOSingleCell subunit
!!  
!! 
!!***

#include "Flash.h"

module io_wsData
  implicit none

  integer, save :: io_globalComm, io_globalMe, io_globalNumProcs
  integer, save :: io_meshComm, io_meshMe, io_meshNumProcs
  integer, save :: io_meshAcrossComm, io_meshAcrossMe, io_meshAcrossNumProcs

  logical,save :: io_wsDoLuminosity = .TRUE.

  real,   save :: io_wsSpeedlt

  integer, parameter :: io_wsGcMaskSize=NUNK_VARS
  logical,dimension(io_wsGcMaskSize),save :: io_wsGcMask

end module io_wsData
