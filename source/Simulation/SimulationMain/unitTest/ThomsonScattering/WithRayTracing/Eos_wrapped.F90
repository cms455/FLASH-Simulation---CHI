!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/Eos_wrapped
!! NAME
!!
!!  Eos_wrapped
!! 
!! SYNOPSIS
!!
!!  call Eos_wrapped(  integer(IN) :: mode,
!!                     integer(IN) :: range(HIGH, MDIM),
!!                     integer(IN) :: blockID,
!!            optional,integer(IN) :: gridDataStruct )
!!
!! DESCRIPTION
!!
!!  Just a stub to do nothing.
!!
!!***

subroutine Eos_wrapped (mode,range,blockID, gridDataStruct)

  implicit none

#include "Flash.h"
#include "constants.h"

  integer, intent(in) :: mode
  integer, dimension(2,MDIM), intent(in) :: range
  integer,intent(in) :: blockID
  integer, optional, intent(IN) :: gridDataStruct

  return
end subroutine Eos_wrapped
