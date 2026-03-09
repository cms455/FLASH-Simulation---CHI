!!****if* source/physics/sourceTerms/Circuit/localAPI/circ_getVoltage
!!
!! NAME
!!  circ_getVoltage
!!
!!
!! SYNOPSIS
!!  circ_getVoltage(real(IN) :: time,
!!                 real(OUT) :: voltage)
!!
!! DESCRIPTION
!! Calculates voltage based on requested time
!!
!! This is a stub.
!!  
!! ARGUMENTS
!!  time - simulation time
!!  voltage - return voltage
!!
!!***

subroutine circ_getVoltage(time, voltage)
  implicit none

  real, intent(in) :: time
  real, intent(out) :: voltage

  voltage = 0.
  return
end subroutine circ_getVoltage  
