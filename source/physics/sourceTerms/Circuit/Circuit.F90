!!****if* source/physics/sourceTerms/Circuit/Circuit
!!
!! NAME
!!
!!  Circuit
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(real(IN) :: dt, 
!!                real(IN) :: stime, 
!!                real(IN) :: vopen )    
!!
!! DESCRIPTION
!!  Calculates the current that is actually delivered to a load
!! in a Zpinch experiment with an open circuit input voltage
!!
!! This is a stub.
!!  
!!
!! ARGUMENTS
!!
!!   dt -- current time step
!!   stime -- current time
!!   vopen  -- current time open circuit voltage input
!!
!! PARAMETERS
!!
!!
!!
!!***

subroutine Circuit(dt, dtOld, stime)
  
  implicit none

  !args
  real, INTENT(in) :: dt, dtOld,  stime

  return
  
end subroutine Circuit
