!!****if* source/physics/sourceTerms/Circuit/CircuitMain/circ_writeOutput
!!
!! NAME
!!
!!  circ_writeOutput
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(character(IN) :: fName
!!                   real(IN) :: stime, 
!!                   real(IN) :: Vt)
!!
!! DESCRIPTION
!! writes the circuit.dat output file
!!
!!  
!!
!! ARGUMENTS
!!
!!   fname -- fileName to write output to (circuit.dat typically)
!!   stime -- current time (for step n)
!!   Vt    -- Target Voltage
!! NOTES
!!
!!***
subroutine circ_writeOutput(fName, stime, Vt)
    use Circuit_data

#include "constants.h"

    implicit none

    character(len=MAX_STRING_LENGTH), intent(IN) :: fName
    real, intent(IN) :: stime, Vt

    character(len=MAX_STRING_LENGTH) :: cName
    logical :: fExists  
    integer :: fUnit
    integer :: ut_getFreeFileUnit
    logical, save :: firstCall = .true.
    real :: savedVtVar

  if (circ_meshMe == MASTER_PE) then
    fUnit = ut_getFreeFileUnit()

    cName = "current.dat"
    open(unit=fUnit,file=cName,position='APPEND')
    if (firstCall) then
      write(fUnit,*) "# time (ns)               current (MA)"
    endif
    write(fUnit,*) stime*1.e9, circ_IloadOld/1.e6
    close(fUnit)

    cName = "current_debug.dat"
    open(unit=fUnit,file=cName,position='APPEND')
    if (firstCall) then
      write(fUnit,'(11(a25,1x))') "# time(ns)", "IloadOld(MA)", "IloadNew", "IstackOld", "IstackNew",&
       "VcOld", "VcNew", "fluxOld", "fluxNew", "Vt", "det"
    endif
    write(fUnit,'(11(es25.15,1x))') stime*1.e9, circ_IloadOld/1.e6, circ_IloadNew/1.e6, circ_IstackOld/1.e6,&
     circ_IstackNew/1.e6, circ_VcOld, circ_VcNew, circ_fluxOld, circ_fluxNew, Vt, circ_det
    close(fUnit)
    firstCall = .false.
  end if

end subroutine circ_writeOutput
