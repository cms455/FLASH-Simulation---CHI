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

    character(len=MAX_STRING_LENGTH) :: fName
    real, intent(IN) :: stime, Vt

    logical :: fExists  
    integer :: fUnit
    integer :: ut_getFreeFileUnit
    logical, save :: firstCall = .true.

    if (circ_meshMe == MASTER_PE) then
        inquire(file=fName, exist=fExists)
        fUnit = ut_getFreeFileUnit()
    endif
    if (firstCall) then
        firstCall = .false.
        if (circ_meshMe == MASTER_PE) then
            open(unit=fUnit,file=fName,position='APPEND')
            write(fUnit,*) "# time (ns)               current (MA)              Vt (V) "
            close(fUnit)
        endif
    endif
    if (circ_meshMe == MASTER_PE) then
        open(unit=fUnit,file=fName,position='APPEND')
        write(fUnit,11) stime, circ_IloadOld, Vt
        close(fUnit)
    end if

    10   format (2x,50(a25, :, 1X))
    11   format (1x, 50(es25.18, :, 1x))
end subroutine circ_writeOutput
