!!****if* source/physics/sourceTerms/Circuit/CircuitMain/CESZAR/Circuit_init
!!
!! NAME
!!
!!  Circuit_init
!!
!! SYNOPSIS
!!
!!  Circuit_init()
!!
!! DESCRIPTION
!!
!!  Initializes all the data specified in Circuit_data
!!
!!***

subroutine Circuit_init()
  use Circuit_data
  use Runtimeparameters_interface, ONLY: RuntimeParameters_get
  use Driver_data, ONLY : dr_simTime
  use IO_interface, ONLY : IO_getScalar
  implicit none

#include "constants.h"
#include "Flash.h"

  character(len=MAX_STRING_LENGTH) :: fName
  logical :: fExists  
  integer :: fUnit
  integer :: ut_getFreeFileUnit

  call circ_commonInit()

  call RuntimeParameters_get("circ_CESZAR_V0", circ_CESZAR_V0)

  !! Initialize some circuit parameters

  if (circ_restart) then

    call IO_getScalar("circ_Istack", circ_IstackNew)
    call IO_getScalar("circ_flux", circ_fluxOld)
    call IO_getScalar("circ_Vc", circ_VcOld)
    circ_IstackOld = circ_IstackNew

  else

    circ_IstackOld = 0.
    circ_IstackNew = 0.
    circ_fluxOld = 0.
    circ_VcOld = 0.

  end if
  if (circ_meshMe == MASTER_PE) then
    fName = "circuit.dat"
    inquire(file=fName, exist=fExists)
    fUnit = ut_getFreeFileUnit()
    open(unit=fUnit,file=fName,position='APPEND')
    if (circ_restart) then
       write(fUnit,*) '# simulation restarted'
    else
       if (circ_useFluxVtMethod) then
          write(fUnit,10) "# time (s)                ",&
                          "load current (A)          ",&    
                          "stack current (A)         ",&
                          "cap. voltage (V)          ",&
                          "mag. flux (T*m^2)        "
       else
          write(fUnit,10) "# time (s)                ",&
                          "load current (A)          ",&    
                          "stack current (A)         ",&
                          "cap. voltage (V)          ",&
                          "Emag term (J/A)          "
       endif
    endif
    write(fUnit,11) dr_simTime, circ_IloadOld, circ_IstackOld, circ_VcOld, circ_fluxOld
    close(fUnit)
 endif

10   format (2x,50(a25, :, 1X))
11   format (1x, 50(es25.18, :, 1x))

end subroutine Circuit_init
