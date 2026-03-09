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
  use IO_interface, ONLY : IO_getScalar
  implicit none

#include "constants.h"
#include "Flash.h"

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

end subroutine Circuit_init
