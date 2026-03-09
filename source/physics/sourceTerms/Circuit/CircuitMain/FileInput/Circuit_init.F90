!!****if* source/physics/sourceTerms/Circuit/CircuitMain/FileInput/Circuit_init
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
  implicit none

#include "constants.h"
#include "Flash.h"

  call circ_commonInit()

  call RuntimeParameters_get("circ_currFile", circ_currFile)
  call RuntimeParameters_get("circ_calcPower", circ_calcPower)
  circ_Vload = 0.


end subroutine Circuit_init
