!!****if* source/physics/sourceTerms/Circuit/CircuitMain/CESZAR/Circuit_data
!!
!! NAME
!!
!!  Circuit_data
!!
!! SYNOPSIS
!!
!!  use Circuit_data 
!!
!! DESCRIPTION
!!
!!  Stores the local data for the Circuit model data. 
!!  This data is what is updated at each step 
!!  and is what is used to drive the Zpinch simulations
!!  
!!***

Module Circuit_data
  use circ_commonData

  implicit none

#include "constants.h"

  real, save :: circ_IstackOld
  real, save :: circ_IstackNew
  real, save :: circ_VcOld

  real, save :: circ_CESZAR_V0

  !purely for writing circuit.dat
  real, save :: circ_fluxNew
  real, save :: circ_VcNew
  real, save :: circ_det

end module Circuit_data
