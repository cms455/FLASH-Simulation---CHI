!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/Circuit_data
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


  real, save :: circ_VcOld
  real, save :: circ_IstackOld
  real, allocatable, save :: circ_timeArray(:), circ_voltArray(:)

  character(len = MAX_STRING_LENGTH), save  :: circ_voltFile


end module Circuit_data
