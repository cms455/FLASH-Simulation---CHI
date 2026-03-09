!!****if* source/physics/sourceTerms/Circuit/CircuitMain/FileInput/Circuit_data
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
!!  
!!***

Module Circuit_data
  use circ_commonData

  implicit none

#include "constants.h"


  real, allocatable, save :: circ_timeArray(:), circ_currArray(:)

  character(len = MAX_STRING_LENGTH), save  :: circ_currFile
  logical, save :: circ_calcPower

end module Circuit_data
