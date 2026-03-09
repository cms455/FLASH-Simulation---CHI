!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Vacuum/res_vacuum_data
!!
!! NAME
!!
!!  res_vacuum_data
!!
!! SYNOPSIS
!!
!!  use res_vacuum_data
!!
!! DESCRIPTION
!!
!!  Stores the local data for the Vacuum MagneticResistivity implementation.
!!
!!
!!***

Module res_vacuum_data

  implicit none

#include "Flash.h"
#include "constants.h"

  character (len = MAX_STRING_LENGTH), save :: res_vac_vacuumModel

  real, save :: res_vacDensConducting, res_vacDensInsulating
  
end Module res_vacuum_data
