!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Multitype/res_multitype_data
!!
!! NAME
!!
!!  res_multitype_data
!!
!! SYNOPSIS
!!
!!  use res_multitype_data
!!
!! DESCRIPTION
!!
!!  Stores the local data for the Multitype MagneticResistivity implementation.
!!
!!
!!***

Module res_multitype_data

  implicit none

#include "Flash.h"
#include "constants.h"

  ! character (len = MAX_STRING_LENGTH), save :: res_mt_materialModel
  integer, save :: res_mt_materialMOdel
  
end Module res_multitype_data
