!!****if* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/DaviesWen/Thermoelectric_data
!!
!! NAME
!!  Thermoelectric_data
!!
!! SYNOPSIS
!!  use Thermoelectric_data
!!
!! DESCRIPTION
!!  Stores the local data for the DaviesWen Thermoelectric implementation.
!!
!! ARGUMENTS
!!  No arguments
!!
!!***

#include "Flash.h"

module Thermoelectric_data
  use thel_commonData
  !! Includes the following from thel_commonData:
  !integer, save::  thel_meshMe
  !real, save :: thel_mele  ! Electron mass (grams)
  !real, save :: thel_boltz ! Boltzmann constant (ergs/K)
  !real, save :: thel_qele  ! Proton charge (esu)
  !real, save :: thel_navo  ! Avogadros number
  !real, save :: thel_c     ! speed of light (cm/s)

  implicit none

  ! Storage for additional constants:
#ifdef THEL_UNITTEST
  real, save :: thel_z
  real, save :: thel_chi
#endif

end module Thermoelectric_data
