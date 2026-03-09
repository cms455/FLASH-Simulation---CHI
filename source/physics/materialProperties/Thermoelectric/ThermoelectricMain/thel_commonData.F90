!!****if* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/thel_commonData
!!
!! NAME
!!
!!  thel_commonData
!!
!! SYNOPSIS
!!
!!  use thel_commonData
!!
!! DESCRIPTION
!!
!!  Private local data that is common to all Thermoelectric implementations
!!
!!
!!***

Module thel_commonData

  implicit none

  integer, save::  thel_meshMe

  ! Storage for some physical constants:
  real, save :: thel_mele  ! Electron mass (grams)
  real, save :: thel_boltz ! Boltzmann constant (ergs/K)
  real, save :: thel_qele  ! Proton charge (esu)
  real, save :: thel_navo  ! Avogadros number
  real, save :: thel_c     ! speed of light (cm/s)
  
end Module thel_commonData
