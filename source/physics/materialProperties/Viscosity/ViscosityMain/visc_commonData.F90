!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/visc_commonData
!!
!! NAME
!!
!!  visc_commonData
!!
!! SYNOPSIS
!!
!!  use visc_commonData
!!
!! DESCRIPTION
!!
!!  Private local data that is common to all Viscosity implementations
!!
!!
!!***

Module visc_commonData


  implicit none

  logical, save::  visc_useViscosity
  
  integer, save::  visc_meshMe

  ! Storage for some physical constants:
  real, save :: visc_mele  ! Electron mass (grams)
  real, save :: visc_mpro  ! Proton mass (grams)
  real, save :: visc_boltz ! Boltzmann constant (ergs/K)
  real, save :: visc_hbar  ! Planck's constant over 2 PI (erg*s)
  real, save :: visc_qele  ! Proton charge (esu)

  real, save :: visc_navo  ! Avogadros number
  real, save :: visc_c     ! speed of light (cm/s)
  
end Module visc_commonData
