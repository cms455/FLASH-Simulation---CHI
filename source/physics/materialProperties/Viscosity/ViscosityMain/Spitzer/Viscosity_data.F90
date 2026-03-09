!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/Viscosity_data
!!
!! NAME
!!
!!  Viscosity_data
!!
!! SYNOPSIS
!!
!!  use Viscosity_data
!!
!! DESCRIPTION
!!
!!  Stores the local data for the viscosity implementation.
!!
!!
!!***
Module Viscosity_data

  use visc_commonData, ONLY: visc_useViscosity, visc_meshMe
  use visc_commonData, ONLY: visc_mele, visc_boltz, visc_hbar, visc_navo, visc_qele
  use visc_commonData, ONLY: visc_mpro
  !includes the following:
  ! real, save :: visc_mele  ! Electron mass (grams)
  ! real, save :: visc_mpro  ! Proton mass (grams)
  ! real, save :: visc_boltz ! Boltzmann constant (ergs/K)
  ! real, save :: visc_hbar  ! Planck's constant over 2 PI (erg*s)
  ! real, save :: visc_qele  ! Proton charge (esu)


  implicit none

  integer, save :: visc_whichCoefficientIsConst
  real, save :: visc_diffNu, visc_diffMu
! The following three are currently not used in the Constant
! Viscosity implementation.
  real, save :: viscTempLow, viscTempHigh
  real, save :: viscSuppressFactor 

end Module Viscosity_data
