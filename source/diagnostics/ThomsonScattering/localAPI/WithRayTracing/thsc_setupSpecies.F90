!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_setupSpecies
!!
!! NAME
!!
!!  thsc_setupSpecies
!!
!! SYNOPSIS
!!
!!  call thsc_setupSpecies ()
!!
!! DESCRIPTION
!!
!!  Sets up the current simulation species data to be used locally for the Thomson scattering unit.
!!  The resulting tables will contain info regarding number fractions and atomic numbers of all
!!  atomic elements present for each species used. The following tables are allocated and populated:
!!
!!    thsc_speciesMaxAtoms               = maximum number of atoms per species
!!    thsc_speciesNumberOfSpecies        = NSPIECES
!!    thsc_speciesNumberOfAtoms    (i)   = number of atoms for i-th species
!!    thsc_speciesAtomicAvalues    (k,i) = k-th atomic A value for i-th species
!!    thsc_speciesAtomicZvalues    (k,i) = k-th atomic Z value for i-th species
!!    thsc_speciesAtomicMFractions (k,i) = k-th atomic mass fraction for i-th species
!!    thsc_speciesAtomicNFractions (k,i) = k-th atomic number fraction for i-th species
!! 
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  none
!!
!!***

subroutine thsc_setupSpecies ()

  implicit none

  return
end subroutine thsc_setupSpecies
