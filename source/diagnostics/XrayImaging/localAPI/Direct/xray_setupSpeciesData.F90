!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_setupSpeciesData
!!
!! NAME
!!
!!  xray_setupSpeciesData
!!
!! SYNOPSIS
!!
!!  call xray_setupSpeciesData ()
!!
!! DESCRIPTION
!!
!!  Sets up the current simulation species data to be used locally for the X-ray imaging unit.
!!  The resulting tables will contain info regarding number fractions and atomic numbers of all
!!  atomic elements present for each species used. The following tables are allocated and
!!  populated:
!!
!!    xray_speciesMaxAtoms               = maximum number of atoms per species
!!    xray_speciesNumberOfSpecies        = NSPIECES
!!    xray_speciesNumberOfAtoms    (i)   = number of atoms for i-th species
!!    xray_speciesAtomicAvalues    (k,i) = k-th atomic A value for i-th species
!!    xray_speciesAtomicZvalues    (k,i) = k-th atomic Z value for i-th species
!!    xray_speciesAtomicMFractions (k,i) = k-th atomic mass fraction for i-th species
!!    xray_speciesAtomicNFractions (k,i) = k-th atomic number fraction for i-th species
!!    xray_speciesColdOpacities    (i,d) = i-th species cold opacity for d-th detector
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

subroutine xray_setupSpeciesData ()

  implicit none

  return
end subroutine xray_setupSpeciesData
