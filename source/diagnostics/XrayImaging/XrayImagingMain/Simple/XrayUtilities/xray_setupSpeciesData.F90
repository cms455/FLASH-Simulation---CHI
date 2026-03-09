!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_setupSpeciesData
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use Multispecies_interface,  ONLY : Multispecies_getProperty
  
  use XrayImaging_data,        ONLY : xray_detectors,               &
                                      xray_detectorsAreSetup,       &
                                      xray_numberOfDetectors,       &
                                      xray_speciesAtomicAvalues,    &
                                      xray_speciesAtomicMFractions, &
                                      xray_speciesAtomicNFractions, &
                                      xray_speciesAtomicZvalues,    &
                                      xray_speciesColdOpacities,    &
                                      xray_speciesMaxAtoms,         &
                                      xray_speciesNumberOfAtoms,    &
                                      xray_speciesNumberOfSpecies

  use xray_interface,          ONLY : xray_atomicOpacity

  implicit none

#include "Multispecies.h"
#include "Flash.h"

  integer :: atom
  integer :: detector
  integer :: energyLevels
  integer :: indexMultispecies
  integer :: level
  integer :: nAtoms
  integer :: species
  integer :: Zvalue

  real    :: Avalue
  real    :: energyXrays
  real    :: mFraction, nFraction, eFraction
  real    :: opacityAtom, opacitySpecies
!
!
!     ...Check, if the detectors are set up.
!
!
  if (.not.xray_detectorsAreSetup) then
       call Driver_abortFlash ("xray_setupSpeciesData: Detectors are not set up!")
  end if
!
!
!     ...Calculate preliminary data.
!
!
  xray_speciesMaxAtoms = 0
  xray_speciesNumberOfSpecies = NSPECIES

  if (xray_speciesNumberOfSpecies < 1) then
      call Driver_abortFlash ("xray_setupSpeciesData: No species present!")
  end if

  do species = 1, NSPECIES
     indexMultispecies = SPECIES_BEGIN + species - 1
     call Multispecies_getProperty (indexMultispecies, MS_NUMELEMS, nAtoms)
     xray_speciesMaxAtoms = max (xray_speciesMaxAtoms, nAtoms)
  end do
!
!
!     ...We have calculated locally the maximum number of atoms present between
!        all species. If this number is larger than MS_MAXELEMS, then the user
!        must resetup the code with the proper MS_MAXELEMS value to accommodate
!        all atomic data.
!
!
  if (xray_speciesMaxAtoms > MS_MAXELEMS) then
      write (*,*) ' xray_speciesMaxAtoms, MS_MAXELEMS = ', xray_speciesMaxAtoms, MS_MAXELEMS
      call Driver_abortFlash ("xray_setupSpeciesData: Max # of atoms per species is larger than MS_MAXELEMS!")
  end if
!
!
!     ...Allocate the local arrays.
!
!
  allocate (xray_speciesNumberOfAtoms    (1:xray_speciesNumberOfSpecies))
  allocate (xray_speciesColdOpacities    (1:xray_speciesNumberOfSpecies, 1:xray_numberOfDetectors)     )

  allocate (xray_speciesAtomicAvalues    (1:MS_MAXELEMS, 1:xray_speciesNumberOfSpecies))
  allocate (xray_speciesAtomicZvalues    (1:MS_MAXELEMS, 1:xray_speciesNumberOfSpecies))
  allocate (xray_speciesAtomicMFractions (1:MS_MAXELEMS, 1:xray_speciesNumberOfSpecies))
  allocate (xray_speciesAtomicNFractions (1:MS_MAXELEMS, 1:xray_speciesNumberOfSpecies))
!
!
!     ...Fill species data into arrays.
!
!
  do species = 1, NSPECIES
     indexMultispecies = SPECIES_BEGIN + species - 1
     call Multispecies_getProperty (indexMultispecies, MS_NUMELEMS,  xray_speciesNumberOfAtoms      (species))
     call Multispecies_getProperty (indexMultispecies, MS_AELEMS,    xray_speciesAtomicAvalues    (:,species))
     call Multispecies_getProperty (indexMultispecies, MS_ZELEMS,    xray_speciesAtomicZvalues    (:,species))
     call Multispecies_getProperty (indexMultispecies, MS_FRACTIONS, xray_speciesAtomicNFractions (:,species))
  end do
!
!
!     ...Catch any bad data at this point.
!
!  
  do species = 1, NSPECIES

     nAtoms = xray_speciesNumberOfAtoms (species)

     if (nAtoms < 1) then
         write (*,*) ' Species ID , number of Atoms = ',species, nAtoms
         call Driver_abortFlash ("xray_setupSpeciesData: The number of atoms per species must be  > 0!")
     end if

     do atom = 1,nAtoms

        Avalue    = xray_speciesAtomicAvalues    (atom,species)
        Zvalue    = xray_speciesAtomicZvalues    (atom,species)
        nFraction = xray_speciesAtomicNFractions (atom,species)

        if (Avalue <= 0.0) then
            write (*,*) ' Species ID , Atom ID, A value = ',species, atom, Avalue
            call Driver_abortFlash ("xray_setupSpeciesData: A values must be > 0!")
        end if

        if (Zvalue < 1 .or. Zvalue > 100) then
            write (*,*) ' Species ID , Atom ID, Z value = ',species, atom, Zvalue
            call Driver_abortFlash ("xray_setupSpeciesData: Z values must be in range [1-100]!")
        end if

        if (nFraction <= 0.0 .or. nFraction > 1.0) then
            write (*,*) ' Species ID , Atom ID, number Fraction = ',species, atom, nFraction
            call Driver_abortFlash ("xray_setupSpeciesData: Number fractions must be in range (0-1]!")
        end if

     end do
  end do
!
!
!     ...Calculate the atomic mass fractions for each species.
!
!  
  do species = 1, NSPECIES

     nAtoms = xray_speciesNumberOfAtoms (species)

     do atom = 1,nAtoms
        Avalue    = xray_speciesAtomicAvalues    (atom,species)
        nFraction = xray_speciesAtomicNFractions (atom,species)
        xray_speciesAtomicMFractions (atom,species) = nFraction * Avalue
     end do

     xray_speciesAtomicMFractions (1:nAtoms,species) = xray_speciesAtomicMFractions (1:nAtoms,species) &
                                                / sum (xray_speciesAtomicMFractions (1:nAtoms,species))
  end do
!
!
!     ...Calculate the species cold opacities for all detectors using the species atomic
!        mass fractions. For each detector, loop over all X-ray energy levels and consider
!        their energy fraction to the overall opacity.
!
!
  do detector = 1, xray_numberOfDetectors
     energyLevels = xray_detectors (detector) % energyLevelCount

     do species = 1, NSPECIES
        nAtoms = xray_speciesNumberOfAtoms (species)

        opacitySpecies = 0.0

        do atom = 1,nAtoms
           Zvalue    = xray_speciesAtomicZvalues    (atom,species)
           mFraction = xray_speciesAtomicMFractions (atom,species)

           do level = 1, energyLevels
              energyXrays = xray_detectors (detector) % energyLevels    (level)
              eFraction   = xray_detectors (detector) % energyFractions (level)
              call xray_atomicOpacity (Zvalue, energyXrays, opacityAtom)
              opacitySpecies = opacitySpecies + mFraction * eFraction * opacityAtom
           end do
        end do

        xray_speciesColdOpacities (species, detector) = opacitySpecies

     end do
  end do
!
!
!     ...Ready!
!
!
  return
end subroutine xray_setupSpeciesData
