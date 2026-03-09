!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Species/thsc_setupSpecies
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use Multispecies_interface,  ONLY : Multispecies_getProperty
  
  use ThomsonScattering_data,  ONLY : thsc_atomicAvalues,           &
                                      thsc_atomicZvalues,           &
                                      thsc_numberOfAtoms,           &
                                      thsc_numberOfSpecies,         &
                                      thsc_speciesAtomicAvalues,    &
                                      thsc_speciesAtomicNFractions, &
                                      thsc_speciesAtomicZvalues,    &
                                      thsc_speciesAvaluesInverse,   &
                                      thsc_speciesMaxAtoms,         &
                                      thsc_speciesNumberOfAtoms,    &
                                      thsc_speciesUniqueAtoms,      &
                                      thsc_totalAtomicElements

  implicit none

#include "Multispecies.h"
#include "Flash.h"

  integer :: atom
  integer :: indexMultispecies
  integer :: nAtoms
  integer :: species
  integer :: uniqueAtomIndex
  integer :: Zvalue

  real    :: Avalue
  real    :: nFraction
  real    :: speciesAvalue

  integer :: Zused (1:thsc_totalAtomicElements)
!
!
!     ...Calculate preliminary data.
!
!
  thsc_numberOfSpecies = NSPECIES
  thsc_speciesMaxAtoms = 0

  if (thsc_numberOfSpecies < 1) then
      call Driver_abortFlash ("thsc_setupSpecies: No species present!")
  end if

  do species = 1, NSPECIES
     indexMultispecies = SPECIES_BEGIN + species - 1
     call Multispecies_getProperty (indexMultispecies, MS_NUMELEMS, nAtoms)
     thsc_speciesMaxAtoms = max (thsc_speciesMaxAtoms, nAtoms)
  end do

  if (thsc_speciesMaxAtoms > 0) then
     thsc_speciesMaxAtoms = max (thsc_speciesMaxAtoms, MS_MAXELEMS)
  end if
!
!
!     ...Allocate the local arrays.
!
!
  allocate (thsc_speciesNumberOfAtoms                             (1:thsc_numberOfSpecies))
  allocate (thsc_speciesAvaluesInverse                            (1:thsc_numberOfSpecies))
  allocate (thsc_speciesAtomicAvalues    (1:thsc_speciesMaxAtoms,  1:thsc_numberOfSpecies))
  allocate (thsc_speciesAtomicZvalues    (1:thsc_speciesMaxAtoms,  1:thsc_numberOfSpecies))
  allocate (thsc_speciesAtomicNFractions (1:thsc_speciesMaxAtoms,  1:thsc_numberOfSpecies))
!
!
!     ...Fill species data into arrays.
!
!
  do species = 1, NSPECIES
     indexMultispecies = SPECIES_BEGIN + species - 1
     call Multispecies_getProperty (indexMultispecies, MS_NUMELEMS,  thsc_speciesNumberOfAtoms      (species))
     call Multispecies_getProperty (indexMultispecies, MS_AELEMS,    thsc_speciesAtomicAvalues    (:,species))
     call Multispecies_getProperty (indexMultispecies, MS_ZELEMS,    thsc_speciesAtomicZvalues    (:,species))
     call Multispecies_getProperty (indexMultispecies, MS_FRACTIONS, thsc_speciesAtomicNFractions (:,species))
  end do
!
!
!     ...Calculate the species A value (mass number = g/mole) for each species and store
!        its inverse for further use. Catch any bad data at this point.
!
!  
  Zused (:) = 0

  do species = 1, NSPECIES

     nAtoms = thsc_speciesNumberOfAtoms (species)

     if (nAtoms < 1) then
         write (*,*) ' Species ID , number of Atoms = ',species, nAtoms
         call Driver_abortFlash ("thsc_setupSpecies: The number of atoms per species must be  > 0!")
     end if

     speciesAvalue = 0.0

     do atom = 1,nAtoms

        Avalue    = thsc_speciesAtomicAvalues    (atom,species)
        Zvalue    = thsc_speciesAtomicZvalues    (atom,species)
        nFraction = thsc_speciesAtomicNFractions (atom,species)

        if (Avalue <= 0.0) then
            write (*,*) ' Species ID , Atom ID, A value = ',species, atom, Avalue
            call Driver_abortFlash ("thsc_setupSpecies: A values must be > 0!")
        end if

        if (Zvalue < 1 .or. Zvalue > thsc_totalAtomicElements) then
            write (*,*) ' Species ID , Atom ID, Z value = ',species, atom, Zvalue
            call Driver_abortFlash ("thsc_setupSpecies: Z value < 1 or too large!")
        end if

        if (nFraction <= 0.0 .or. nFraction > 1.0) then
            write (*,*) ' Species ID , Atom ID, number Fraction = ',species, atom, nFraction
            call Driver_abortFlash ("thsc_setupSpecies: Number fractions must be in range (0-1]!")
        end if

        Zused (Zvalue) = Zused (Zvalue) + 1
        speciesAvalue  = speciesAvalue + nFraction * Avalue

     end do
     thsc_speciesAvaluesInverse (species) = 1.0 / speciesAvalue
  end do
!
!
!     ...Proceed to establish the unique atom lists. These will be used to determine the
!        number fractions of each atom in a cell during the simulation.
!
!  
  thsc_numberOfAtoms = 0

  do Zvalue = 1, thsc_totalAtomicElements
     if (Zused (Zvalue) > 0) then
         thsc_numberOfAtoms = thsc_numberOfAtoms + 1
         Zused (Zvalue) = thsc_numberOfAtoms
     end if
  end do

  allocate (thsc_atomicAvalues       (1:thsc_numberOfAtoms))
  allocate (thsc_atomicZvalues       (1:thsc_numberOfAtoms))
  allocate (thsc_speciesUniqueAtoms  (1:thsc_speciesMaxAtoms, 1:thsc_numberOfSpecies))

  do species = 1, NSPECIES

     nAtoms = thsc_speciesNumberOfAtoms (species)

     do atom = 1, nAtoms

        Zvalue = thsc_speciesAtomicZvalues (atom,species)
        Avalue = thsc_speciesAtomicAvalues (atom,species)

        uniqueAtomIndex = Zused (Zvalue)

        thsc_atomicAvalues      (uniqueAtomIndex) = Avalue
        thsc_atomicZvalues      (uniqueAtomIndex) = Zvalue
        thsc_speciesUniqueAtoms (atom,   species) = uniqueAtomIndex
     end do
  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupSpecies
