!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Species/thsc_cellAtomNumberFractions
!!
!! NAME
!!
!!  thsc_cellAtomNumberFractions
!!
!! SYNOPSIS
!!
!!  call thsc_cellAtomNumberFractions (real (in)  :: cellState  (:)
!!                                     real (out) :: cellAtomNF (:))
!!
!! DESCRIPTION
!!
!!  Calculates from the supplied cell state vector species info (mass fraction of each species)
!!  and from the stored species info, the number fractions of each unique atomic element present
!!  in the cell.
!! 
!!  Procedure:
!!
!!  Using the species mass number As (g/mole) and the species mass fraction mf, the number of that
!!  particular species in a cell is:
!!
!!               number of species in cell (moles) = rho * V * mf / As
!!
!!  where rho is the species mass density (g/cm^3) and V is the cells volume (cm^3). The total
!!  number of species in moles is the sum of the above quantity over all species present in
!!  the cell:
!!
!!         total number of species in cell (moles) = sum (species) rho * V * mf / As
!!
!!  The number fraction of a particular species is thus (after the constant rho * V cancels out):
!!
!!              number fraction of species in cell = [mf/As] / [sum (species) mf/As]
!!
!!  Together with the individual atom number fractions for each species, the number fractions
!!  for each atom present in the cell can be calculated as the sum of all species number fractions
!!  times the atomic number fractions.
!!
!! ARGUMENTS
!!
!!  cellState  : the cell state vector
!!  cellAtomNF : the cell atomic number fraction vector
!!
!! NOTES
!!
!!  Only the species part of the cell state vector is important here. The cell's atomic number
!!  fractions should all add up to 1. The dimension of the supplied cell atomic number fraction
!!  vector should be equal or larger than the total number of unique atoms present in the
!!  simulation. The location of each atom type in cell atomic number fraction vector corresponds
!!  to the established unique atomic A and Z value vectors via the species -> unique atoms map.
!!
!!***

subroutine thsc_cellAtomNumberFractions (cellState, cellAtomNF)

  use Driver_interface,        ONLY : Driver_abortFlash
  
  use ThomsonScattering_data,  ONLY : thsc_numberOfAtoms,           &
                                      thsc_speciesAtomicNFractions, &
                                      thsc_speciesAvaluesInverse,   &
                                      thsc_speciesNumberOfAtoms,    &
                                      thsc_speciesUniqueAtoms

  implicit none

#include "Multispecies.h"
#include "Flash.h"

  real, intent (in)  :: cellState  (:)
  real, intent (out) :: cellAtomNF (:)

  integer :: atom
  integer :: nAtoms
  integer :: species
  integer :: uniqueAtomIndex

  real    :: atomNF
  real    :: speciesAinv, speciesMF, speciesNF
  real    :: speciesNumber, speciesTotalNumber, speciesTotalNumberInv
!
!
!     ...Check dimension of supplied cell atomic number fraction vector.
!
!
  if (size (cellAtomNF) < thsc_numberOfAtoms) then
      call Driver_abortFlash ("thsc_cellAtomNumberFractions: cell atomic number fraction vector too small!")
  end if
!
!
!     ...Calculate the (relative) total number of species present and its inverse.
!
!  
  speciesTotalNumber = 0.0

  do species = 1, NSPECIES
     speciesMF   = cellState (SPECIES_BEGIN + species - 1)
     speciesAinv = thsc_speciesAvaluesInverse (species)
     speciesTotalNumber = speciesTotalNumber + speciesMF * speciesAinv
  end do

  speciesTotalNumberInv = 1.0 / speciesTotalNumber
!
!
!     ...Calculate the unique atomic number fractions from the species number fractions
!        and the stored individual species atoms number fractions.
!
!  
  cellAtomNF (1:thsc_numberOfAtoms) = 0.0

  do species = 1, NSPECIES

     speciesMF     = cellState (SPECIES_BEGIN + species - 1)
     speciesAinv   = thsc_speciesAvaluesInverse (species)
     speciesNumber = speciesMF * speciesAinv
     speciesNF     = speciesNumber * speciesTotalNumberInv

     nAtoms = thsc_speciesNumberOfAtoms (species)

     do atom = 1,nAtoms

        atomNF = thsc_speciesAtomicNFractions (atom,species)
        uniqueAtomIndex = thsc_speciesUniqueAtoms (atom,species)
        cellAtomNF (uniqueAtomIndex) = cellAtomNF (uniqueAtomIndex) + atomNF * speciesNF

     end do
  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_cellAtomNumberFractions
