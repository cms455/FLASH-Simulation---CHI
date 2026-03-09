!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_cellAtomNumberFractions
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

  implicit none

  real, intent (in)  :: cellState  (:)
  real, intent (out) :: cellAtomNF (:)

  cellAtomNF (:) = 0.0

  return
end subroutine thsc_cellAtomNumberFractions
