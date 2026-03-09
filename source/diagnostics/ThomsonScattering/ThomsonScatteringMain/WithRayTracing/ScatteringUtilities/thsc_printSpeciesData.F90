!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printSpeciesData
!!
!! NAME
!!
!!  thsc_printSpeciesData
!!
!! SYNOPSIS
!!
!!  call thsc_printSpeciesData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the species present to a text file.
!!  The information is written out to a file named <basenm>ThscSpecies.txt, where <basenm>
!!  is the runtime parameter for output file names.
!!
!!***

subroutine thsc_printSpeciesData ()

  use ThomsonScattering_data,  ONLY : thsc_atomicAvalues,           &
                                      thsc_atomicZvalues,           &
                                      thsc_atomName,                &
                                      thsc_baseName,                &
                                      thsc_globalMe,                &
                                      thsc_numberOfAtoms,           &
                                      thsc_numberOfSpecies,         &
                                      thsc_speciesAtomicAvalues,    &
                                      thsc_speciesAtomicNFractions, &
                                      thsc_speciesAtomicZvalues,    &
                                      thsc_speciesMaxAtoms,         &
                                      thsc_speciesNumberOfAtoms,    &
                                      thsc_speciesUniqueAtoms

  implicit none
   
#include "Flash.h"
#include "constants.h"

  character (len = 12               ) :: atName
  character (len = 1                ) :: bar = '|'
  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: atIndx
  integer :: atom
  integer :: fileUnit
  integer :: nAtoms
  integer :: species
  integer :: ut_getFreeFileUnit
  integer :: Zvalue

  real    :: Avalue
  real    :: NFatom
!
!
!   ...Do the printout only on the master processor.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (thsc_baseName) // "ThscSpecies.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Print out the species data.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                               SPECIES DATA"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)')    "  Species Nr  |  Atomic Elements |  Z  |    A    | Nr Fractions | Atomic Unique Index"

  do species = 1, thsc_numberOfSpecies

     write (fileUnit,'(a)') " -------------|------------------|-----|---------|--------------|--------------------"

     nAtoms = thsc_speciesNumberOfAtoms      (species)
     Avalue = thsc_speciesAtomicAvalues    (1,species)
     Zvalue = thsc_speciesAtomicZvalues    (1,species)
     NFatom = thsc_speciesAtomicNFractions (1,species)
     atIndx = thsc_speciesUniqueAtoms      (1,species)
     atName = thsc_atomName                (Zvalue)

     write (fileUnit,'(i7,7x,   a1,  3x,a12,3x, a1,  1x,i3,1x, a1,  1x,f7.3,1x, a1,  3x,f7.4,4x, a1,  3x,i8)')  &
                       species, bar, atName,    bar, Zvalue,   bar, Avalue,     bar, NFatom,     bar, atIndx

     do atom = 2,nAtoms

        Avalue = thsc_speciesAtomicAvalues    (atom,species)
        Zvalue = thsc_speciesAtomicZvalues    (atom,species)
        NFatom = thsc_speciesAtomicNFractions (atom,species)
        atIndx = thsc_speciesUniqueAtoms      (atom,species)
        atName = thsc_atomName                (Zvalue)

        write (fileUnit,'(14x, a1,  3x,a12,3x, a1,  1x,i3,1x, a1,  1x,f7.3,1x, a1,  3x,f7.4,4x, a1,  3x,i8)')  &
                               bar, atName,    bar, Zvalue,   bar, Avalue,     bar, NFatom,     bar, atIndx
     end do
  end do
!
!
!     ...Print out the unique atomic data.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "         UNIQUE ATOMIC DATA"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "  Unique Atom Index  |  Z  |    A"
  write (fileUnit,'(a)') " --------------------|-----|---------"

  do atom = 1, thsc_numberOfAtoms

     Avalue = thsc_atomicAvalues (atom)
     Zvalue = thsc_atomicZvalues (atom)

     write (fileUnit,'(i12,9x,   a1, 1x,i3,1x, a1,  1x,f7.3)') atom, bar, Zvalue, bar, Avalue

  end do
!
!
!   ...Close the printout file.
!
!
  close (fileUnit)
!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_printSpeciesData
