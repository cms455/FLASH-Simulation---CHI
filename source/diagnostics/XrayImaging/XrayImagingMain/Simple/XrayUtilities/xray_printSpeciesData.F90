!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_printSpeciesData
!!
!! NAME
!!
!!  xray_printSpeciesData
!!
!! SYNOPSIS
!!
!!  call xray_printSpeciesData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the species present to a text file.
!!  The information is written out to a file named <basenm>XrayImagingSpecies.txt, where <basenm>
!!  is the runtime parameter for output file names.
!!
!!***

subroutine xray_printSpeciesData ()

  use XrayImaging_data,  ONLY : xray_atomName,                &
                                xray_baseName,                &
                                xray_globalMe,                &
                                xray_numberOfDetectors,       &
                                xray_speciesAtomicAvalues,    &
                                xray_speciesAtomicMFractions, &
                                xray_speciesAtomicNFractions, &
                                xray_speciesAtomicZvalues,    &
                                xray_speciesColdOpacities,    &
                                xray_speciesMaxAtoms,         &
                                xray_speciesNumberOfAtoms,    &
                                xray_speciesNumberOfSpecies

  implicit none
   
#include "Flash.h"
#include "constants.h"

  character (len = 12               ) :: atName
  character (len = 1                ) :: bar = '|'
  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: atom
  integer :: detector
  integer :: fileUnit
  integer :: nAtoms
  integer :: species
  integer :: ut_getFreeFileUnit
  integer :: Zvalue

  real    :: Avalue
  real    :: MFatom, NFatom
  real    :: opacitySpecies
!
!
!   ...Do the printout only on the master processor.
!
!
  if (xray_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (xray_baseName) // "XrayImagingSpecies.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Print out the species data.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                               SPECIES DATA"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "  Species Nr  |  Atomic Elements |  Z  |    A    | Nr Fractions | Ms Fractions"

  do species = 1, xray_speciesNumberOfSpecies

     write (fileUnit,'(a)') " -------------|------------------|-----|---------|--------------|--------------"

     nAtoms = xray_speciesNumberOfAtoms      (species)
     Avalue = xray_speciesAtomicAvalues    (1,species)
     Zvalue = xray_speciesAtomicZvalues    (1,species)
     MFatom = xray_speciesAtomicMFractions (1,species)
     NFatom = xray_speciesAtomicNFractions (1,species)
     atName = xray_atomName                (Zvalue)

     write (fileUnit,'(i7,7x,   a1,  3x,a12,3x, a1,  1x,i3,1x, a1,  1x,f7.3,1x, a1,  3x,f7.4,4x, a1,  3x,f7.4)')  &
                       species, bar, atName,    bar, Zvalue,   bar, Avalue,     bar, NFatom,     bar, MFatom

     do atom = 2,nAtoms

        Avalue = xray_speciesAtomicAvalues    (atom,species)
        Zvalue = xray_speciesAtomicZvalues    (atom,species)
        MFatom = xray_speciesAtomicMFractions (atom,species)
        NFatom = xray_speciesAtomicNFractions (atom,species)
        atName = xray_atomName                (Zvalue)

        write (fileUnit,'(14x, a1,  3x,a12,3x, a1,  1x,i3,1x, a1,  1x,f7.3,1x, a1,  3x,f7.4,4x, a1,  3x,f7.4)')  &
                               bar, atName,    bar, Zvalue,   bar, Avalue,     bar, NFatom,     bar, MFatom
     end do
  end do
!
!
!     ...Print out the species cold opacities.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                  SPECIES COLD OPACITIES"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "  Detector Nr | Species Nr | Cold Opacity (cm^2/g)"

  do detector = 1, xray_numberOfDetectors

     write (fileUnit,'(a)') " -------------|------------|-----------------------"

     species = 1
     opacitySpecies = xray_speciesColdOpacities (species, detector)

     write (fileUnit,'(5x,i3,6x, a1,  4x,i3,5x, a1,  4x,es12.4)')  &
                       detector, bar, species,  bar, opacitySpecies

     do species = 2, xray_speciesNumberOfSpecies

        opacitySpecies = xray_speciesColdOpacities (species, detector)

        write (fileUnit,'(14x, a1,  4x,i3,5x, a1,  4x,es12.4)')  &
                               bar, species,  bar, opacitySpecies

     end do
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
end subroutine xray_printSpeciesData
