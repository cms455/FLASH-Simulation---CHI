!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysTrace/xray_blockData2DRec
!!
!! NAME
!!
!!  xray_blockData2DRec
!!
!! SYNOPSIS
!!
!!  call xray_blockData2DRec (integer (in) :: iminBlock,
!!                            integer (in) :: imaxBlock,
!!                            integer (in) :: jminBlock,
!!                            integer (in) :: jmaxBlock,
!!                            real    (in) :: blockData (:,:,:))
!!
!! DESCRIPTION
!!
!!  Computes cell data for one specific block for those geometries consisting formally of
!!  2D rectangular grids (cartesian + cylindrical). The block is specified through its number
!!  ID and the blockData array, which contains the needed data for the block. The following is
!!  computed and stored into specific arrays:
!!
!!     1) the cell boundary indicator
!!     2) the cell attenuation coefficients (in cm^-1)
!!
!!  The necessary arrays for storage must have been allocated before calling this routine.
!!  No checks are done on the passed cell index limits. This is done before calling this
!!  routine.
!!
!! ARGUMENTS
!!
!!  iminBlock : minimum cell i-index limit defining the interior block
!!  imaxBlock : maximum cell i-index limit defining the interior block
!!  jminBlock : minimum cell j-index limit defining the interior block
!!  jmaxBlock : maximum cell j-index limit defining the interior block
!!  blockData : three-dimensional array containing the block data
!!
!! NOTES
!!
!!  All X-rays from the current X-ray batch that will be sent through the current block are
!!  coming from the same detector, hence we can calculate the cell attenuation coefficients
!!  using the species opacities from that specific detector.
!!
!!***

subroutine xray_blockData2DRec (iminBlock, imaxBlock, &
                                jminBlock, jmaxBlock, &
                                blockData             )

  use Driver_interface,  ONLY : Driver_abortFlash

  use XrayImaging_data,  ONLY : xray_cellAttenuationCoeffs,  &
                                xray_cellBoundary,           &
                                xray_speciesColdOpacities,   &
                                xray_speciesNumberOfSpecies, &
                                xray_XraysBatchDetector

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  real,    intent (in) :: blockData (:,:,:)

  integer :: i,j
  integer :: detector
  integer :: species

  real    :: density
  real    :: massFraction
  real    :: opacity
!
!
!     ...Get the boundary indicator and calculate the attenuation coefficient
!        for each cell.
!
!
  detector = xray_XraysBatchDetector

  do j = jminBlock,jmaxBlock
  do i = iminBlock,imaxBlock

     xray_cellBoundary (i,j,1) = blockData (BDRY_VAR,i,j)
     density                   = blockData (DENS_VAR,i,j)

     opacity = 0.0
     do species = 1, xray_speciesNumberOfSpecies
        massFraction = blockData (SPECIES_BEGIN + species - 1,i,j)
        opacity = opacity + massFraction * xray_speciesColdOpacities (species, detector)
     end do

     xray_cellAttenuationCoeffs (i,j,1) = opacity * density

  enddo
  enddo
!
!
!     ...Ready!
!
!
  return
end subroutine xray_blockData2DRec
