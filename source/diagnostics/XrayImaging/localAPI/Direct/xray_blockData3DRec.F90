!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_blockData3DRec
!!
!! NAME
!!
!!  xray_blockData3DRec
!!
!! SYNOPSIS
!!
!!  call xray_blockData3DRec (integer (in) :: iminBlock,
!!                            integer (in) :: imaxBlock,
!!                            integer (in) :: jminBlock,
!!                            integer (in) :: jmaxBlock,
!!                            integer (in) :: kminBlock,
!!                            integer (in) :: kmaxBlock,
!!                            real    (in) :: blockData (:,:,:,:))
!!
!! DESCRIPTION
!!
!!  Computes cell data for one specific block for those geometries consisting formally of
!!  3D rectangular grids (cartesian). The block is specified through its number ID and the
!!  blockData array, which contains the needed data for the block. The following is computed
!!  and stored into specific arrays:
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
!!  kminBlock : minimum cell k-index limit defining the interior block
!!  kmaxBlock : maximum cell k-index limit defining the interior block
!!  blockData : four-dimensional array containing the block data
!!
!! NOTES
!!
!!  All X-rays from the current X-ray batch that will be sent through the current block are
!!  coming from the same detector, hence we can calculate the cell attenuation coefficients
!!  using the species opacities from that specific detector.
!!
!!***

subroutine xray_blockData3DRec (iminBlock, imaxBlock, &
                                jminBlock, jmaxBlock, &
                                kminBlock, kmaxBlock, &
                                blockData             )

  implicit none

  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  integer, intent (in) :: kminBlock, kmaxBlock
  real,    intent (in) :: blockData (:,:,:,:)

  return
end subroutine xray_blockData3DRec
