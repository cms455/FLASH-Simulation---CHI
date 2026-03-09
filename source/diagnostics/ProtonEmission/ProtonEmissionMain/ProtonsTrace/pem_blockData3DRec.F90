!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsTrace/pem_blockData3DRec
!!
!! NAME
!!
!!  pem_blockData3DRec
!!
!! SYNOPSIS
!!
!!  call pem_blockData3DRec (integer (in) :: iminBlock,
!!                           integer (in) :: imaxBlock,
!!                           integer (in) :: jminBlock,
!!                           integer (in) :: jmaxBlock,
!!                           integer (in) :: kminBlock,
!!                           integer (in) :: kmaxBlock,
!!                           real    (in) :: deltaInvX,
!!                           real    (in) :: deltaInvY,
!!                           real    (in) :: deltaInvZ,
!!                           real    (in) :: blockData (:,:,:,:))
!!
!! DESCRIPTION
!!
!!  Computes cell data for one specific block for those geometries consisting formally of
!!  3D rectangular grids (cartesian). The block is specified through its number ID and the
!!  blockData array, which contains the needed data for the block. The following is computed
!!  and stored into specific arrays:
!!
!!     1) the cell center electric field components (Ex,Ey,Ex) in Gauss
!!     2) the cell center magnetic flux density components (Bx,By,Bx) in Gauss
!!     3) the cell boundary indicator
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
!!  deltaInvX : inverse of the cell's x-dimension
!!  deltaInvY : inverse of the cell's y-dimension
!!  deltaInvZ : inverse of the cell's z-dimension
!!  blockData : four-dimensional array containing the block data
!!
!!***

subroutine pem_blockData3DRec (iminBlock, imaxBlock,            &
                               jminBlock, jmaxBlock,            &
                               kminBlock, kmaxBlock,            &
                               deltaInvX, deltaInvY, deltaInvZ, &
                               blockData                        )

  use Driver_interface,     ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_cellBfield,              &
                                   pem_cellBoundary,            &
                                   pem_cellEfield,              &
                                   pem_ignoreElectricalField,   &
                                   pem_ignoreMagneticField,     &
                                   pem_speedOfLightInv,         &
                                   pem_squareRoot4Pi

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  integer, intent (in) :: kminBlock, kmaxBlock
  real,    intent (in) :: deltaInvX, deltaInvY, deltaInvZ
  real,    intent (in) :: blockData (:,:,:,:)

  integer :: i,j,k

  real    :: factorB
!
!
!     ...Get the electric field and the boundary indicator.
!
!
  if (pem_ignoreElectricalField) then

      do k = kminBlock,kmaxBlock
      do j = jminBlock,jmaxBlock
      do i = iminBlock,imaxBlock
         pem_cellEfield (1,i,j,k) = 0.0
         pem_cellEfield (2,i,j,k) = 0.0
         pem_cellEfield (3,i,j,k) = 0.0
         pem_cellBoundary (i,j,k) = blockData (BDRY_VAR,i,j,k)
      enddo
      enddo
      enddo

  else

      do k = kminBlock,kmaxBlock
      do j = jminBlock,jmaxBlock
      do i = iminBlock,imaxBlock
         pem_cellEfield (1,i,j,k) = blockData (ELEX_VAR,i,j,k)
         pem_cellEfield (2,i,j,k) = blockData (ELEY_VAR,i,j,k)
         pem_cellEfield (3,i,j,k) = blockData (ELEZ_VAR,i,j,k)
         pem_cellBoundary (i,j,k) = blockData (BDRY_VAR,i,j,k)
      enddo
      enddo
      enddo

  end if
!
!
!     ...Get the magnetic data.
!
!
  if (pem_ignoreMagneticField) then

      do k = kminBlock,kmaxBlock
      do j = jminBlock,jmaxBlock
      do i = iminBlock,imaxBlock
         pem_cellBfield (1,i,j,k) = 0.0
         pem_cellBfield (2,i,j,k) = 0.0
         pem_cellBfield (3,i,j,k) = 0.0
      enddo
      enddo
      enddo

  else

      factorB = pem_squareRoot4Pi * pem_speedOfLightInv    ! magnetic flux density -> Gauss / c

      do k = kminBlock,kmaxBlock
      do j = jminBlock,jmaxBlock
      do i = iminBlock,imaxBlock
         pem_cellBfield (1,i,j,k) = factorB * blockData (MAGX_VAR,i,j,k)
         pem_cellBfield (2,i,j,k) = factorB * blockData (MAGY_VAR,i,j,k)
         pem_cellBfield (3,i,j,k) = factorB * blockData (MAGZ_VAR,i,j,k)
      enddo
      enddo
      enddo

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine pem_blockData3DRec
