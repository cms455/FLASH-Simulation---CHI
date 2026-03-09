!!****if* source/Grid/GridMain/paramesh/paramesh4/Grid_getFluxDataMag
!!
!! NAME
!!  Grid_getFluxDataMag
!!
!! SYNOPSIS
!!
!!
!!  call Grid_getFluxDataMag(integer(IN) :: blockID,
!!                   integer(IN) :: axis,
!!                   real(INOUT) :: fluxes(NFLUXES,dataSize(1),dataSize(2),dataSize(3)),
!!                   integer(IN) :: dataSize(3),
!!
!! DESCRIPTION 
!!
!!  Get the fluxes in a direction specified by axis for boundary cells
!!  for block blockID. This routine needs to be used when using adaptive mesh
!!  since fluxes calculated by the two blocks that are at a fine/coarse
!!  boundary have different accuracy.
!!  
!!  This should be called after Grid_conserveFluxes, which gets the 
!!  fluxes updated for cells at fine/coarse boundaries and makes them consistent.
!!
!! ARGUMENTS
!!
!!  blockID : The local blockid
!!
!!
!!  axis : integer value specifying on which cell faces to get fluxes. 
!!         The options are IAXIS, JAXIS, or KAXIS defined in constants.h
!!
!!
!!  fluxes :  real array with space for fluxes, through one axis, 
!!            for all cells of a block and for all flux variables.
!!            fluxes(VAR, i, j, k) is VAR's flux through 
!!            the left cell face for cell i, j, k.  The 
!!            fluxes of the boundary cells of coarse blocks
!!            will have been appropriately changed, if the flux matching
!!            between fine and coarse boundaries (normally by a call to
!!            Grid_conserveFluxes), has occured since the last call
!!            of Grid_putFluxData.
!!
!!
!!  dataSize : integer array specifying the dimensions for fluxes
!!
!!             dataSize (1) holds the number of cells returned in the i direction
!!
!!             dataSize (2) holds the number of cells returned in the j direction
!!                          if 1 d problem, set datasize(2) = 1
!!
!!             dataSize (3) holds the number of cells returned in the k direction
!!                          if 1 or 2 d problem, set datasize(3) = 1
!!
!!             fluxes should contain space for fluxes of all cells in the block, 
!!             including guardcells.
!!
!! NOTES 
!!
!!   Calling FORTRAN units should contain a line like
!!       use Grid_interface, ONLY: Grid_getFluxData
!!
!!   This implementation is specific to Paramesh 4.
!!
!! SEE ALSO
!!
!!   Grid_putFluxData
!!   Grid_conserveFluxes
!!   hy_sweep
!!***

!!REORDER(5): flux_[xyz]
!!REORDER(5): fluxes
#include "Flash.h"
subroutine Grid_getFluxDataMag(blockID, axis, fluxes, dataSize)

  use physicaldata, ONLY : flux_x, flux_y, flux_z

  implicit none

!#include "Flash.h"
#include "constants.h"

  integer, intent(IN) :: blockID
  integer, intent(IN) :: axis
  integer, intent(IN), dimension(3) :: dataSize
  real, intent(INOUT), dimension(NFLUXES,dataSize(1),dataSize(2),dataSize(3)) :: fluxes

#if NFLUXES > 0
  integer :: sx,ex,sy,ey,sz,ez
  integer :: ii,iv
  integer, parameter :: fpv = 2**NDIM              ! fluxes per variable

  !! This is for retrieving eta (resistivity) on faces
  !! In 1D, flux_x(1,:,:,:,:) = eta*faceArea
  !!        flux_x(2,:,:,:,:) = eta
  !! In 2D, flux_x(1:2,:,:,:,:) = eta*faceArea
  !!        flux_x(3:4,:,:,:,:) = eta
  !! In 3D, flux_x(1:4,:,:,:,:) = eta*faceArea
  !!        flux_x(5:8,:,:,:,:) = eta
  !! Same for flux_y and flux_z
  !! The reason we keep both eta*faceArea and eta is to get
  !! Bphi flux correct for cylindrical geometry

  sx = NGUARD+1
  sy = NGUARD*K2D+1
  sz = NGUARD*K3D+1
  ex = dataSize(1)-NGUARD
  ey = dataSize(2)-NGUARD*K2D
  ez = dataSize(3)-NGUARD*K3D

  select case(axis)
  case(IAXIS)
     do ii = 1, fpv
        fluxes(ii,sx,  sy:ey,sz:ez) = flux_x(ii,1,:,:,blockID) 
        fluxes(ii,ex+1,sy:ey,sz:ez) = flux_x(ii,2,:,:,blockID)
     end do

  case(JAXIS)
     do ii = 1, fpv
        fluxes(ii,sx:ex,sy,  sz:ez) = flux_y(ii,:,1,:,blockID) 
        fluxes(ii,sx:ex,ey+1,sz:ez) = flux_y(ii,:,2,:,blockID) 
     end do

  case(KAXIS)
     do ii = 1, fpv
        fluxes(ii,sx:ex,sy:ey,sz  ) = flux_z(ii,:,:,1,blockID) 
        fluxes(ii,sx:ex,sy:ey,ez+1) = flux_z(ii,:,:,2,blockID) 
     end do

  end select
#endif

  return
end subroutine Grid_getFluxDataMag

