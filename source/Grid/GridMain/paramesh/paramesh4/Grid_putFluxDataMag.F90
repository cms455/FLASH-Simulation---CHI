!!****if* source/Grid/GridMain/paramesh/paramesh4/Grid_putFluxDataMag
!!
!! NAME
!!  Grid_putFluxDataMag
!!
!! SYNOPSIS
!!
!!
!!  call Grid_putFluxDataMag(integer(IN) :: blockID,
!!                   integer(IN) :: axis,
!!                   real(IN)    :: fluxes(NFLUXES,dataSize(1),dataSize(2),dataSize(3)),
!!                   integer(IN) :: dataSize(3),
!!                   real(IN)    :: areaLeft(:,:,:))
!!
!! DESCRIPTION 
!!
!!
!!  Put the fluxes in a direction specified by axis for boundary cells
!!  for block blockID. This routine needs to be used with adaptive mesh
!!  since fluxes calculated by the two blocks that are at fine/coarse boundary have 
!!  different accuracy. The fluxes calculated by individual blocks are reported to 
!!  the Grid through this call. Once that is done, a call to Grid_conserveFluxes 
!!  applies the flux conservation algorithm to make it consistent across the fine/coarse 
!!  boundaries.
!!
!! ARGUMENTS
!!
!!  blockID : The local blockid
!!
!!
!!  axis : integer value specifying on which cell faces to put fluxes. 
!!         The options are IAXIS, JAXIS, or KAXIS defined in constants.h
!!
!!
!!  fluxes :  real array with space for fluxes, through one axis, 
!!            for all cells of a block and for all flux variables.
!!            fluxes(VAR, i, j, k, dir) is VAR's flux through 
!!            the left cell face for cell i, j, k with directional
!!            dependence dir.
!!
!!
!!  dataSize : integer array specifying the dimensions for the array, fluxes
!!
!!             dataSize (1) holds the number of cells provided in the i direction
!!
!!             dataSize (2) holds the number of cells provided in the j direction
!!                          if 1 d problem, set datasize(2) = 1
!!
!!             dataSize (3) holds the number of cells provided in the k direction
!!                          if 1 or 2 d problem, set datasize(3) = 1
!!
!!             fluxes should contain space for fluxes of all cells in the block, 
!!             including guardcells, and the  fluxes must be correct for 
!!             the interior cells of the block, as this interface does not know which 
!!             cell fluxes the Grid will need to store.
!!
!!  areaLeft :     areas of left and right faces, only used if special scaling is
!!                 requested with the pressureSlot argument.
!!                 The areaLeft argument in the corresponding Grid_getFluxData
!!                 call should generally match the one in the Grid_putFluxData call.
!!
!! NOTES 
!!
!!   Any code calling this subroutine needs to know the explicit interface,
!!   since this interface contains assumed-shape
!!   dummy arrays. Calling FORTRAN units should therefore contain a line like
!!       use Grid_interface, ONLY: Grid_putFluxDataMag
!!
!!   This implementation is specific to Paramesh 4.
!!
!! SEE ALSO
!!
!!   Grid_getFluxData
!!   Grid_conserveFluxes
!!   hy_sweep
!!***

!!REORDER(5): flux_[xyz]
!!REORDER(5): fluxes
#include "Flash.h"
subroutine Grid_putFluxDataMag(blockID, axis, fluxes, dataSize, areaLeft)

  use physicaldata, ONLY : flux_x, flux_y, flux_z
  use tree, ONLY : surr_blks, nodetype

  implicit none

#include "constants.h"

  integer, intent(IN) :: blockID
  integer, intent(IN) :: axis
  integer, intent(IN), dimension(3) :: dataSize
  real, intent(IN), dimension(NFLUXES,dataSize(1),dataSize(2),dataSize(3)) :: fluxes
  real, intent(IN) :: areaLeft(:,:,:)

#if NFLUXES > 0
  integer :: sx,ex,sy,ey,sz,ez
  integer :: ii,iv
  integer, parameter :: fpv = 2**NDIM              ! fluxes per variable

  !! This is for storing eta (resistivity) on faces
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
     do ii = 1, fpv     !! fpv = 2**NDIM
        flux_x(ii,1,:,:,blockID) = fluxes(ii,sx,sy:ey,sz:ez) 
        flux_x(ii,2,:,:,blockID) = fluxes(ii,ex+1,sy:ey,sz:ez) 
     end do

     do ii = 1, fpv/2
        if (.NOT.(surr_blks(1,1,1+K2D,1+K3D,blockID) > 0 .AND. &
          surr_blks(3,1,1+K2D,1+K3D,blockID) == nodetype(blockID))) then
           where (areaLeft(sx,sy:ey,sz:ez).NE.0.0)
              flux_x(ii,1,:,:,blockID) = flux_x(ii,1,:,:,blockID) * areaLeft(sx,sy:ey,sz:ez)
           end where
        end if
        if (.NOT.(surr_blks(1,3,1+K2D,1+K3D,blockID) > 0 .AND. &
          surr_blks(3,3,1+K2D,1+K3D,blockID) == nodetype(blockID))) then
           where (areaLeft(ex+1,sy:ey,sz:ez).NE.0.0)
              flux_x(ii,2,:,:,blockID) = flux_x(ii,2,:,:,blockID) * areaLeft(ex+1,sy:ey,sz:ez)
           end where
        end if
     end do

  case(JAXIS)
     do ii = 1, fpv
        flux_y(ii,:,1,:,blockID)  = fluxes(ii,sx:ex,sy,sz:ez)
        flux_y(ii,:,2,:,blockID)  = fluxes(ii,sx:ex,ey+1,sz:ez) 
     end do

#if NDIM > 1
     do ii = 1, fpv/2
        if (.NOT.(surr_blks(1,2,1,1+K3D,blockID) > 0 .AND. &
           surr_blks(3,2,1,1+K3D,blockID) == nodetype(blockID))) then
           where (areaLeft(sx:ex,sy,sz:ez).NE.0.0)
              flux_y(ii,:,1,:,blockID) = flux_y(ii,:,1,:,blockID) * areaLeft(sx:ex,sy,sz:ez)
           end where
        end if
        if (.NOT.(surr_blks(1,2,3,1+K3D,blockID) > 0 .AND. &
          surr_blks(3,2,3,1+K3D,blockID) == nodetype(blockID))) then
           where (areaLeft(sx:ex,ey+1,sz:ez).NE.0.0)
              flux_y(ii,:,2,:,blockID) = flux_y(ii,:,2,:,blockID) * areaLeft(sx:ex,ey+1,sz:ez)
           end where
        end if
     end do
#endif

  case(KAXIS)
     do ii = 1, fpv
        flux_z(ii,:,:,1,blockID) = fluxes(ii,sx:ex,sy:ey,sz) 
        flux_z(ii,:,:,2,blockID) = fluxes(ii,sx:ex,sy:ey,ez+1) 
     end do

#if NDIM > 2
     do ii = 1, fpv/2
        if (.NOT.(surr_blks(1,2,2,1,blockID) > 0 .AND. &
          surr_blks(3,2,2,1,blockID) == nodetype(blockID))) then
           where (areaLeft(sx:ex,sy:ey,sz).NE.0.0)
              flux_z(ii,:,:,1,blockID) = flux_z(ii,:,:,1,blockID) * areaLeft(sx:ex,sy:ey,sz)
           end where
        end if
        if (.NOT.(surr_blks(1,2,2,3,blockID) > 0 .AND. &
          surr_blks(3,2,2,3,blockID) == nodetype(blockID))) then
           where (areaLeft(sx:ex,sy:ey,ez+1).NE.0.0)
              flux_z(ii,:,:,2,blockID) = flux_z(ii,:,:,2,blockID) * areaLeft(sx:ex,sy:ey,ez+1)
           end where
        end if
     end do
#endif
  end select
#endif

  return
end subroutine Grid_putFluxDataMag

