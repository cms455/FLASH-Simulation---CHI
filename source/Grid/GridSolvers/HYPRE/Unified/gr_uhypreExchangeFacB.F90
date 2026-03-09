!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_uhypreExchangeFacB
!!
!!  NAME 
!!
!!  gr_uhypreExchangeFacB
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreExchangeFacB (integer,intent(IN) :: iFactorB,
!!                             integer,intent(IN) :: blockCount,
!!                             integer, dimension(blockCount),intent(IN):: blockList)
!!
!!  DESCRIPTION 
!!   This routine helps exchange iFactorB at fine-coarse boundaries. If called
!!   in UG mode this rountine returns without any action. In AMR mode it uses (tricks) 
!!   Grid_conserveFluxes to succesfully communicate the values across processors. Doing
!!   this saves us from performing more complicated point-point communication.
!!
!!
!! ARGUMENTS
!!   iFactorB   : Factor from the diffusion equation.
!!   blockCount : The number of blocks in the list.   
!!   blockList  : The list of blocks on which the solution must be updated.  
!!
!!
!! SIDE EFFECTS
!!
!!   Upon return, data will have been stored (and corrected) in the global storage
!!   area that the Grid unit uses for storage of flux data.  The data can be retrieved
!!   by calling Grid_getFluxData.
!!
!! NOTES
!!
!!***


subroutine gr_uhypreExchangeFacB (FaceMap, EdgeMap, blockCount, blockList, avgMethod)

#include "Flash.h"  
#include "constants.h"
  
#ifdef FLASH_GRID_PARAMESH
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_putFluxData, Grid_getBlkData, &
    Grid_conserveFluxes
  use paramesh_interfaces, ONLY: amr_flux_conserve_udt, amr_edge_average_udt, amr_edge_diagonal_check
!  use gr_interface, ONLY   : gr_uhypreGetFaceB
  use gr_uhypreUnifiedInterface, ONLY : gr_uhypreGetFaceB, gr_uhypreGetEdgeB
  use Timers_interface, ONLY : Timers_start, Timers_stop  

  use physicaldata, ONLY: flux_x, flux_y, flux_z, bedge_facex_z, bedge_facex_y,&
                          bedge_facey_z, bedge_facey_x, bedge_facez_x, bedge_facez_y
  use Grid_data, ONLY : gr_meshMe
#endif
  use gr_uhypreData,     ONLY : gr_hypreNParts, indexmapdef
  
  implicit none

  type(indexmapdef), dimension(:), intent(IN) :: FaceMap, EdgeMap
  integer,intent(IN) :: blockCount
  integer, dimension(blockCount),intent(IN):: blockList
  integer, intent(in) :: avgMethod
  
  !! LOCAL VARIABLES
#ifdef FLASH_GRID_PARAMESH
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits  
  integer :: blockID
  integer :: lb
  integer, parameter :: fpv = 2**(NDIM-1) !fluxes per variable (one for each subface)
  real, allocatable, dimension(:,:,:) :: areaLeftX, areaLeftY, areaLeftZ
  
  integer :: datasize(MDIM)
  
  call Timers_start("gr_uhypreExchangeFacB")       
 
  if (blockCount > 0) then 

#ifdef FIXEDBLOCKSIZE
     call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)            
     datasize=blkLimits(HIGH,:)-blkLimits(LOW,:)+1          
     allocate(areaLeftX(2, blkLimits(LOW,2):blkLimits(HIGH,2), blkLimits(LOW,3):blkLimits(HIGH,3)))
#if NDIM >= 2
     allocate(areaLeftY(blkLimits(LOW,1):blkLimits(HIGH,1), 2, blkLimits(LOW,3):blkLimits(HIGH,3)))
#if NDIM == 3
     allocate(areaLeftZ(blkLimits(LOW,1):blkLimits(HIGH,1), blkLimits(LOW,2):blkLimits(HIGH,2), 2))
#endif
#endif
#endif


     do lb = 1, blockCount
        
        blockID = blockList(lb)         
        call Grid_getBlkPtr(blockID, solnVec)          
        
#ifndef FIXEDBLOCKSIZE
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)                 
        datasize=blkLimits(HIGH,:)-blkLimits(LOW,:)+1          
        allocate(areaLeftX(2, blkLimits(LOW,2):blkLimits(HIGH,2), blkLimits(LOW,3):blkLimits(HIGH,3)))
#if NDIM >= 2
        allocate(areaLeftY(blkLimits(LOW,1):blkLimits(HIGH,1), 2, blkLimits(LOW,3):blkLimits(HIGH,3)))
#if NDIM == 3
        allocate(areaLeftZ(blkLimits(LOW,1):blkLimits(HIGH,1), blkLimits(LOW,2):blkLimits(HIGH,2), 2))
#endif
#endif
#endif     

        if (FaceMap(1)%nvals > 0) then
           call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR,&
                 (/BlkLimits(LOW,1), BlkLimits(LOW,2), BlkLimits(LOW,3)/), areaLeftX(1:1,:,:), (/1, datasize(2), datasize(3)/))
           call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
                 (/BlkLimits(HIGH,1)+1, BlkLimits(LOW,2), BlkLimits(LOW,3)/), areaLeftX(2:2,:,:), (/1, datasize(2), datasize(3)/))
           call gr_uhypreGetFaceB (IAXIS, FaceMap(1)%vals, blkLimits, blkLimitsGC, solnVec, flux_x, areaLeftX, avgMethod, blockID)
        end if

#if NDIM >= 2    
        if (FaceMap(2)%nvals > 0) then
           call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
                 (/BlkLimits(LOW,1), BlkLimits(LOW,2), BlkLimits(LOW,3)/), areaLeftY(:,1:1,:), (/datasize(1), 1, datasize(3)/))
           call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
                 (/BlkLimits(LOW,1), BlkLimits(HIGH,2)+1, BlkLimits(LOW,3)/), areaLeftY(:,2:2,:), (/datasize(1), 1, datasize(3)/))
           call gr_uhypreGetFaceB (JAXIS, FaceMap(2)%vals, blkLimits, blkLimitsGC, solnVec, flux_y, areaLeftY, avgMethod, blockID)
        end if

        if (EdgeMap(3)%nvals > 0) then !Corner values are needed for cross derivs
           call gr_uhypreGetEdgeB (IAXIS, KAXIS, EdgeMap(3)%vals, blkLimits, blkLimitsGC, solnVec, bedge_facex_z, avgMethod, blockID)           
           call gr_uhypreGetEdgeB (JAXIS, KAXIS, EdgeMap(3)%vals, blkLimits, blkLimitsGC, solnVec, bedge_facey_z, avgMethod, blockID)
        end if

#if NDIM == 3
        if (FaceMap(3)%nvals > 0) then
           call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
                 (/BlkLimits(LOW,1), BlkLimits(LOW,2), BlkLimits(LOW,3)/), areaLeftZ(:,:,1:1), (/datasize(1), datasize(3), 1/))
           call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
                 (/BlkLimits(LOW,1), BlkLimits(LOW,2), BlkLimits(HIGH,3)+1/), areaLeftZ(:,:,2:2), (/datasize(1), datasize(3), 1/))
           call gr_uhypreGetFaceB (KAXIS, FaceMap(3)%vals, blkLimits, blkLimitsGC, solnVec, flux_z, areaLeftZ, avgMethod, blockID)
        end if

        if (EdgeMap(1)%nvals > 0) then !Corner values are needed for cross derivs
           call gr_uhypreGetEdgeB(JAXIS, IAXIS, EdgeMap(1)%vals, blkLimits, blkLimitsGC, solnVec, bedge_facey_x, avgMethod, blockID)           
           call gr_uhypreGetEdgeB(KAXIS, IAXIS, EdgeMap(1)%vals, blkLimits, blkLimitsGC, solnVec, bedge_facez_x, avgMethod, blockID)
        end if

        if (EdgeMap(2)%nvals > 0) then !Corner values are needed for cross derivs
           call gr_uhypreGetEdgeB(IAXIS, JAXIS, EdgeMap(2)%vals, blkLimits, blkLimitsGC, solnVec, bedge_facex_y, avgMethod, blockID)
           call gr_uhypreGetEdgeB(KAXIS, JAXIS, EdgeMap(2)%vals, blkLimits, blkLimitsGC, solnVec, bedge_facez_y, avgMethod, blockID)
        end if

#endif     
#endif  

#ifndef FIXEDBLOCKSIZE
        deallocate(areaLeftX)
#if NDIM >= 2
        deallocate(areaLeftY)
#if NDIM == 3
        deallocate(areaLeftZ)
#endif
#endif
#endif


        call Grid_releaseBlkPtr(blockID, solnVec)            
     end do

#ifdef FIXEDBLOCKSIZE
        deallocate(areaLeftX)
#if NDIM >= 2
        deallocate(areaLeftY)
#if NDIM == 3
        deallocate(areaLeftZ)
#endif
#endif
#endif

  end if
  

  if (any(EdgeMap(:)%nvals > 0)) then
     call amr_edge_average_udt(gr_meshMe)
     call amr_edge_diagonal_check(gr_meshMe)
  end if
  if (any(FaceMap(:)%nvals > 0)) then
     call amr_flux_conserve_udt(gr_meshMe) 
  end if

  call Timers_stop("gr_uhypreExchangeFacB") 
#endif
  
  return
  
end subroutine gr_uhypreExchangeFacB
