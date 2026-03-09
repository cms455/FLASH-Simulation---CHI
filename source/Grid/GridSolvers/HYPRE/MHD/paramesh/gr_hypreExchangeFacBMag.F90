!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreExchangeFacBMag
!!
!!  NAME 
!!
!!  gr_hypreExchangeFacBMag
!!
!!  SYNOPSIS
!!
!!  call gr_hypreExchangeFacBMag(integer(IN),dimension(:) :: iFactorsB(2),
!!                             integer,intent(IN) :: blockCount,
!!                             integer, dimension(blockCount),intent(IN):: blockList)
!!
!!  DESCRIPTION 
!!   This routine helps exchange iFactorsB at fine-coarse boundaries. If called
!!   in UG mode this rountine returns without any action. In AMR mode it uses (tricks) 
!!   Grid_conserveFluxes to succesfully communicate the values across processors. Doing
!!   this saves us from performing more complicated point-point communication.
!!
!!   This anisotropic version is more complicated than the isotropic case, because
!!   the "fluxes" are dependent on gradients in every direction. For example, the
!!   "xflux" has components that depend on gradients in the x-direction, y-direction
!!   and z-direction (if 3D). To deal with this, the variable allFluxes has an extra
!!   dimension (NDIM) and will store each direction, so that they can be used correctly
!!   within the CreateMatrixMag routine.
!!
!! ARGUMENTS
!!   iFactorsB  : Factors from the diffusion equation.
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
!!   This version is simplified as AMR support only works for 1D or 2D diffusion of Bz.
!!
!!***


subroutine gr_hypreExchangeFacBMag (iFactorsB, blockCount, blockList)
  
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_putFluxDataMag, Grid_getBlkData, &
    Grid_conserveFluxes, GRID_PDE_DIFFCOEF_NCOMP
  use gr_interface, ONLY   : gr_hypreGetFaceB
  use Timers_interface, ONLY : Timers_start, Timers_stop  
  use gr_hypreData,     ONLY : gr_hypreNParts, &
                               gr_hypreNVars, gr_hypreResistivityForm

  use physicaldata, ONLY: consv_flux_densities
  
  use Grid_data, ONLY : gr_geometry 
  
  implicit none
  
#include "Flash.h"  
#include "constants.h"
  
  integer, intent(IN) :: iFactorsB(2)
  integer,intent(IN) :: blockCount
  integer, dimension(blockCount),intent(IN):: blockList
  
  
  !! LOCAL VARIABLES
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits  
  integer :: blockID
  integer :: lb

  real, allocatable :: areaLeft  (:,:,:)  
  
  integer :: datasizeGC(MDIM)

  real :: scaleFlux

  !! Anisotropic variables
  real, allocatable, dimension(:,:,:,:) :: etaFlux
  integer :: cvarPARRES, cvarPERPRES
  integer,parameter :: nReqFluxes = 2**NDIM
  
  if (gr_hypreNParts == 1) then !! paramesh in UG mode.     
     return
  end if
     
  call Timers_start("gr_hypreExchangeFacBMag")

  if (NFLUXES < nReqFluxes) then
     call Driver_abortFlash("ERROR (gr_hypreExchangeFacBMag):  NFLUXES is not large enough. &
          &It needs to be at least 2**(NDIM-1) for paramesh implementation of magnetic diffusion")
  end if

  cvarPARRES   = iFactorsB(1)
  cvarPERPRES  = iFactorsB(2)

  if (blockCount > 0) then 

     scaleFlux = 1.0
     
     if (consv_flux_densities) scaleFlux = 2**(NDIM-1)
 
     
     do lb = 1, blockCount
        
        blockID = blockList(lb)    
     
        call Grid_getBlkPtr(blockID, solnVec)          
        
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     
        
        datasizeGC  (1:MDIM)= blkLimitsGC  (HIGH,1:MDIM)-blkLimitsGC  (LOW,1:MDIM)+1          

        allocate(areaLeft(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS),   &
             blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS),   &
             blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))
        allocate(etaFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
     
        etaFlux = 0.0

        !! Get face values for all required variables
        if (gr_hypreResistivityForm == PARALLEL) then
           call gr_hypreGetFaceB (IAXIS, cvarPARRES, blkLimits, blkLimitsGC, solnVec, etaFlux, numVars=1)
        else
           call gr_hypreGetFaceB (IAXIS, cvarPERPRES, blkLimits, blkLimitsGC, solnVec, etaFlux, numVars=1)
        end if

        !! Populate entries that will not contain area (used for MAGZ diffusion in cylindrical)
        if (NDIM == 1) etaFlux(2,:,:,:) = etaFlux(1,:,:,:)
        if (NDIM == 2) etaFlux(3:4,:,:,:) = etaFlux(1:2,:,:,:)
        if (NDIM == 3) etaFlux(5:8,:,:,:) = etaFlux(1:4,:,:,:)

        etaFlux = etaFlux*scaleFlux
        call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR,& 
             blkLimitsGC(LOW,:), areaLeft(:,:,:), datasizeGC) 
        call Grid_putFluxDataMag(blockID,IAXIS,etaFlux,blkLimitsGC(HIGH,:),areaLeft=areaLeft)

!! Y-FLUXES
#if NDIM >= 2
        etaFlux = 0.0

        !! Get face values for all required variables
        if (gr_hypreResistivityForm == PARALLEL) then
           call gr_hypreGetFaceB (JAXIS, cvarPARRES, blkLimits, blkLimitsGC, solnVec, etaFlux, numVars=1)
        else
           call gr_hypreGetFaceB (JAXIS, cvarPERPRES, blkLimits, blkLimitsGC, solnVec, etaFlux, numVars=1)
        end if

        !! Populate entries that will not contain area (used for MAGZ diffusion in cylindrical)
        if (NDIM == 2) etaFlux(3:4,:,:,:) = etaFlux(1:2,:,:,:)
        if (NDIM == 3) etaFlux(5:8,:,:,:) = etaFlux(1:4,:,:,:)

        etaFlux = etaFlux*scaleFlux
        call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR,& 
             blkLimitsGC(LOW,:), areaLeft(:,:,:), datasizeGC)
        call Grid_putFluxDataMag(blockID,JAXIS,etaFlux,blkLimitsGC(HIGH,:),areaLeft=areaLeft)

!! Z-FLUXES     
#if NDIM == 3
        etaFlux = 0.0

        !! Get face values for all required variables
        if (gr_hypreResistivityForm == PARALLEL) then
           call gr_hypreGetFaceB (KAXIS, cvarPARRES, blkLimits, blkLimitsGC, solnVec, etaFlux, numVars=1)
        else
           call gr_hypreGetFaceB (KAXIS, cvarPERPRES, blkLimits, blkLimitsGC, solnVec, etaFlux, numVars=1)
        end if

        !! Populate entries that will not contain area (used for MAGZ diffusion in cylindrical)
        etaFlux(5:8,:,:,:) = etaFlux(1:4,:,:,:)

        etaFlux = etaFlux*scaleFlux
        call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR,& 
             blkLimitsGC(LOW,:), areaLeft(:,:,:), datasizeGC)
        call Grid_putFluxDataMag(blockID,KAXIS,etaFlux,blkLimitsGC(HIGH,:),areaLeft=areaLeft)
#endif     
#endif
        deallocate (etaFlux)

        call Grid_releaseBlkPtr(blockID, solnVec)            

        deallocate(areaLeft)

     end do
     
  end if
  
  
!!$  call Grid_conserveFluxes(IAXIS, 0)  
!!$#if NDIM >= 2  
!!$  call Grid_conserveFluxes(JAXIS, 0)  
!!$#if NDIM == 3
!!$  call Grid_conserveFluxes(KAXIS, 0)
!!$#endif
!!$#endif

  !! ALLDIR: 0
  call Grid_conserveFluxes(ALLDIR, 0)
  
  
  call Timers_stop("gr_hypreExchangeFacBMag") 
  
  return
  
end subroutine gr_hypreExchangeFacBMag
