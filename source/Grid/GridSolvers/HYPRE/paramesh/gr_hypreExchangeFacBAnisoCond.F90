!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreExchangeFacBAnisoCond
!!
!!  NAME 
!!
!!  gr_hypreExchangeFacBAnisoCond
!!
!!  SYNOPSIS
!!
!!  call gr_hypreExchangeFacBAnisoCond (integer(IN),dimension(:) :: iFactorsB(GRID_PDE_DIFFCOEF_NCOMP),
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
!!   within the CreateMatrixAnisoCond routine.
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
!!***


subroutine gr_hypreExchangeFacBAnisoCond (iFactorsB, blockCount, blockList)
  
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_putFluxDataAnisoCond, Grid_getBlkData, &
    Grid_conserveFluxes, GRID_PDE_DIFFCOEF_NCOMP
  use gr_interface, ONLY   : gr_hypreGetFaceB
  use Timers_interface, ONLY : Timers_start, Timers_stop  
  use gr_hypreData,     ONLY : gr_hypreNParts

  use physicaldata, ONLY: consv_flux_densities
  
  use Grid_data, ONLY : gr_geometry 
  
  implicit none
  
#include "Flash.h"  
#include "constants.h"
  
  integer, intent(IN) :: iFactorsB(GRID_PDE_DIFFCOEF_NCOMP)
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
  real, PARAMETER :: TINY = 1.e-30
  real, allocatable, dimension(:,:,:,:) :: parFlux
  real, allocatable, dimension(:,:,:,:) :: perpFlux
  real, allocatable, dimension(:,:,:,:) :: crossFlux
  real, allocatable, dimension(:,:,:,:) :: bxFlux
  real, allocatable, dimension(:,:,:,:) :: byFlux
  real, allocatable, dimension(:,:,:,:) :: bzFlux
  real, allocatable, dimension(:,:,:,:) :: modB
  real, allocatable, dimension(:,:,:,:,:) :: allFluxes
  integer :: cvarPARCOND, cvarPERPCOND, cvarCROSSCOND
  integer :: cvarMAGX, cvarMAGY, cvarMAGZ
  logical :: doCrossTerms
  integer,parameter :: nReqFluxes = 2**(NDIM-1)*NDIM
  real :: gfact
  
  if (gr_hypreNParts == 1) then !! paramesh in UG mode.     
     return
  end if
     
  call Timers_start("gr_hypreExchangeFacBAnisoCond")       

  if (NFLUXES < nReqFluxes) then
     call Driver_abortFlash("ERROR (gr_hypreExchangeFacBAnisoCond):  NFLUXES is not large enough. &
          &It needs to be at least 2**(NDIM-1)*NDIM for paramesh implementation of anisotropic thermal diffusion")
  end if

  !! Cross terms have to be multiplied by a factor of -1
  !! in cylindrical geometry because of the cross product.
  if (gr_geometry == CARTESIAN) then
     gfact = 1.0
  elseif (gr_geometry == CYLINDRICAL) then
     gfact = -1.0
  endif

  cvarPARCOND   = iFactorsB(1)
  cvarPERPCOND  = iFactorsB(2)
  cvarCROSSCOND = iFactorsB(3)
#ifdef FLASH_DIFFU_SUPPORTANISO
  cvarMAGX = MAGX_VAR
  cvarMAGY = MAGY_VAR
  cvarMAGZ = MAGZ_VAR
#else
  call Driver_abortFlash("ERROR: gr_hypreExchangeFacBAnisoCond should only be called if FLASH_DIFFU_SUPPORTANISO is defined")
#endif
  doCrossTerms = (cvarCROSSCOND > 0)

  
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
        allocate(parFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(perpFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        if (doCrossTerms) &
           allocate(crossFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
                blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(bxFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(byFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(bzFlux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(modB(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(allFluxes(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS),NDIM))
     
        parFlux = 0.0
        perpFlux = 0.0
        if (doCrossTerms) crossFlux = 0.0
        bxFlux = 0.0
        byFlux = 0.0
        bzFlux = 0.0
        modB = 0.0
        allFluxes = 0.0

        !! Get face values for all required variables
        call gr_hypreGetFaceB (IAXIS, cvarPARCOND, blkLimits, blkLimitsGC, solnVec, parFlux, numVars=1)
        call gr_hypreGetFaceB (IAXIS, cvarPERPCOND, blkLimits, blkLimitsGC, solnVec, perpFlux, numVars=1)
        if (doCrossTerms) &
           call gr_hypreGetFaceB (IAXIS, cvarCROSSCOND, blkLimits, blkLimitsGC, solnVec, crossFlux, numVars=1)
        call gr_hypreGetFaceB (IAXIS, cvarMAGX, blkLimits, blkLimitsGC, solnVec, bxFlux, numVars=1)
        call gr_hypreGetFaceB (IAXIS, cvarMAGY, blkLimits, blkLimitsGC, solnVec, byFlux, numVars=1)
        call gr_hypreGetFaceB (IAXIS, cvarMAGZ, blkLimits, blkLimitsGC, solnVec, bzFlux, numVars=1)

        !! Normalize the B-field
        modB = sqrt(bxFlux**2+byFlux**2+bzFlux**2+TINY)
        bxFlux = bxFlux/modB
        byFlux = byFlux/modB
        bzFlux = bzFlux/modB

        !! Set the different components of allFluxes
        allFluxes(:,:,:,:,1) = (parFlux-perpFlux)*bxFlux**2 + perpFlux
        allFluxes(:,:,:,:,2) = (parFlux-perpFlux)*bxFlux*byFlux
#if NDIM == 3
        allFluxes(:,:,:,:,3) = (parFlux-perpFlux)*bxFlux*bzFlux
#endif
        if (doCrossTerms) then
           allFluxes(:,:,:,:,2) = allFluxes(:,:,:,:,2) - gfact*crossFlux*bzFlux
#if NDIM == 3
           allFluxes(:,:,:,:,3) = allFluxes(:,:,:,:,3) + gfact*crossFlux*byFlux
#endif
        end if

        allFluxes = allFluxes*scaleFlux
        call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR,& 
             blkLimitsGC(LOW,:), areaLeft(:,:,:), datasizeGC) 
        call Grid_putFluxDataAnisoCond(blockID,IAXIS,allFluxes,blkLimitsGC(HIGH,:),areaLeft=areaLeft)

!! Y-FLUXES
        parFlux = 0.0
        perpFlux = 0.0
        if (doCrossTerms) crossFlux = 0.0
        bxFlux = 0.0
        byFlux = 0.0
        bzFlux = 0.0
        modB = 0.0
        allFluxes = 0.0

        !! Get face values for all required variables
        call gr_hypreGetFaceB (JAXIS, cvarPARCOND, blkLimits, blkLimitsGC, solnVec, parFlux, numVars=1)
        call gr_hypreGetFaceB (JAXIS, cvarPERPCOND, blkLimits, blkLimitsGC, solnVec, perpFlux, numVars=1)
        if (doCrossTerms) &
           call gr_hypreGetFaceB (JAXIS, cvarCROSSCOND, blkLimits, blkLimitsGC, solnVec, crossFlux, numVars=1)
        call gr_hypreGetFaceB (JAXIS, cvarMAGX, blkLimits, blkLimitsGC, solnVec, bxFlux, numVars=1)
        call gr_hypreGetFaceB (JAXIS, cvarMAGY, blkLimits, blkLimitsGC, solnVec, byFlux, numVars=1)
        call gr_hypreGetFaceB (JAXIS, cvarMAGZ, blkLimits, blkLimitsGC, solnVec, bzFlux, numVars=1)

        !! Normalize the B-field
        modB = sqrt(bxFlux**2+byFlux**2+bzFlux**2+TINY)
        bxFlux = bxFlux/modB
        byFlux = byFlux/modB
        bzFlux = bzFlux/modB

        !! Set the different components of allFluxes
        allFluxes(:,:,:,:,1) = (parFlux-perpFlux)*byFlux*bxFlux
        allFluxes(:,:,:,:,2) = (parFlux-perpFlux)*byFlux**2 + perpFlux
#if NDIM == 3
        allFluxes(:,:,:,:,3) = (parFlux-perpFlux)*byFlux*bzFlux
#endif
        if (doCrossTerms) then
           allFluxes(:,:,:,:,1) = allFluxes(:,:,:,:,1) + gfact*crossFlux*bzFlux
#if NDIM == 3
           allFluxes(:,:,:,:,3) = allFluxes(:,:,:,:,3) - gfact*crossFlux*bxFlux
#endif
        end if

        allFluxes = allFluxes*scaleFlux
        call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR,& 
             blkLimitsGC(LOW,:), areaLeft(:,:,:), datasizeGC)
        call Grid_putFluxDataAnisoCond(blockID,JAXIS,allFluxes,blkLimitsGC(HIGH,:),areaLeft=areaLeft)

!! Z-FLUXES     
#if NDIM == 3
        parFlux = 0.0
        perpFlux = 0.0
        if (doCrossTerms) crossFlux = 0.0
        bxFlux = 0.0
        byFlux = 0.0
        bzFlux = 0.0
        modB = 0.0
        allFluxes = 0.0

        !! Get face values for all required variables
        call gr_hypreGetFaceB (KAXIS, cvarPARCOND, blkLimits, blkLimitsGC, solnVec, parFlux, numVars=1)
        call gr_hypreGetFaceB (KAXIS, cvarPERPCOND, blkLimits, blkLimitsGC, solnVec, perpFlux, numVars=1)
        if (doCrossTerms) &
           call gr_hypreGetFaceB (KAXIS, cvarCROSSCOND, blkLimits, blkLimitsGC, solnVec, crossFlux, numVars=1)
        call gr_hypreGetFaceB (KAXIS, cvarMAGX, blkLimits, blkLimitsGC, solnVec, bxFlux, numVars=1)
        call gr_hypreGetFaceB (KAXIS, cvarMAGY, blkLimits, blkLimitsGC, solnVec, byFlux, numVars=1)
        call gr_hypreGetFaceB (KAXIS, cvarMAGZ, blkLimits, blkLimitsGC, solnVec, bzFlux, numVars=1)

        !! Normalize the B-field
        modB = sqrt(bxFlux**2+byFlux**2+bzFlux**2+TINY)
        bxFlux = bxFlux/modB
        byFlux = byFlux/modB
        bzFlux = bzFlux/modB

        !! Set the different components of allFluxes
        allFluxes(:,:,:,:,1) = (parFlux-perpFlux)*bzFlux*bxFlux
        allFluxes(:,:,:,:,2) = (parFlux-perpFlux)*bzFlux*byFlux
        allFluxes(:,:,:,:,3) = (parFlux-perpFlux)*bzFlux**2 + perpFlux
        if (doCrossTerms) then
           allFluxes(:,:,:,:,1) = allFluxes(:,:,:,:,1) - gfact*crossFlux*byFlux
           allFluxes(:,:,:,:,2) = allFluxes(:,:,:,:,2) + gfact*crossFlux*bxFlux
        end if

        allFluxes = allFluxes*scaleFlux
        call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR,& 
             blkLimitsGC(LOW,:), areaLeft(:,:,:), datasizeGC)
        call Grid_putFluxDataAnisoCond(blockID,KAXIS,allFluxes,blkLimitsGC(HIGH,:),areaLeft=areaLeft)
#endif     
        deallocate (parFlux,perpFlux,bxFlux,byFlux,bzFlux,modB,allFluxes)
        if (doCrossTerms) deallocate(crossFlux)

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
  
  
  call Timers_stop("gr_hypreExchangeFacBAnisoCond") 
  
  return
  
end subroutine gr_hypreExchangeFacBAnisoCond
