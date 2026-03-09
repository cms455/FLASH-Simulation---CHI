!!****if* source/Grid/GridSolvers/HYPRE/gr_hypreUpdateSoln
!!
!!  NAME 
!!
!!  gr_hypreUpdateSoln
!!
!!  SYNOPSIS
!!
!!  call gr_hypreUpdateSoln (integer,intent(IN) :: iVar,
!!                           integer,intent(IN) :: blockCount,
!!                           integer,intent(IN) :: blockList (blockCount))
!!
!!  DESCRIPTION 
!!      This routine updates solution after solve (diffusion operation AX=B).
!!
!! ARGUMENTS
!!   iVar       : Variable on which the diffusion operation is performed (e.g., TEMP_VAR)
!!   blockCount : The number of blocks in the list.   
!!   blockList  : The list of blocks on which the solution must be updated.  
!!
!!
!! SIDE EFFECTS
!!
!!  Also sets the HYPRE vector for B to 0.
!!  
!! NOTES
!!
!!   Uses HYPRE library.
!!   Solution is floored if gr_hypreUseFloor is true.
!!
!!***

!!REORDER(4): solnVec


subroutine gr_hypreUpdateSoln (iVar, blockCount, blockList)
  
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_getBlkRefineLevel
  use gr_hypreData,     ONLY : gr_hypreVecX, gr_hypreLower, &
       gr_hypreRefineMIN, gr_hypreUpper, gr_hypreVecB, gr_hypreUseFloor, gr_hypreFloor, &
       gr_hypreSolnIsDelta, gr_hypreNVars, gr_hypreUseMagFloor, gr_hypreMagFloor
  use gr_solversData,   ONLY : dbgContextSolvers => gr_solversDbgContext
  use RadTrans_interface,ONLY: RadTrans_dbgContext_t,RadTrans_getDbgContextPtr
  use Timers_interface, ONLY : Timers_start, Timers_stop    

!!===== B.Liu
#ifdef FLASH_HYPRE_CUDA
  use, intrinsic :: iso_c_binding
  use, intrinsic :: iso_fortran_env, only: int64
  use  gr_hypreCudaWrapper
#endif
!!==== 
  implicit none
  
#include "Flash.h"  
#include "constants.h"
#include "HYPREf.h"  

  integer,intent(IN) :: iVar
  integer,intent(IN) :: blockCount
  integer,intent(IN) :: blockList (blockCount)
  
  !! LOCAL VARIABLES
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits  
  real :: values(1)
  integer :: blockID,part,level,var
  integer :: i, j, k, lb, ierr, pos(NDIM)
  integer :: ii
!!===== B.Liu
#ifdef FLASH_HYPRE_CUDA
  real, pointer :: BoxVal(:,:)
  type(c_ptr) :: p_values
  integer :: dataLen, stat

interface
integer(c_int) function cudaDeviceSynchronize() bind(c, name="cudaDeviceSynchronize")
       use, intrinsic :: iso_c_binding
     end function cudaDeviceSynchronize

end interface

#else
  real, allocatable, dimension(:,:) :: BoxVal
#endif
!=========
  integer :: datasize(MDIM)
  integer :: component
  type(RadTrans_dbgContext_t),pointer :: dbgContextRt
  logical :: skipUpdate
  logical :: useFloorLoc
  real    :: floorLoc    
  real    :: oldBx, oldBy, oldBz
 
 
  call Timers_start("gr_hypreUpdateSoln")    
 
#ifdef MAGX_VAR
  if (iVar == MAGX_VAR .or. iVar == MAGZ_VAR) then
     useFloorLoc = gr_hypreUseMagFloor
     floorLoc = gr_hypreMagFloor
  else
#endif
     useFloorLoc = gr_hypreUseFloor
     floorLoc = gr_hypreFloor
#ifdef MAGX_VAR
  end if
#endif

 
  component = dbgContextSolvers%component
  if(component==3) then
     call RadTrans_getDbgContextPtr(dbgContextRt)
     skipUpdate = ( &
          dbgContextRt%flashErrCode .NE. 0 .AND. &
          dbgContextRt%retriable    .NE. 0 )
  else
     skipUpdate = .FALSE.
  end if

  !!-----------------------------------------------------------------------
  !!    Update solution: small negative numbers are floored to 
  !!    gr_hypreFloor if gr_hypreUseFloor is true.
  !!    Required in the context of MGD.
  !!-----------------------------------------------------------------------  
  call HYPRE_SStructVectorGather(gr_hypreVecX, ierr)  
  
  var = 0
  !print*,gr_hypreSolnIsDelta;stop !this is false
  !print*, "gr_hypreSolnIsDelta=", gr_hypreSolnIsDelta
  !pause
  do lb = 1, blockCount     
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     call Grid_getBlkPtr(blockID, solnVec)  
     call Grid_getBlkRefineLevel(blockID,level)                   
     
     part = level - gr_hypreRefineMIN
     
     datasize(1:MDIM)=blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1

 !!=========   
#ifdef FLASH_HYPRE_CUDA
      dataLen=product(dataSize(1:NDIM))*gr_hypreNVars
      stat = device_malloc_managed(int(dataLen * 8, int64), p_values)
      call c_f_pointer(p_values, BoxVal, [product(dataSize(1:NDIM)),gr_hypreNVars])
#else
      allocate(BoxVal(product(dataSize(1:NDIM)),gr_hypreNVars))
#endif
 !!===========    

     if (.NOT. skipUpdate) then
        !BoxVal = 0.0 !! 1) This line seems causing race condtion issues on gpu, commented out B.Liu 04/14/23
       
        do var = 0, gr_hypreNVars - 1
           !! Use GetBoxValues more efficient then GetValues.
           call HYPRE_SStructVectorGetBoxValues(gr_hypreVecX, part,gr_hypreLower(lb,1:NDIM), &
             gr_hypreUpper(lb,1:NDIM), var, BoxVal(:,var+1), ierr)
        end do
        
        !! 2) This line is needed if the initiaizing line of 1) above is presented, otherwise race condtion issue happens on gpu
        !!    I keep it here to be secure  B.Liu 04/14/23 
        call syncDevice()


        do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
           do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
              do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)                      

                 ii = (k-blkLimits(LOW,KAXIS)+1)                                +  &
                      (j-blkLimits(LOW,JAXIS))*dataSize(KAXIS)                  +  &
                      (i-blkLimits(LOW,IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)

#ifdef MAGX_VAR
                 if (iVar == MAGX_VAR) then
                    oldBx = solnVec(iVar,i,j,k)
                    oldBy = solnVec(iVar+1,i,j,k)
                    oldBz = solnVec(iVar+2,i,j,k)
                    if (gr_hypreSolnIsDelta) then
                       solnVec(iVar,i,j,k) = BoxVal(ii,1)     !! DEV: + ...
                       solnVec(iVar+1,i,j,k) = BoxVal(ii,2)   !! DEV: + ...
                       solnVec(iVar+2,i,j,k) = BoxVal(ii,3)   !! DEV: + ...
                    else
                       solnVec(iVar,i,j,k) = BoxVal(ii,1)
                       solnVec(iVar+1,i,j,k) = BoxVal(ii,2)
                       solnVec(iVar+2,i,j,k) = BoxVal(ii,3)
                    end if
                    if (useFloorLoc) then
                       if (sign(1.0,oldBx)*solnVec(iVar,i,j,k) < floorLoc) &
                          solnVec(iVar,i,j,k) = sign(floorLoc,oldBx)
                       if (sign(1.0,oldBy)*solnVec(iVar+1,i,j,k) < floorLoc) &
                          solnVec(iVar+1,i,j,k) = sign(floorLoc,oldBy)
                       if (sign(1.0,oldBz)*solnVec(iVar+2,i,j,k) < floorLoc) &
                          solnVec(iVar+2,i,j,k) = sign(floorLoc,oldBz)
                    end if
                 else
#endif
                    if (gr_hypreSolnIsDelta) then  !! thermal diffusion (or MAGZ)
                       solnVec(iVar,i,j,k) = BoxVal(ii,1) !! DEV: + ...
                    else
                       solnVec(iVar,i,j,k) = BoxVal(ii,1)
                    end if
                    if (useFloorLoc) then
                       if (solnVec(iVar,i,j,k) < floorLoc) solnVec(iVar,i,j,k) = floorLoc
                    end if
#ifdef MAGX_VAR
                 end if
#endif
              end do
           end do
        end do
     end if

     ! Zero out gr_hypreVecB for the next round.
     BoxVal = 0.0

     do var = 0, gr_hypreNVars - 1
        call HYPRE_SStructVectorSetBoxValues(gr_hypreVecB, part,gr_hypreLower(lb,1:NDIM), &
             gr_hypreUpper(lb,1:NDIM), var, BoxVal(:,var+1), ierr) 
     end do    
 
#ifdef FLASH_HYPRE_CUDA
     stat = device_free(p_values) !B.Liu
#else
    deallocate (BoxVal)
#endif
!!   
     call Grid_releaseBlkPtr(blockID, solnVec)
  end do !!blockID
  
  call Timers_stop("gr_hypreUpdateSoln") 
  
  return

contains

subroutine syncDevice()
#ifdef FLASH_HYPRE_CUDA
    integer(c_int) :: ierr
    ierr=cudaDeviceSynchronize()
    if (ierr /= 0) then
       write(*,*) 'Error synchronizing with device'
       stop
    end if
#endif
  end subroutine syncDevice
  
  
end subroutine gr_hypreUpdateSoln
