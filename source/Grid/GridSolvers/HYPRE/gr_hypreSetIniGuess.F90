!!****if* source/Grid/GridSolvers/HYPRE/gr_hypreSetIniGuess
!!
!!  NAME 
!!
!!  gr_hypreSetIniGuess
!!
!!  SYNOPSIS
!!
!!  call gr_hypreSetIniGuess (integer,intent(IN) :: iVar,
!!                            integer,intent(IN) :: blockCount,
!!                            integer,intent(IN) :: blockList (blockCount))
!!
!!  DESCRIPTION 
!!    This routine sets the initial guess, often called x_0 in algorithm
!!    descriptions, for AX=B.
!!
!!    For diffusion problems, this just the value of the solution variable
!!    given by iVar from the previous time step.
!!
!! ARGUMENTS
!!   iVar       : Variable on which the diffusion operation is
!!                performed (e.g., TEMP_VAR)
!!   blockCount : The number of blocks in the list.   
!!   blockList  : The list of blocks on that should be copied.
!!
!!
!! SIDE EFFECTS
!!
!!  On return, the values of iVar in blocks of UNK have been copied into the
!!  HYPRE SStruct vector object given by the handle gr_hypreVecX.
!!  The vector is assembled.
!!  
!! NOTES
!!
!!   Uses HYPRE library.
!!
!!   It is assumed that the HYPRE SStruct vector object given by the
!!   handle gr_hypreVecX has been created and initialized before this
!!   routine is called. That is typically done in gr_hypreSetupGrid.
!!
!!   For diffusion problems, the vector gr_hypreVecX is not just used
!!   for feeding into HYPRE Solve routines as an initial guess, but
!!   also for constructing parts of the r.h.s. vector, gr_hypreVecX, by
!!   matrix-vector multiplication before the HYPRE Solve.
!!
!!
!! SEE ALSO
!!
!!  gr_hypreSetupGrid
!!  Grid_advanceDiffusion
!!
!!***

!!REORDER(4): solnVec

subroutine gr_hypreSetIniGuess (iVar, blockCount, blockList)
  
  use gr_hypreData,     ONLY : gr_hypreVecX, gr_hypreLower, &
                               gr_hypreRefineMIN, gr_hypreUpper, &
                               gr_hypreNVars
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_getBlkRefineLevel
  use Timers_interface, ONLY : Timers_start, Timers_stop  

#ifdef FLASH_HYPRE_CUDA
  use, intrinsic :: iso_c_binding   
  use, intrinsic :: iso_fortran_env, only: int64 
  use gr_hypreCudaWrapper
#endif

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
  integer :: blockID,part,level,var
  integer :: i, j, k, lb, ierr, pos(NDIM)
  integer :: ii

#ifdef FLASH_HYPRE_CUDA
  real, pointer :: BoxVal(:) 
  type(c_ptr) :: p_values
  integer :: dataLen
#else
  real, allocatable, dimension(:) :: BoxVal
#endif

  integer :: stat
  integer :: datasize(MDIM)
  integer :: iVarLoc 
      
  call Timers_start("gr_hypreSetIniGuess")     
  
  iVarLoc = iVar  

  do lb = 1, blockCount  
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     call Grid_getBlkPtr(blockID,solnVec)  

     call Grid_getBlkRefineLevel(blockID,level)       
     part = level - gr_hypreRefineMIN
     
     datasize(1:MDIM)=blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1     

#ifdef FLASH_HYPRE_CUDA
     dataLen=product(dataSize(1:NDIM))
     stat = device_malloc_managed(int(dataLen * 8, int64), p_values)
     call c_f_pointer(p_values, BoxVal, [dataLen])
#else
     allocate(BoxVal(product(dataSize(1:NDIM))))     
#endif

     do var = 0, gr_hypreNVars - 1 
        BoxVal = 0.0
        
        do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
           do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
              do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)                            
                 
                    ii = (k-blkLimits(LOW,KAXIS)+1)                                +  &
                         (j-blkLimits(LOW,JAXIS))*dataSize(KAXIS)                  +  &
                         (i-blkLimits(LOW,IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)            
#ifdef MAGX_VAR
                    if (ivar == MAGX_VAR) then
                        ivarLoc = MAGX_VAR + var   !!  Bx, By, Bz
                        BoxVal(ii) = solnVec(iVarLoc,i,j,k)               
                    else 
#endif
                       BoxVal(ii) = solnVec(iVar,i,j,k)               
#ifdef MAGX_VAR
                    endif
#endif

              end do
           end do
        end do
     
       !print*, "lb=", lb, "var=", var, ", part=", part, ", gr_hypreNVars=", gr_hypreNVars
       !print*, "gr_hypreLower(lb,1:NDIM)=", gr_hypreLower(lb,1:NDIM), "; gr_hypreUpper(lb,1:NDIM)=", gr_hypreUpper(lb,1:NDIM)
        !! Initial guess
        call HYPRE_SStructVectorSetBoxValues(gr_hypreVecX, part,gr_hypreLower(lb,1:NDIM), &
             gr_hypreUpper(lb,1:NDIM), var, BoxVal(:), ierr)               
       !print*, "after HYPRE_SStructVectorSetBoxValues, ierr=", ierr 
     end do  !! var loop
#ifdef FLASH_HYPRE_CUDA
      stat = device_free(p_values) !B.Liu
#else
     deallocate (BoxVal)
#endif
  call Grid_releaseBlkPtr(blockID, solnVec)    
     
  end do
  
  call HYPRE_SStructVectorAssemble(gr_hypreVecX, ierr)  
  
  call Timers_stop("gr_hypreSetIniGuess") 
  
  return
  
end subroutine gr_hypreSetIniGuess
