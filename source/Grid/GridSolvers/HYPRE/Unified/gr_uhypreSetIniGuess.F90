!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreSetIniGuess
!!
!!  NAME 
!!
!!  gr_uhypreSetIniGuess
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreSetIniGuess (integer,intent(IN) :: iVar,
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
!!   routine is called. That is typically done in gr_uhypreSetupGrid.
!!
!!   For diffusion problems, the vector gr_hypreVecX is not just used
!!   for feeding into HYPRE Solve routines as an initial guess, but
!!   also for constructing parts of the r.h.s. vector, gr_hypreVecX, by
!!   matrix-vector multiplication before the HYPRE Solve.
!!
!!
!! SEE ALSO
!!
!!  gr_uhypreSetupGrid
!!  Grid_advanceDiffusion
!!
!!***

!!REORDER(4): solnVec


subroutine gr_uhypreSetIniGuess (iVar, blockCount, blockList, Solution)
  
  use gr_uhypreData,     ONLY : HypreSolution

  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_getBlkRefineLevel
  use Timers_interface, ONLY : Timers_start, Timers_stop  
  
  implicit none
  
#include "Flash.h"  
#include "constants.h"
#include "HYPREf.h"  
  
  integer,dimension(:), intent(IN) :: iVar
  integer,intent(IN) :: blockCount
  integer,intent(IN) :: blockList (blockCount)
  type(HypreSolution), intent(inout) :: Solution

  
  !! LOCAL VARIABLES
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits  
  integer :: blockID,part,level,var
  integer :: i, j, k, lb, ierr, pos(NDIM)
  integer :: ii
  real, allocatable, dimension(:) :: BoxVal
  integer :: datasize(MDIM)
  
  call Timers_start("gr_uhypreSetIniGuess")     
  
  if (blockCount > 0) then

#ifdef FIXEDBLOCKSIZE
     
     call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)         
     datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1          
     allocate(BoxVal(product(dataSize(1:NDIM))))  
#endif



     do lb = 1, blockCount  
        blockID = blockList(lb)

#ifndef FIXEDBLOCKSIZE
        call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)         
        datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1          
        allocate(BoxVal(product(dataSize(1:NDIM))))  
#endif        

        !     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
        call Grid_getBlkPtr(blockID,solnVec)  
        
        !     call Grid_getBlkRefineLevel(blockID,level)       
        !     part = level - gr_hypreRefineMIN
        
        do var = 1, size(iVar)
           
           ! Seems like this loop could be done i j k ordering - and then just increment ii instead?
           ! Less efficient in terms of solnvec access - but more efficient in terms of boxval access?
           ii=0
           do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
              do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
                 do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)                            
                    ii=ii+1                 ! Since we are ordering things normally - we can just increment ii
                    
                    ! ii = (k-blkLimits(LOW,KAXIS)+1)                                +  &
                    !      (j-blkLimits(LOW,JAXIS))*dataSize(KAXIS)                  +  &
                    !      (i-blkLimits(LOW,IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)            
                    BoxVal(ii) = solnVec(iVar(var),i,j,k)                 
                 end do
              end do
           end do
           
           !! Initial guess
           call HYPRE_SStructVectorSetBoxValues(Solution%VecX, Solution%part(lb),Solution%blockBounds(1:NDIM,1,lb),&
                                                Solution%blockBounds(1:NDIM,2,lb), var-1, BoxVal, ierr)
        end do
        call Grid_releaseBlkPtr(blockID, solnVec)    
        
#ifndef FIXEDBLOCKSIZE
        deallocate(BoxVal)
#endif

     end do

#ifdef FIXEDBLOCKSIZE
     deallocate(BoxVal)
#endif
  end if
  
  call HYPRE_SStructVectorAssemble(Solution%VecX, ierr)    
  
  call Timers_stop("gr_uhypreSetIniGuess") 
  
  return
  
end subroutine gr_uhypreSetIniGuess
