!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreUpdateSoln
!!
!!  NAME 
!!
!!  gr_uhypreUpdateSoln
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreUpdateSoln (integer,intent(IN) :: iVar,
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


subroutine gr_uhypreUpdateSoln (iVar, blockCount, blockList, Solution)
  
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_getBlkRefineLevel
  use gr_uhypreData
  use gr_solversData,   ONLY : dbgContextSolvers => gr_solversDbgContext
  use RadTrans_interface,ONLY: RadTrans_dbgContext_t,RadTrans_getDbgContextPtr
  use Timers_interface, ONLY : Timers_start, Timers_stop    
  
  implicit none
  
#include "Flash.h"  
#include "constants.h"
#include "HYPREf.h"  
  
  integer,intent(IN), dimension(:) :: iVar
  integer,intent(IN) :: blockCount
  integer,intent(IN) :: blockList (blockCount)
  type(hypreSolution), intent(inout) :: Solution
  
  !! LOCAL VARIABLES
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits  
  real :: values(1)
  integer :: blockID,part,level,var
  integer :: i, j, k, lb, ierr, pos(NDIM)
  integer :: ii
  real, allocatable, dimension(:,:) :: BoxVal
  integer :: datasize(MDIM)
  integer :: component
  type(RadTrans_dbgContext_t),pointer :: dbgContextRt
  logical :: skipUpdate
  logical :: lUseVectorFloor !Flag whether to keep sign of previous values for values with magnitude below floor
  real, dimension(size(ivar)) :: oldsol

  call Timers_start("gr_uhypreUpdateSoln")    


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
  
  call HYPRE_SStructVectorGather(Solution%VecX, ierr)  
  

  !print*,gr_hypreSolnIsDelta;stop !this is false
  do lb = 1, blockCount     
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     call Grid_getBlkPtr(blockID, solnVec)  
     call Grid_getBlkRefineLevel(blockID,level)                   
     
     part = level - Solution%RefineMIN
     
     datasize(1:MDIM)=blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1


     allocate(BoxVal(product(dataSize(1:NDIM)),Solution%NVars))
 
     if (.NOT. skipUpdate) then
        BoxVal = 0.0
        
        do var = 1, Solution%NVars
           !! Use GetBoxValues more efficient then GetValues.
           call HYPRE_SStructVectorGetBoxValues(Solution%VecX, part,Solution%blockBounds(1:NDIM,1,lb), &
                                                Solution%blockBounds(1:NDIM,2,lb), var-1, BoxVal(:,var), ierr)
        end do

        ii=0
        do k =  blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
           do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
              do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)                      
                 ii=ii+1

                 oldsol=solnvec(ivar,i,j,k)
                 solnVec(ivar,i,j,k)=BoxVal(ii,:)
                 select case(Solution%floorType)
                 case(gr_hypreNoFloor)
                    continue
                 case(gr_hypreScalarFloor)
                    do  var=1, Solution%NVars
                       if (solnVec(iVar(var),i,j,k) < Solution%floor) solnVec(iVar(var),i,j,k) = Solution%floor
                    end do
                 case(gr_hypreVectorFloor)
                    do  var=1, Solution%NVars
                       if (sign(1.0,oldsol(var))*solnVec(iVar(var),i,j,k) < Solution%floor) &
                            solnVec(iVar(var),i,j,k) = sign(Solution%floor,oldsol(var))
                    end do
                 end select
              end do
           end do
        end do
     end if
     
     ! Zero out Solution%VecB for the next round.
!     BoxVal = 0.0
!     do var = 1, Solution%NVars
!        call HYPRE_SStructVectorSetBoxValues(Solution%VecB, part,Solution%Lower(lb,1:NDIM), &
!             Solution%Upper(lb,1:NDIM), var-1, BoxVal(:,var), ierr) 
!     end do
     
     deallocate (BoxVal)
     
     call Grid_releaseBlkPtr(blockID, solnVec)
  end do
  
  call Timers_stop("gr_uhypreUpdateSoln") 
  
  return
  
end subroutine gr_uhypreUpdateSoln
