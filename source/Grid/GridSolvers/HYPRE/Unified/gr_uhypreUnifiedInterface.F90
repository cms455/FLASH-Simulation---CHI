#include "constants.h"
#include "Flash.h"
module gr_uhypreUnifiedInterface

  interface

      subroutine gr_uhypreCreateMatrix(problem, dt, theta, blockCount, blockList, Solution)
       use gr_uhypreData,     ONLY : HypreSolution
       use Grid_parabolicProblem
       implicit none
       !!-----------------------------------------------------------------------
       !!         ARGUMENTS
       !!-----------------------------------------------------------------------
       type(parabolicProblemParms), intent(IN) :: problem
       real,    intent(IN) :: dt
       real,    intent(IN) :: theta !multiplier for gradient terms
       integer, intent(IN) :: blockCount
       integer,dimension(blockCount),intent(IN) :: blockList
       type(HypreSolution), intent(in) :: Solution
     end subroutine gr_uhypreCreateMatrix

     subroutine gr_uhypreDestroyGrid(Solution)
       use gr_uhypreData  
       implicit none    
       type(HypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreDestroyGrid

     subroutine gr_uhypreExchangeFacB (FaceMap, EdgeMap, blockCount, blockList, avgMethod)
       use gr_uhypreData, ONLY: indexmapdef
       implicit none  
       type(indexmapdef), dimension(:), intent(IN) :: FaceMap, EdgeMap
       integer,intent(IN) :: blockCount
       integer, dimension(blockCount),intent(IN):: blockList
       integer, intent(IN) :: avgMethod
     end subroutine gr_uhypreExchangeFacB

     subroutine gr_uhypreGetFaceB (direction, iFactorB, blkLimits, blkLimitsGC, solnVec, flux, area, avgMethod, blockID)
       implicit none  
       integer, intent(IN) :: direction
       integer, dimension(:), intent(IN) :: iFactorB
       integer, intent(IN) :: blkLimits (2,MDIM) 
       integer, intent(IN) :: blkLimitsGC (2,MDIM)  
       real, intent(IN)    :: solnVec(NUNK_VARS, blkLimitsGC(HIGH,IAXIS), &
            blkLimitsGC(HIGH,JAXIS), &
            blkLimitsGC(HIGH,KAXIS))     
       real, intent(INOUT) :: flux(:,:,:,:,:)
       real, intent(IN) :: area(:,:,:)
       integer, intent(IN) :: avgMethod
       integer, intent(in) :: blockID
     end subroutine gr_uhypreGetFaceB

     subroutine gr_uhypreGetEdgeB (direction, edgedirection, iFactorB, blkLimits, blkLimitsGC, solnVec, edge, avgMethod, blockID)
       implicit none  
       integer, intent(IN) :: direction
       integer, intent(IN) :: edgedirection
       integer, dimension(:), intent(IN) :: iFactorB
       integer, intent(IN) :: blkLimits (2,MDIM) 
       integer, intent(IN) :: blkLimitsGC (2,MDIM)  
       real, intent(IN)    :: solnVec(NUNK_VARS, blkLimitsGC(HIGH,IAXIS), &
            blkLimitsGC(HIGH,JAXIS), &
            blkLimitsGC(HIGH,KAXIS))     
       real, intent(INOUT) :: edge(:,:,:,:,:)
       integer, intent(in) :: avgMethod
       integer, intent(in) :: blockID
     end subroutine gr_uhypreGetEdgeB


     subroutine gr_uhypreGridStatus (blockCount, blockList, Solution)
       use gr_uhypreData, ONLY: HypreSolution
       implicit none

       integer, intent(IN):: blockCount  
       integer, dimension(blockCount),intent(IN):: blockList
       type(HypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreGridStatus


     subroutine gr_uhypreSetIniGuess (iVar, blockCount, blockList, Solution)  
       use gr_uhypreData,     ONLY : HypreSolution  
       implicit none  
       integer,dimension(:), intent(IN) :: iVar
       integer,intent(IN) :: blockCount
       integer,intent(IN) :: blockList (blockCount)
       type(HypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreSetIniGuess

     subroutine gr_uhypreSetupGrid (blockCount, blockList, Solution)
       use gr_uhypreData,     ONLY : HypreSolution
       integer,                      intent(IN) :: blockCount
       integer,dimension(blockCount),intent(IN) :: blockList
       type(HypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreSetupGrid

     subroutine gr_uhypreSetupSolver (Solution)
       use gr_uhypreData,     ONLY : HypreSolution
       type(HypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreSetupSolver

     subroutine gr_uhypreSolve(Solution)  
       use gr_uhypreData,     ONLY : HypreSolution
       type(HypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreSolve

  subroutine gr_uhypreUpdateMatrix(problem, dt, blockCount, blockList, Solution )

       use gr_uhypreData,     ONLY : HypreSolution
       use Grid_parabolicProblem
       type(parabolicProblemParms), intent(IN) :: problem
       real, intent(IN)    :: dt 

       integer, intent(IN) :: blockCount
       integer, intent(IN) :: blockList(:)

       type(HypreSolution), intent(IN) :: Solution !Used to keep track of which equation we are solving (currently used by hypre to cache appropriate matrices, stencils, grids, etc...)
     end subroutine gr_uhypreUpdateMatrix

     subroutine gr_uhypreUpdateSoln (iVar, blockCount, blockList, Solution)
       use gr_uhypreData,     ONLY : HypreSolution
       integer,intent(IN), dimension(:) :: iVar
       integer,intent(IN) :: blockCount
       integer,intent(IN) :: blockList (blockCount)
       type(hypreSolution), intent(inout) :: Solution
     end subroutine gr_uhypreUpdateSoln
  end interface
end module gr_uhypreUnifiedInterface
