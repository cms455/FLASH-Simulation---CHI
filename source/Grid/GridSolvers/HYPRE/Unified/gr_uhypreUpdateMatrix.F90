  !!-----------------------------------------------------------------------
  !!     6.  Finalize computation of the actual A matrix in AX=B, all terms.
  !!         - add term from Factor A to diagonal
  !!         - add term from Factor C to diagonal (or inter variable diagonal)
  !!     6a. Finalize computation of the RHS vector B in AX=B, all terms.
  !!         - add term from Factor A
  !!         - (do not add term from Factor C - not currently included in RHS regardless of problem%theta)
  !!         - add term from "Factor D"
  !!-----------------------------------------------------------------------

  subroutine gr_uhypreUpdateMatrix(problem, dt, blockCount, blockList, Solution )
  use gr_uhypreData, only : HypreSolution
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
       Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, Grid_getDeltas, &
       Grid_getBlkCornerID, Grid_getCellCoords, Grid_getFluxData, Grid_getBlkData, Grid_getDeltas, Grid_getBlkRefineLevel

  use Grid_data,        ONLY : gr_meshMe, gr_meshcomm
  use Grid_parabolicProblem

  implicit none
#include "Flash.h"
#include "constants.h"
#include "Flash_mpi.h"

  type(parabolicProblemParms), intent(IN) :: problem
  real, intent(IN)    :: dt 


  integer, intent(IN) :: blockCount
  integer, intent(IN) :: blockList(:)

  type(HypreSolution), intent(INOUT) :: Solution !Used to keep track of which equation we are solving (currently used by hypre to cache appropriate matrices, stencils, grids, etc...)

  integer :: mylevel, mypart, var, ii,i,j,k, ierr, diagEntry, hypreVar
  real, allocatable :: BoxVal(:,:),prevBoxVal(:)
  real, allocatable :: RHSVal(:)
  integer :: datasize(MDIM)
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer :: blockID, lb
  real, allocatable :: cellVolumes(:,:,:)
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits   
  character(len=32) :: matfile



  real, dimension(size(problem%iVar)) :: normAllDiagEst
  logical :: estimPrec
  real :: relevantNorm

  integer :: nVar ! Number of variables (size of A and D arrays and rank of square matrix C)

  integer :: var2


  nvar=Solution%nvars


  
  estimPrec = (Solution%autoAbsTolFact .NE. 0.0)

  normAllDiagEst = 0.0
111 format(A,1x,ES20.13)

  do lb = 1, blockCount 
     
     blockID = blockList(lb)
     
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     call Grid_getBlkPtr(blockID, solnVec)
     call Grid_getBlkRefineLevel(blockID,mylevel)

     mypart = mylevel - Solution%refineMIN
     
     datasize(1:MDIM) = blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1         
     
     allocate(cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)))
     
     call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR,          &
          blkLimits(LOW,:), cellVolumes,datasize)      
     
     allocate(BoxVal(product(dataSize(1:NDIM)),nVar))
     allocate(prevBoxVal(product(dataSize(1:NDIM))))
     allocate(RHSVal(product(dataSize(1:NDIM))))     


     do var=1, nVar
        
        
        if (estimPrec) then           
           call HYPRE_SStructMatrixGetBoxValues(Solution%matA, mypart, Solution%blockBounds(:,1,lb), & 
                Solution%blockBounds(:,2,lb), var-1, 1, Solution%MC%stencil%nstencils*(var-1), prevBoxVal(:), ierr)
           if (ierr .NE. 0) then
              call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixGetBoxValues!')
           end if
        end if
        
        ii=0
        BoxVal=0
        RHSVal=0
        do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
           do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
              do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
                 
                 ii = ii+1                 
                 
                 if (problem%iFactorA(var) == 0) then
                    BoxVal(ii,var) = problem%FactorA(var)*cellVolumes(i,j,k)
                 else
                    BoxVal(ii,var) = problem%FactorA(var)*solnVec(problem%iFactorA(var),i,j,k)*cellVolumes(i,j,k)
                 end if
                 RHSVal(ii) = BoxVal(ii,var)*solnVec(problem%iVar(var),i,j,k) !Initial Values are put on the RHS
                 if (problem%iFactorD(var) /= 0) then
                    RHSVal(ii) =  RHSVal(ii) + problem%FactorD(var)*SolnVec(problem%iFactorD(var),i,j,k)*cellVolumes(i,j,k)*dt
                 end if
                 if (estimPrec) normAllDiagEst(var) = normAllDiagEst(var) + Solution%floor**2 / (BoxVal(ii,var)+prevBoxVal(ii))
                 
                 do var2=1,nVar
                    if (problem%iFactorC(var,var2) /= 0) then
                       BoxVal(ii,var2) = BoxVal(ii,var2) + &
                                         dt*problem%FactorC(var,var2)*solnVec(problem%iFactorC(var, var2),i,j,k)*cellVolumes(i,j,k)
                    end if
                 end do
                 
              end do
           end do
        end do

        call HYPRE_SStructVectorAddToBoxValu(Solution%vecB, mypart, Solution%blockBounds(:,1,lb), &
             Solution%blockBounds(:,2,lb), var-1, RHSVal(:), ierr)
        
              if (ierr .NE. 0) then
                 call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructVectorAddToBoxValues!')
              end if


        do var2=1,nVar
           if (problem%iFactorC(var,var2)/=0 .or. var2 == var) then
              call HYPRE_SStructMatrixAddToBoxValu(Solution%matA, mypart, Solution%blockBounds(:,1,lb), & 
                   Solution%blockBounds(:,2,lb), var-1, 1, sum(Solution%MC%stencil(var,1:var2-1)%nstencils), BoxVal(:,var2), ierr)     

              if (ierr .NE. 0) then
                 call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixAddToBoxValues!')
              end if
           end if

        end do
     end do
     call Grid_releaseBlkPtr(blockID, solnVec)
     
     deallocate (BoxVal)
     deallocate (prevBoxVal)
     deallocate (RHSVal)
     deallocate(cellVolumes)
     
  end do
  
  
!  call HYPRE_SStructMatrixPrint('matrixA' // char(0), Solution%matA, 0, ierr)
!  call HYPRE_SStructVectorPrint('vecX' // char(0), Solution%vecX, 0, ierr)
!  call HYPRE_SStructVectorPrint('vecB' // char(0), Solution%vecB, 0, ierr)


  if (estimPrec) then
     call MPI_ALLREDUCE(MPI_IN_PLACE,normAllDiagEst,nVar,FLASH_REAL,MPI_SUM,&
          gr_meshComm,ierr)
  end if

  if (estimPrec) then
     normAllDiagEst = sqrt(normAllDiagEst)
     if (gr_meshMe==MASTER_PE .AND. .FALSE.) then
        print 111,"AllDiag-C norm estimates:   ", normAllDiagEst
     end if
  end if
  

  if (estimPrec) then
     relevantNorm = maxval(normAllDiagEst) * Solution%AutoAbsTolFact !gr_uhypreSolverAutoABsTOlFact should be a vector?
     if (gr_meshMe==MASTER_PE .AND. Solution%printSolveInfo) then
        print 111,"proposed abs tol (norm ALL):", relevantNorm
     end if

     
     Solution%absTolEff = relevantNorm

     if (Solution%absTol > 0.0) Solution%absTolEff = max(Solution%absTolEff, Solution%absTol)
  else
     if (Solution%absTol > 0.0) Solution%absTolEff = Solution%absTol
  end if
end subroutine gr_uhypreUpdateMatrix
