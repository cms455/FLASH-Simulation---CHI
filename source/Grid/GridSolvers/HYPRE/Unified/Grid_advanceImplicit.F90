!!****if* source/Grid/GridSolvers/HYPRE/Unified/Grid_advanceImplicit
!!
!! NAME
!!
!!  Grid_advanceImplicit
!!
!! SYNOPSIS
!!
!!
!!  DESCRIPTION 
!!
!!      This routine advances a generalized diffusion operator of the form
!!           A_i \frac{\partial U_i}{\partial t} =  C_{ij}U_j + \partial_k B_{ijkl} \partial_l U_j + D_i
!!      Where the various coefficients (ie A_i) is built using constant factors problem%FactorA(i) and local coefficients 
!!      that have been stored in the solnvec(problem%FactorA(i))
!!          A_i = problem%FactorA(i)*solnvec(problem%FactorA(i))
!!      And the same for B, C, and D
!!      And the variable to solve for
!!        U_i = solnvec(problem%iVar(i))
!!      Bctypes and BCValues store the type of boundary condition at each of the possible 6 domain boundaries as well as values for the unknown variables - or potentially fluxes of quantities (usually energy) associated with the variable
!!      dt is the time step and problem%theta allows for controlling the degree of implicitness
!!
!! ARGUMENTS
!!
!!   problem%iVar(:)              : Indices in SolnVec for local value to solve for in U_i term
!!   problem%FactorA(:)          : Indices in SolnVec for local multiplier to use in A_i term
!!   problem%FactorA(:)           : Constant coefficient to use in A_i term
!!   problem%iFactorBMap(:)       : List of indices in solnvec for unique transport coefficients
!!   problem%FactorB(:,:,:,:)    : Indices in problem%iFactorBMap for local multiplier to use in B_ijkl terms
!!   problem%FactorB(:,:,:,:)     : Constant coefficient to use in B_ijkl terms
!!   problem%FactorC(:,:)        : Indices in SolnVec for local multiplier to use in C_ij terms
!!   problem%FactorC(:,:)         : Constant coefficient to use in C_ij terms
!!   problem%FactorD(:)          : Indices in SolnVec for local multiplier to use in D_i term
!!   problem%FactorD(:)           : Constant coefficient to use in D_i term
!!   problem%bcTypes(:,:)         : Presently OUTFLOW, VACUUM, DIRICHLET are supported, with additional limited support for OUTSTREAM.
!!   problem%bcValues(:,:)        : Values of problem%iVar,problem%FactorB, or problem%Flux on boundary depending on corresponding problem%bcTypes
!!   dt                   : The time step.
!!   problem%theta                : varies scheme (0-> Explicit, 1-> backward euler, 0.5 -> Crank Nicholson
!!
!! SIDE EFFECTS
!!
!!
!! NOTES
!!  This implementation should eventually...
!!    * supports: 
!!           1D, 2D, 3D Cartesian PARAMESH (with local refinement)
!!           1D, 2D, 3D Cartesian in UG (3D untested).
!!           1D Spherical in PARAMESH/UG
!!           1D, 2D Cylindrical in PARAMESH/UG (R-Z)
!!
!!    *  uses HYPRE library to solve AX = B
!!
!!
!!***

!!REORDER(4): solnVec

subroutine Grid_advanceImplicit(problem, dt)
  
  use Grid_parabolicProblem
  use Grid_data,        ONLY : gr_meshMe, gr_meshcomm
  use Timers_interface, ONLY : Timers_start, Timers_stop
  use Logfile_interface, ONLY: Logfile_stamp
  use Driver_interface, ONLY : Driver_abortFlash
!  use gr_interface,     ONLY : gr_uhypreCreateMatrix, gr_hypreComputeB,    &
!                               gr_uhypreGridStatus
!  use gr_hypreLocalInterface, ONLY: gr_uhypreExchangeFacB
 use Grid_interface,   ONLY : Grid_getListOfBlocks
!                               Grid_getBlkPtr, Grid_releaseBlkPtr,        &
!                               Grid_getBlkIndexLimits, Grid_getBlkData,   &
!                               Grid_getBlkRefineLevel
  
  use gr_uhypreUnifiedInterface
  use gr_uhypreData,   ONLY   : hypreSolution,  gr_hypreMaxCoeffs, gr_hypreSolutions

  implicit none

#include "Flash.h"
#include "constants.h"
#include "Flash_mpi.h"

  type(parabolicProblemParms), intent(IN) :: problem
  real, intent(IN)    :: dt 

  integer :: blockCount
  integer :: blockList(MAXBLOCKS)
  integer :: nVars

  integer :: nTransportCoeffs
  integer, dimension(product(shape(problem%FactorB))) :: iFactorBnonZero
  integer, dimension(gr_hypreMaxCoeffs) :: iFactorBUniq

  type(HypreSolution), pointer :: Solution

  integer :: ierr
  call Timers_start("Grid_advanceImplicit")   
  
  solution => gr_hypreSolutions(problem%iSolution)
  nVars=size(problem%iVar,1)

  ! Need to figure out what transport coefficients in the rank 4 problem%FactorB are needed to be synced

  ! First find all the non-zero entries
!  n=count(problem%FactorB /= 0)
!  iFactorBnonZero(1:n)=pack(problem%FactorB, problem%FactorB /= 0)

  ! Now determine how many of them are unique - and assign a mapping for each unique value to 1, 2, ..., nunique
!  nunique=0
!  problem%iFactorBMap=0
!  do i=1,n
!     if (.not.any(problem%FactorBNonZero(i) == iFactorBUniq(1:nunique))) then
!        nunique=nunique+1
!        problem%FactorBuniq(nunique)=problem%FactorBNonZero(i)
!        where(problem%FactorB == problem%FactorBuniq(nunique)) problem%iFactorBMap = nunique
!     end if
!  end do
     

!!$  call Timers_start("Implicit Barrier")
!!$  call MPI_Barrier (gr_meshcomm, ierr)
!!$  call Timers_stop ("Implicit Barrier")
  
  !print*,problem%theta; stop

  call Grid_getListOfBlocks(LEAF,blockList,blockCount)
  
  !!-----------------------------------------------------------------------
  !!     1.  Do we need to reset HYPRE grid ?, has the underlying AMR
  !!         mesh been modified ?, is this the first call to HYPRE ?
  !!         Only in AMR is this routine meaningful.
  !!-----------------------------------------------------------------------
  call gr_uhypreGridStatus (blockCount, blockList, solution)  
  
  !!-----------------------------------------------------------------------
  !!     2. Exchange problem%FactorB across processors. Needs to be done only in
  !!        PARAMESH / AMR, if UG the function will return without any action.
  !!-----------------------------------------------------------------------
  if (solution%nParts > 1) call gr_uhypreExchangeFacB (solution%FaceMap, solution%EdgeMap, blockCount, blockList, problem%avgMethod)  

  !!-----------------------------------------------------------------------
  !!     3. Set initial guess for solver typically 
  !!        problem%iVar at previous time step is used.
  !!-----------------------------------------------------------------------
  call gr_uhypreSetIniGuess (problem%iVar, blockCount, blockList, Solution)      
  !!-----------------------------------------------------------------------
  !!     4. Compute div B grad terms of a matrix with an implicit/explicit multiplier
  !!        And calculate contributions to RHS from fixed value/gradient boundary conditions
  !!        Then multiply the explicit contribution to the gradients to the RHS
  !!-----------------------------------------------------------------------


  if (problem%theta == 0.0) then !! Fully explicit
     call gr_uhypreCreateMatrix(problem, dt, 1.0, blockCount, blockList, Solution)          
     call HYPRE_SStructMatrixMatvec (1.0, solution%matA, Solution%vecX, 1.0, Solution%vecB, ierr)
     if (ierr .NE. 0) then
        call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixMatVec!')
     end if

  else
     !  Use (-problem%theta) for the multiplier since that will give us the implicit matrix used for the actual linear solve and avoid extra Hypre calls
     !  Calculate the contribution to the RHS from the explicit part of the gradients by multiplying the matrix by (1-problem%theta) 
     !  and divide by (-problem%theta) to undo the scaling in step 1

     call gr_uhypreCreateMatrix(problem, dt, -problem%theta, blockCount, blockList, Solution)
     call HYPRE_SStructMatrixMatvec (-(1.0-problem%theta)/problem%theta, Solution%matA, Solution%vecX, 1.0, Solution%vecB, ierr)
     if (ierr .NE. 0) then
        call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixMatVec!')
     end if

  end if
    
  !!-----------------------------------------------------------------------
  !!     6.  Finalize computation of the actual A matrix in AX=B, all terms.
  !!         - add term from Factor A to diagonal
  !!         - add term from Factor C to diagonal
  !!     6a. Finalize computation of the RHS vector B in AX=B, all terms.
  !!         - add term from Factor A
  !!         - (do not add term from Factor C - not currently included in RHS)
  !!         - add term from "Factor D"
  !!-----------------------------------------------------------------------

  call gr_uhypreUpdateMatrix(problem, dt, blockCount, blockList, Solution)


!  call HYPRE_SStructMatrixPrint('matA', Solution%MatA, 0, ierr)
!  call HYPRE_SStructVectorPrint('vecB', Solution%VecB, 0, ierr)
!  call HYPRE_SStructVectorPrint('vecX', Solution%VecX, 0, ierr)
!  stop   
    
  !!-----------------------------------------------------------------------
  !!     7. Solve AX = B
  !!-----------------------------------------------------------------------
  call gr_uhypreSolve (Solution)
  
  !!-----------------------------------------------------------------------
  !!     8. Update unk variable using X.
  !!-----------------------------------------------------------------------
  call gr_uhypreUpdateSoln (problem%iVar, blockCount, blockList,Solution)  

!  call HYPRE_SStructVectorPrint('solution', Solution%VecX, 0, ierr)
  
  call Timers_stop("Grid_advanceImplicit") 
  
  
end subroutine Grid_advanceImplicit
