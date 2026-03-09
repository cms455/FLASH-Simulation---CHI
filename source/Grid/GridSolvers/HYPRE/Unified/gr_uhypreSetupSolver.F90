!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreSetupSolver
!!
!!  NAME 
!!
!! gr_uhypreSetupSolver
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreSetupSolver()
!!
!!
!!  DESCRIPTION 
!! This routine sets up the HYPRE solver object 
!! with it's associated PC. This routine is called only once.
!! 
!!
!! ARGUMENTS
!!
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES:
!!  The solvers are present in HYPRE. We provide support for multiple solvers. However,
!!  most of these solvers have too many knobs to tweak; with usability in mind, a few
!!  parameters have been selected which work fine for standard diffusion problems.
!!  
!!  However, no way are these parameters the best for all problems; if needed additional
!!  HYPRE interfaces can be exposed in this routine.
!!
!!  For now PCG, BiCGSTAB, GMRES, AMG are exposed as solvers.
!!          AMG, ILU can be used as PC.
!!
!!  Again each of these solvers/pc have variety of parameters which are problem specific
!!  and need to be tweaked based on the problem being solved.
!!
!!-----------------------------------------------------------------------
!!     These settings will give consistent results across
!!     different distributions / domain decompositions.
!!     NOTE: Information obtained from HYPRE team and should be used
!!           only for debug purposes.
!!-----------------------------------------------------------------------     
!!     call HYPRE_BoomerAMGCreate(gr_uhypreSolver, ierr)
!!     call HYPRE_BoomerAMGSetCoarsenType(gr_uhypreSolver,7, ierr) ! CLJP coarsening
!!     call HYPRE_BoomerAMGSetRelaxType(gr_uhypreSolver, 0, ierr) ! Jacobi-0, Chebyshev-16, FCF Jacobi-17, or l1 Jacobi-18
!!     call HYPRE_BoomerAMGSetMaxIter(gr_uhypreSolver, gr_hypreMaxIter, ierr)
!!     call HYPRE_BoomerAMGSetTol(gr_uhypreSolver, gr_hypreRelTol, ierr)  ! conv. tolerance     
!!
!!***

subroutine gr_uhypreSetupSolver (Solution)
  
!  use gr_uhypreData,  ONLY : gr_uhypreSolver, gr_hyprePC,         &
!                            gr_hypreRelTol, gr_hypreMaxIter,    &
!                            gr_hyprePCType, gr_uhypreSolverType, &    
!                            gr_hyprePrintSolveInfo, gr_hypreInfoLevel, &
!                            gr_hypreUse2Norm, gr_hypreRecomputeResidualP, &
!                            gr_hypreAbsTol, gr_hypreRecomputeResidual, &
!                            gr_hypreCfTol, gr_hypreRelChange, hypreSolution
  use gr_uhypreData, ONLY : hypreSolution
  use gr_solversData,ONLY : dbgContextSolvers => gr_solversDbgContext
  use Timers_interface, ONLY : Timers_start, Timers_stop  
  use RadTrans_interface,ONLY: RadTrans_dbgContext_t,RadTrans_getDbgContextPtr
  use Grid_data,     ONLY : gr_meshComm, gr_meshMe
  use gr_hypreLocalInterface, ONLY : hypre_describeerror
  use Driver_interface, ONLY : Driver_abortFlash

  
  implicit none
  
#include "Flash.h"
#include "constants.h"   
#include "HYPREf.h"
#include "HYPRE_config.h"
  
!!$  real,parameter :: gr_hypreAbsTol = 1.e-40
!!$  logical,parameter :: gr_hypreRelChange = .FALSE.
!!$  logical,parameter :: gr_hypreRecomputeResidual = .TRUE.
!!$  real,parameter :: gr_hypreCfTol = 0.99

  type(hypreSOlution), intent(inout) :: Solution
  integer ::  precond_id, ierr

  integer :: component, group
  type(RadTrans_dbgContext_t),pointer :: dbgContextRt

  integer :: sai_max_levels
  real    :: sai_threshold
  real    :: sai_filter     
  integer :: sai_sym

  call Timers_start("gr_uhypreSetupSolver")     


!  gr_hypreVecB=Solution%vecB
!  gr_hypreVecX=Solution%vecX
!  gr_hypreMatA=Solution%matA
!  gr_uhypreSolver=Solution%Solver
!  gr_uhypreSolverType=Solution%solverType
!  gr_hyprePrintSolveInfo=Solution%printSolveInfo
!  gr_hypreMaxIter=Solution%MaxIter
!  gr_hypreRelTol=Solution%relTol
!  gr_uhypreSolverAbsTolEff=Solution%absTolEff
!  gr_hyprePC=Solution%precond
!  gr_hyprePCType=Solution%precondType
!  gr_hypreInfoLevel=Solution%infoLevel
!  gr_hypreUse2Norm=Solution%use2norm
!  gr_hypreRecomputeResidualP=Solution%recomputeResidualP
!  gr_hypreAbsTol=Solution%absTol
!  gr_hypreRecomputeResidual=Solution%recomputeResidual
!  gr_hypreCfTol=Solution%CfTol
!  gr_hypreRelChange=Solution%relChange
  


  
  !!-----------------------------------------------------------------------
  !!     1.  Setup HYPRE Preconditioner object, if one is selected.
  !!-----------------------------------------------------------------------       

!!$  /*------------------------------------------------------------
!!$  * The precond_id flags mean :
!!$  *  0 - no preconditioner
!!$  *  1 - set up a ds preconditioner
!!$  *  2 - set up an amg preconditioner
!!$  *  3 - set up a pilut preconditioner
!!$  *  4 - set up a parasails preconditioner
!!$  *  5 - set up a euclid preconditioner (fix F90 interface in HYPRE).
!!$  *------------------------------------------------------------*/
  
  precond_id = 0
  
  call HYPRE_GetError(ierr)

  select case (Solution%precondType)         
     
  case (HYPRE_AMG)     
     
     precond_id = 2     
     
     ! call HYPRE_BoomerAMGCreate(Solution%precond, ierr)       
     ! call HYPRE_BoomerAMGSetMaxIter(Solution%precond, 1, ierr)
     ! call HYPRE_BoomerAMGSetTol(Solution%precond, 0.0, ierr)    
     ! call HYPRE_BoomerAMGSetCoarsenType(Solution%precond, 6, ierr)    
     ! call HYPRE_BoomerAMGSetRelaxType(Solution%precond, 6, ierr)     
     ! call HYPRE_BoomerAMGSetNumSweeps(Solution%precond, 1, ierr)      

     !! ADDITIONAL STUFF FROM ROB.
     call blabber("HYPRE_GetError")
     call HYPRE_BoomerAMGCreate(Solution%precond, ierr)         
     call blabber("HYPRE_BoomerAMGCreate")
     call HYPRE_BoomerAMGSetMaxIter(Solution%precond, 1, ierr)
     call blabber("HYPRE_BoomerAMGSetMaxIter")
     call HYPRE_BoomerAMGSetTol(Solution%precond, 0.0, ierr)    
     call HYPRE_BoomerAMGSetNumSweeps(Solution%precond, 1, ierr)     

     call HYPRE_BoomerAMGSetCoarsenType(Solution%precond, 10, ierr)
     call HYPRE_BoomerAMGSetInterpType(Solution%precond, 6, ierr)
     call HYPRE_BoomerAMGSetTruncFactor(Solution%precond, 0.0, ierr)

     ! nodal supposedly better for systems of PDES
     if (Solution%MC%multiVarCoupling) then
#if NDIM > 2
#ifdef HYPRE_RELEASE_NUMBER
#if HYPRE_RELEASE_NUMBER < 22100
        if (gr_meshMe .eq. 0) print *, 'HYPRE version: ', HYPRE_RELEASE_VERSION
        call Driver_abortFlash("need hypre >= 2.25 for multivar coupling in 3D")
#endif
#else
        if (gr_meshMe .eq. 0) print *, 'HYPRE version: ', HYPRE_RELEASE_VERSION
        call Driver_abortFlash("need hypre >= 2.25 for multivar coupling in 3D")
#endif
#endif
       call HYPRE_BoomerAMGSetRelaxType(Solution%precond, 8, ierr)     
       call HYPRE_BoomerAMGSetNodal(Solution%precond, 0, ierr)
       call HYPRE_BoomerAMGSetNumFunctions(Solution%precond, Solution%nVars, ierr)
       ! call HYPRE_BoomerAMGSetSmoothType(Solution%precond, 6, ierr)
       ! call HYPRE_BoomerAMGSetOverlap(Solution%precond, 2, ierr)
     else
       call HYPRE_BoomerAMGSetRelaxType(Solution%precond, 6, ierr)     
     endif

     call HYPRE_BoomerAMGSetPMaxElmts(Solution%precond, 4, ierr)
     call blabber("HYPRE_BoomerAMGSetPMaxElmts")

     !! RECOMMENDED 2013-01-09 BY ULRIKE YANG TO AVOID HYPRE 2.9.0b PROBLEM
     !! WITH COMMUNICATOR LEAK ("with certain MPI implementations").
     call HYPRE_BoomerAMGSetCycleRelaxType(Solution%precond, 6, 3, ierr)
     call blabber("HYPRE_BoomerAMGSetCycleRelaxType")
     call HYPRE_BoomerAMGSetCycleNumSweeps(Solution%precond, 3, 3, ierr)
     call blabber("HYPRE_BoomerAMGSetCycleNumSweeps")

!!$  !! For 3D
!!$  call HYPRE_ParCSRHybridSetPMaxElmts(amg_solver, 4, ierr)
     
     if (Solution%PrintSolveInfo) call HYPRE_BoomerAMGSetPrintLevel(Solution%precond,Solution%InfoLevel, ierr)           
     
  case (HYPRE_PARASAILS)
     
     precond_id = 4
     
     sai_max_levels = 1
     sai_threshold  = 0.1
     sai_filter     = 0.05
     sai_sym        = 1     
     
     call HYPRE_ParaSailsCreate(gr_meshcomm, Solution%precond, ierr)     
     call HYPRE_ParaSailsSetParams(Solution%precond, sai_threshold, sai_max_levels,ierr)
     call HYPRE_ParaSailsSetFilter(Solution%precond, sai_filter,ierr);
     call HYPRE_ParaSailsSetSym(Solution%precond, sai_sym,ierr)
     
     if (Solution%PrintSolveInfo) call HYPRE_ParaSailsSetLogging(Solution%precond,Solution%InfoLevel,ierr)         
     
  case (HYPRE_ILU)
     
     precond_id = 5 
     
     call HYPRE_EuclidCreate(gr_meshcomm, Solution%precond, ierr)             
     
     !! LEVELS OF FILL IN 
     call HYPRE_EuclidSetLevel(Solution%precond, 0, ierr)     

     !! 1 -> BILU or 0 -> PILU
     call HYPRE_EuclidSetBJ(Solution%precond, 1, ierr)     
     
     !if (Solution%PrintSolveInfo) call HYPRE_EuclidSetStats(Solution%precond,Solution%InfoLevel,ierr)
     
  end select
  
  !!-----------------------------------------------------------------------
  !!     2.  Setup HYPRE solver object, associate a PC with it.
  !!-----------------------------------------------------------------------    


  select case (Solution%SolverType)
     
  case (HYPRE_PCG)     
     call HYPRE_parCSRPCGCreate(gr_meshComm, Solution%Solver, ierr)
     call blabber("HYPRE_parCSRPCGCreate")
     call HYPRE_ParCSRPCGSetTol(Solution%Solver, Solution%RelTol, ierr)          
     call HYPRE_ParCSRPCGSetMaxIter(Solution%Solver, Solution%MaxIter, ierr)       
     if (Solution%Use2Norm) call HYPRE_ParCSRPCGSetTwoNorm(Solution%Solver, 1, ierr)
     call HYPRE_ParCSRPCGSetPrecond(Solution%Solver, precond_id, Solution%precond, ierr)
     call blabber("HYPRE_ParCSRPCGSetPrecond")
     if (Solution%AbsTol > 0.0) call HYPRE_ParCSRPCGSetATol(Solution%Solver, Solution%AbsTol, ierr)
     call blabber("HYPRE_ParCSRPCGSetATol")
     if (Solution%RelChange) call HYPRE_ParCSRPCGSetRelChange(Solution%Solver, 1, ierr)
     call blabber("HYPRE_ParCSRPCGSetRelChange")

!!$     call HYPRE_ParCSRPCGSetConvergenceFactorTol(Solution%Solver, 0.95, ierr)
!!$     call HYPRE_ParCSRPCGSetATol(Solution%Solver, 1.e-29, ierr) !!!
     if (Solution%RecomputeResidual) then
        call HYPRE_PCGSetRecomputeResidual(Solution%Solver, 1, ierr)
        call blabber("HYPRE_PCGSetRecomputeResidual")
     end if
     if (Solution%RecomputeResidualP > -1) then
        call HYPRE_PCGSetRecomputeResidualP(Solution%Solver, Solution%RecomputeResidualP, ierr)
        call blabber("HYPRE_PCGSetRecomputeResidualP")
     end if
     if (Solution%CfTol > 0.0) then
        call HYPRE_PCGSetConvergenceFactorTol(Solution%Solver, Solution%CfTol, ierr)
        call blabber("HYPRE_PCGSetConvergenceFactorTol")
     end if

     if (Solution%PrintSolveInfo) then
        call HYPRE_ParCSRPCGSetPrintLevel(Solution%Solver, max(2,Solution%InfoLevel), ierr)
        call HYPRE_ParCSRPCGSetLogging(Solution%Solver, Solution%InfoLevel,ierr)     
     end if
     
  case (HYPRE_BICGSTAB)     
     call HYPRE_parCSRBiCGSTABCreate(gr_meshComm, Solution%Solver, ierr)     
     call HYPRE_ParCSRBiCGSTABSetTol(Solution%Solver, Solution%RelTol, ierr)         
     call HYPRE_ParCSRBiCGSTABSetMaxIter(Solution%Solver, Solution%MaxIter, ierr)  
     call HYPRE_ParCSRBiCGSTABSetPrecond(Solution%Solver, precond_id, Solution%precond, ierr)   

     if (Solution%PrintSolveInfo) call HYPRE_ParCSRBiCGSTABSetLogging(Solution%Solver,Solution%InfoLevel,ierr)
     
  case (HYPRE_AMG)     
     call HYPRE_BoomerAMGCreate(Solution%Solver, ierr)
     call HYPRE_BoomerAMGSetCoarsenType(Solution%Solver, 6, ierr)            ! Falgout coarsening
     call HYPRE_BoomerAMGSetRelaxType(Solution%Solver, 3, ierr)              ! G-S/Jacobi hybrid relaxation
     call HYPRE_BoomerAMGSetNumSweeps(Solution%Solver, 1, ierr)              ! Sweeeps on each level
     call HYPRE_BoomerAMGSetMaxLevels(Solution%Solver, 20, ierr)             ! maximum number of levels */
     call HYPRE_BoomerAMGSetTol(Solution%Solver, Solution%RelTol, ierr)       ! conv. tolerance
     call HYPRE_BoomerAMGSetMaxIter(Solution%Solver, Solution%MaxIter, ierr)

     ! nodal supposedly better for systems of PDES
     ! call HYPRE_BoomerAMGSetNodal(Solution%Solver, 1, ierr)
     ! call HYPRE_BoomerAMGSetNumFunctions(Solution%Solver, Solution%nVars, ierr)
     ! call HYPRE_BoomerAMGSetSmoothType(Solution%Solver, 6, ierr)
     ! call HYPRE_BoomerAMGSetDomainType(Solution%Solver, 1, ierr)
     ! call HYPRE_BoomerAMGSetOverlap(Solution%Solver, 0, ierr)
     ! call HYPRE_BoomerAMGSetSmoothNumLevels(Solution%Solver, 1, ierr)
     
     if (Solution%PrintSolveInfo) then
        call HYPRE_BoomerAMGSetPrintLevel(Solution%Solver,Solution%InfoLevel, ierr)      
        call HYPRE_BoomerAMGSetLogging(Solution%Solver,Solution%InfoLevel, ierr)    
     endif
     
  case (HYPRE_GMRES)          
     call HYPRE_ParCSRGMRESCreate(gr_meshComm, Solution%Solver, ierr)     
     call HYPRE_ParCSRGMRESSetKDim(Solution%Solver, 500, ierr)
     call HYPRE_ParCSRGMRESSetMinIter(Solution%Solver, Solution%MinIter, ierr)
     call HYPRE_ParCSRGMRESSetMaxIter(Solution%Solver, Solution%MaxIter, ierr)
     call HYPRE_ParCSRGMRESSetTol(Solution%Solver, Solution%RelTol, ierr)     
     call HYPRE_ParCSRGMRESSetPrecond(Solution%Solver, precond_id, Solution%precond, ierr)        

     if (Solution%PrintSolveInfo) call HYPRE_ParCSRGMRESSetLogging(Solution%Solver,Solution%InfoLevel,ierr)         
     
  case (HYPRE_SPLIT)     
     call HYPRE_SStructSplitCreate(gr_meshComm, Solution%Solver, ierr)
     call HYPRE_SStructSplitSetStructSolv(Solution%Solver, 17, ierr)
     call HYPRE_SStructSplitSetMaxIter(Solution%Solver, Solution%MaxIter, ierr)
     call HYPRE_SStructSplitSetTol(Solution%Solver, Solution%RelTol, ierr)     


  case (HYPRE_HYBRID)     
    
     call HYPRE_ParCSRHybridCreate(Solution%Solver, ierr)
     
     !! Set the convergence tolerance for the Krylov solver. The default is 1.e-7.
     call HYPRE_ParCSRHybridSetTol(Solution%Solver, Solution%RelTol, ierr)
     
     !! Set the maximal number of iterations for the diagonally preconditioned solver.
     call HYPRE_ParCSRHybridSetDSCGMaxIte(Solution%Solver,Solution%MaxIter, ierr) 
     
     !! Set the maximal number of iterations for the AMG preconditioned solver
     call HYPRE_ParCSRHybridSetPCGMaxIter(Solution%Solver,Solution%MaxIter, ierr) 
     
     !! Set the desired solver type. There are the following options:
     !! 1 PCG (default)
     !! 2 GMRES
     !! 3 BiCGSTAB     
     call HYPRE_ParCSRHybridSetSolverType(Solution%Solver, 1, ierr)
     

     if (Solution%PrintSolveInfo) then
        
        !! Set logging parameter (default: 0, no logging)
        call HYPRE_ParCSRHybridSetLogging(Solution%Solver, Solution%InfoLevel, ierr)

        !! Set print level (default: 0, no printing)
        call HYPRE_ParCSRHybridSetPrintLevel(Solution%Solver, Solution%InfoLevel, ierr)
        
     end if     
     
     !! (Optional) Defines a truncation factor for the interpolation. The default is 0.
     call HYPRE_ParCSRHybridSetTruncFacto(Solution%Solver, 0.5, ierr)
     
     !! (Optional) Defines the maximal number of elements per row for the interpolation. The default is 0.
     !! Does not have a F90 Interface.
!!$     call HYPRE_ParCSRHybridSetPMaxElmts(Solution%Solver, 4, ierr)
     
     !! (Optional) Defines which parallel coarsening algorithm is used.
     call HYPRE_ParCSRHybridSetCoarsenTyp(Solution%Solver,10,ierr)
     
     !! (Optional) Sets the number of sweeps. On the Finest level, the up and the down cycle the number of sweeps
     !! are set to num sweeps and on the coarsest level to 1. The default is 1.
     call HYPRE_ParCSRHybridSetNumSweeps (Solution%Solver, 1, ierr)     
     
     !! (Optional) Defines the smoother to be used. It uses the given smoother on the fine grid, the up and the
     !! down cycle and sets the solver on the coarsest level to Gaussian elimination (9). The default is Gauss-Seidel(3).
     call HYPRE_ParCSRHybridSetRelaxType(Solution%Solver, 6, ierr)
     
  end select 
  
  
  call Timers_stop("gr_uhypreSetupSolver")    
  
  return

contains
  subroutine blabber(routineName)
    use Logfile_interface, ONLY: Logfile_stamp
    character(len=*) :: routineName
    character(len=32), dimension(7,2) :: strings
    character(len=MAX_STRING_LENGTH) :: hypreErrDescription
    integer :: hypreError
    integer, parameter :: d=2
    integer :: i,j,n

    if (ierr == 0) return

    i = 1 
    strings(i,1) = 'ierr'; write(strings(i,2),*) ierr
    call HYPRE_GetError(hypreError)
    if (hypreError .NE. 0) then
       call Hypre_describeerror(hypreError,hypreErrDescription)
       call HYPRE_ClearAllErrors(hypreError)
       call removeNullChar(hypreErrDescription)
       i = i+1
       strings(i,1) = 'descr'; strings(i,2) = hypreErrDescription
    end if
    i = i+1
    strings(i,1) = 'group no'; write(strings(i,2),*) group
    i = i+1
    strings(i,1) = 'MPI rank'; write(strings(i,2),*) gr_meshMe

    n = i
333 format("[gr_uhypreSetupSolver]: ",A," failed, ", 7(A,'=',A : ', '))

    print 333,routineName, &
         ((trim(adjustl(strings(i,j))),j=1,d), i=1,n)
    call Logfile_stamp(strings(1:n,:), n, d, &
         '[gr_uhypreSetupSolver]: '//routineName//' failed,')

    component = dbgContextSolvers%component
    group = dbgContextSolvers%group
    if(component==3) then
       call RadTrans_getDbgContextPtr(dbgContextRt)
       dbgContextRt%component    = component
       dbgContextRt%group        = group
       dbgContextRt%libErrCode   = ierr
       if (ierr==0) dbgContextRt%libErrCode = hypreError
       dbgContextRt%flashErrCode = 0
       if (dbgContextRt%libErrCode.NE.0) then
          dbgContextRt%flashErrCode = 1
       end if
    end if

  end subroutine blabber
  
end subroutine gr_uhypreSetupSolver
