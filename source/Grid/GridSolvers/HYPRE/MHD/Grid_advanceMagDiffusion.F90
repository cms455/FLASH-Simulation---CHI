!!****if* source/Grid/GridSolvers/HYPRE/Grid_advanceMagDiffusion
!!
!! NAME
!!
!!  Grid_advanceMagDiffusion
!!
!! SYNOPSIS
!!
!!  call Grid_advanceMagDiffusion (integer(IN)  :: iVar,
!!                              integer(IN)         :: iSrc,
!!                              integer(IN),dimension(:) :: iFactorsB(2),
!!                              integer(IN)  :: iFactorA,
!!                              integer(IN)  :: bcTypes(6,3),
!!                              real(IN)     :: bcValues(2,6,3),
!!                              real(IN)     :: dt,
!!                              real(IN)     :: chi,
!!                              real(IN)     :: scaleFact,
!!                              real(IN)     :: theta,
!!                              logical(IN)  :: solnIsDelta,
!!                     OPTIONAL,integer(IN)  :: iFactorC,
!!                     OPTIONAL,integer(IN)  :: iFactorD,
!!                     OPTIONAL,integer(IN)  :: pass)
!!
!!  DESCRIPTION 
!!
!!      This routine advances a generalized diffusion operator of the form
!!
!!         A*(df/dt) + C*f = div(B*grad(f)) + D ,
!!
!!      where
!!         f = f(x,t) is the  Variable to be diffused (x=1D..3D position);
!!
!!         A,B,C,D are optional given scalar factors/terms that may depend
!!         on position; they are either physcially constant in time, or at
!!         least considered time-independent for the purpose of the operation
!!         implemented here (typically by computing their values from the
!!         solution state reached by the previous time step).
!!
!!      Presently it is used to do heat conduction and multigroup diffusion.
!!
!! ARGUMENTS
!!   iVar           : Variable on which the diffusion operation is performed (e.g., TEMP_VAR)
!!   iFactorA       :| Are factors in the equation with spatial variation.
!!   iFactorsB       :| Factor C,D are optional and are generally used
!!   iFactorC       :| to represent emission/absorption in MGD.
!!   iFactorD       :| iFactorA is not needed (and thus set to constant 1.0) for
!!                   | radiation diffusion.
!!                   | The factor B (whose role is that of diffusion coefficient) is passed to
!!                   | the solver implementation in cell-centered form in UNK; the solver will
!!                   | use averaging of adjacent cells (or perhaps some other mechanism) to
!!                   | derive the required face-cented diffusion coefficent values.
!!   bcTypes        : Presently OUTFLOW, VACUUM, DIRICHLET are supported, with additional
!!                    limited support for OUTSTREAM.
!!   bcValues       : Values of iVar,iFactorsB on boundary (DIRICHLET).                        
!!   dt             : The time step.
!!   scaleFact      : Factor by which the end solution is scaled (not used).
!!   chi            : useful for constant diffusion problems (not used).
!!   theta          : varies scheme (0-> Explicit, 1-> backward euler, 0.5 -> Crank Nicholson
!!   pass           : Ignored in unsplit solver.
!!                    pass=1 order of directional sweep X-Y-Z, 
!!                    pass=2 order of directional sweep Z-Y-X.
!!   iSrc           : Ignored.
!!   solnIsDelta    : Is the solution only a delta that the caller has to apply to the
!!                    temperature, rather than temperature itself (ignored).
!!
!! SIDE EFFECTS
!!
!!
!! NOTES
!!  This implementation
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

subroutine Grid_advanceMagDiffusion (iVar, iSrc, iFactorsB, iFactorA, bcTypes, bcValues, &
     dt, chi, scaleFact,theta, solnIsDelta,iFactorC, iFactorD, pass)
  
  use Grid_data,        ONLY : gr_meshMe, gr_meshcomm
  use Timers_interface, ONLY : Timers_start, Timers_stop
  use Logfile_interface, ONLY: Logfile_stamp
  use Driver_interface, ONLY : Driver_abortFlash
  use gr_interface,     ONLY : gr_hypreCreateMatrixMag, gr_hypreComputeB,    &
                               gr_hypreGridStatus
  use gr_hypreLocalInterface, ONLY: gr_hypreExchangeFacBMag
  use Grid_interface,   ONLY : Grid_fillGuardCells, Grid_getListOfBlocks, &
                               Grid_getBlkPtr, Grid_releaseBlkPtr,        &
                               Grid_getBlkIndexLimits, Grid_getBlkData,   &
                               Grid_getBlkRefineLevel
  
  use gr_hypreData,   ONLY   : gr_hypreLower, gr_hypreUpper, &
                               gr_hypreMatA, gr_hypreVecB, gr_hypreVecX, gr_hypreRefineMIN, &
                               gr_hyprePrintSolveInfo, &
                               gr_hypreMagFloor, gr_hypreRelTol, &
                               gr_hypreAbsTol, gr_hypreSolverAbsTolEff, &
                               gr_hypreSolverAutoAbsTolFact, gr_hypreNVars 
  use Grid_data, ONLY : gr_geometry 

#ifdef FLASH_HYPRE_CUDA
  use, intrinsic :: iso_c_binding   
  use, intrinsic :: iso_fortran_env, only: int64 
  use gr_hypreCudaWrapper 
#endif

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"
  
  integer, intent(IN) :: iVar
  integer, intent(IN) :: iSrc
  integer, intent(IN) :: iFactorsB(2)
  integer, intent(IN) :: iFactorA
  real, intent(IN)    :: dt 
  real, intent(IN)    :: chi
  real, intent(IN)    :: scaleFact
  real, intent(IN)    :: theta
  logical, intent(IN) :: solnIsDelta
  integer, dimension(6,3),  intent(IN) :: bcTypes
  real   , dimension(2,6,3),intent(IN) :: bcValues
  integer, intent(IN), OPTIONAL :: pass
  integer, intent(IN), OPTIONAL :: iFactorC
  integer, intent(IN), OPTIONAL :: iFactorD   
  
  integer :: blockCount
  integer :: blockList(MAXBLOCKS)
  integer :: nvars
  logical :: doAniso
  logical :: doMag
  integer :: iVarLoc

  logical, save :: firstCall     = .TRUE.
  logical, save :: warningIssued = .FALSE.

  
!!! BEGIN TEMP

  integer :: mylevel, mypart, var, ii,i,j,k, ierr
!  real, allocatable :: BoxVal(:),prevBoxVal(:)
!  real, allocatable :: RHSVal(:)
!!===== B.Liu =====
#ifdef FLASH_HYPRE_CUDA
  real, pointer :: BoxVal(:), prevBoxVal(:), RHSVal(:)
  type(c_ptr) :: p_values, p_pvalues, p_rvalues
  integer :: dataLen, stat
#else
  real, allocatable :: BoxVal(:),prevBoxVal(:)
  real, allocatable :: RHSVal(:)
#endif
!!=============

  integer :: datasize(MDIM)
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer :: blockID, lb
  real, allocatable :: cellVolumes(:,:,:)
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits 
  
  character(len=32) :: matAFile, vecXFile, vecBFile

!!! END TEMP

  real :: normAllDiagEst2, normAllDiagEst2Vec(3), normsAllDiagEst(2:2)
  logical :: estimPrec
  real :: relevantNorm
  real, PARAMETER :: TINY = 1.e-99
  integer :: compOffset 
  logical :: cylgeo
 
  call Timers_start("Grid_advanceMagDiffusion")   
  
!!$  call Timers_start("Diffusion Barrier")
!!$  call MPI_Barrier (gr_meshcomm, ierr)
!!$  call Timers_stop ("Diffusion Barrier")
#ifndef MAGZ_VAR
   return
#else


  cylgeo = .false.
  if (gr_geometry == CYLINDRICAL) cylgeo = .true.

  doAniso = .false.
  doMag = .true.
  nvars = 3    !! even for isotropic magnetic diffusion, we need the larger
               !! stencil, which is also used by the anisotropic diffusion setup

  call Grid_getListOfBlocks(LEAF,blockList,blockCount)
  
  !!-----------------------------------------------------------------------
  !!     1.  Do we need to reset HYPRE grid ?, has the underlying AMR
  !!         mesh been modified ?, is this the first call to HYPRE ?
  !!         Only in AMR is this routine meaningful.
  !!-----------------------------------------------------------------------
  call gr_hypreGridStatus (blockCount, blockList, nvars, doAniso, doMag) 
 
  !!-----------------------------------------------------------------------
  !!     2. Exchange iFactorsB across processors. Needs to be done only in
  !!        PARAMESH / AMR, if UG the function will return without any action.
  !!-----------------------------------------------------------------------
  call gr_hypreExchangeFacBMag (iFactorsB, blockCount, blockList)  

  !!-----------------------------------------------------------------------
  !!     3. Set initial guess for solver typically 
  !!        iVar at previous time step is used.
  !!-----------------------------------------------------------------------
  call gr_hypreSetIniGuess (iVar, blockCount, blockList)  
    
  !!-----------------------------------------------------------------------
  !!     4. Compute div B grad terms of a matrix.
  !!-----------------------------------------------------------------------

  if (theta /= 0.0) then !! Implicit
     !!     4a. Compute (part of) the actual A matrix in AX=B
     call gr_hypreCreateMatrixMag(iVar, iFactorsB, iFactorA, bcTypes, bcValues, dt, theta,  &
       blockCount, blockList, .TRUE.)     
  else
     !!     4b. Assemble (part of) a matrix M such that B = MX, where B is the RHS of AX=B
     !!         and X is the initial guess, i.e., iVar from the previous time step.
     call gr_hypreCreateMatrixMag(iVar, iFactorsB, iFactorA, bcTypes, bcValues, dt, theta, &
       blockCount, blockList, .FALSE.)
  end if
  
  !!-----------------------------------------------------------------------
  !!     5. Using matrix M compute B = MX; additionally if needed, iFactorD
  !!        is to be added to the matrix diagonal. Doing this step helps 
  !!        avoid doing a point to point communication to share X. This is 
  !!        now done by HYPRE implicitly.
  !!-----------------------------------------------------------------------
  call gr_hypreComputeB (blockCount, blockList, iVar, -1, -1, -1.0, theta, &
       bcTypes(:,1), bcValues(:,:,1))
  
  !!-----------------------------------------------------------------------
  !!     4c. Compute part of the actual A matrix in AX=B if not done in 4a.
  !!-----------------------------------------------------------------------
  if (theta == 0.0) then
     !!     Actually, this should be equivalent to just zeroing out the matrix!
     call gr_hypreCreateMatrixMag(iVar, iFactorsB, iFactorA, bcTypes, bcValues, dt, 0.0,  &
       blockCount, blockList, .TRUE.)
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

  mypart = 0  !! part iterator 

  estimPrec = (gr_hypreSolverAutoAbsTolFact .NE. 0.0)

  normAllDiagEst2 = 0.0
  normAllDiagEst2Vec = 0.0
111 format(A,1x,ES20.13)

  do lb = 1, blockCount 
     
     blockID = blockList(lb)
     
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     call Grid_getBlkPtr(blockID, solnVec)
     call Grid_getBlkRefineLevel(blockID,mylevel)

     mypart = mylevel - gr_hypreRefineMIN
     
     datasize(1:MDIM) = blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1         
     
     allocate(cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)))
     
     call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR,          &
          blkLimits(LOW,:), cellVolumes,datasize)      
     
     !allocate(BoxVal(product(dataSize(1:NDIM))))
     !allocate(prevBoxVal(product(dataSize(1:NDIM))))
     !allocate(RHSVal(product(dataSize(1:NDIM))))     
!!======== B.Liu =====
#ifdef FLASH_HYPRE_CUDA
     dataLen=product(dataSize(1:NDIM))

     stat = device_malloc_managed(int(dataLen * 8, int64), p_values)
     call c_f_pointer(p_values, BoxVal, [dataLen])

     stat = device_malloc_managed(int(dataLen * 8, int64), p_pvalues)
     call c_f_pointer(p_pvalues, prevBoxVal, [dataLen])

     stat = device_malloc_managed(int(dataLen * 8, int64), p_rvalues)
     call c_f_pointer(p_rvalues, RHSVal, [dataLen])
#else 
     allocate(BoxVal(product(dataSize(1:NDIM))))
     allocate(prevBoxVal(product(dataSize(1:NDIM))))
     allocate(RHSVal(product(dataSize(1:NDIM))))     
#endif
!!=====================

     
     do var = 0, gr_hypreNVars - 1

     compOffset = var*(2*NDIM**2 + 1)

 
     if (estimPrec) then
        call HYPRE_SStructMatrixGetBoxValues(gr_hypreMatA, mypart, gr_hypreLower(lb, 1:NDIM), & 
             gr_hypreUpper(lb,1:NDIM), var, 1, (/compOffset/), prevBoxVal(:), ierr)
        if (ierr .NE. 0) then
           call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixGetBoxValues!')
        end if
     end if

     BoxVal = 0.
     RHSVal = 0.

     do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
        do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
           do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
              
              ii = (k - blkLimits(LOW,KAXIS)  + 1)                             +  &
                   (j - blkLimits(LOW,JAXIS))*dataSize(KAXIS)                  +  &
                   (i - blkLimits(LOW,IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)  

              iVarLoc = MAGX_VAR + var

              !! For Bphi, don't use volume (ie, integral form of conservation law
              !! for Bphi in cylindrical). Instead, the diffusion operator
              !! will just be set up as a finite difference.
              if (cylgeo .and. iVarLoc == MAGZ_VAR) then             
                 BoxVal(ii) = 1.0
              else
                 BoxVal(ii) = cellVolumes(i,j,k)
              end if

              RHSVal(ii) = BoxVal(ii)*solnVec(iVarLoc,i,j,k)
              
              if (estimPrec) &
                 normAllDiagEst2Vec(var+1) = normAllDiagEst2Vec(var+1) + gr_hypreMagFloor**2 / (BoxVal(ii)+prevBoxVal(ii)+TINY)
                            
           end do
        end do
     end do
     
     
     call HYPRE_SStructVectorAddToBoxValu(gr_hypreVecB, mypart, gr_hypreLower(lb, 1:NDIM), &
          gr_hypreUpper(lb,1:NDIM), var, RHSVal(:), ierr)
     
     
     call HYPRE_SStructMatrixAddToBoxValu(gr_hypreMatA, mypart, gr_hypreLower(lb, 1:NDIM), & 
          gr_hypreUpper(lb,1:NDIM), var, 1, (/compOffset/), BoxVal(:), ierr)     
     
     
     end do  !! var loop   

     if (estimPrec) normAllDiagEst2 = sqrt(dot_product(normAllDiagEst2Vec(1:3),normAllDiagEst2Vec(1:3)))

     call Grid_releaseBlkPtr(blockID, solnVec)
     
    ! deallocate (BoxVal)
    ! deallocate (prevBoxVal)
    ! deallocate (RHSVal)
!!====== B.Liu =====
#ifdef FLASH_HYPRE_CUDA
     stat = device_free(p_values) !B.Liu
     stat = device_free(p_pvalues) !B.Liu
     stat = device_free(p_rvalues) !B.Liu
#else
     deallocate (BoxVal)
     deallocate (prevBoxVal)
     deallocate (RHSVal)
#endif

!!===================
     deallocate(cellVolumes)
     
  end do  !! block loop
  
  
  !! Some Print calls to diagnose the matrix and vectors  
#if (0)  
  matAFile = 'MatA.out'
  vecXFile = 'VecX.out'
  vecBFile = 'VecB.out'
  matAFile(9:9) = char(0)
  vecXFile(9:9) = char(0)
  vecBFile(9:9) = char(0)
  call HYPRE_SStructMatrixPrint(matAFile, gr_hypreMatA, 0, ierr)
  call HYPRE_SStructVectorPrint(vecXFile, gr_hypreVecX, 0, ierr)
  call HYPRE_SStructVectorPrint(vecBFile, gr_hypreVecB, 0, ierr)
  STOP
#endif

  if (estimPrec) then
     call MPI_ALLREDUCE(normAllDiagEst2,normsAllDiagEst,1,FLASH_REAL,MPI_SUM,&
          gr_meshComm,ierr)
  end if

  if (estimPrec) then
     normsAllDiagEst(2) = sqrt(normsAllDiagEst(2))
     if (gr_meshMe==MASTER_PE .AND. .FALSE.) then
        print 111,"AllDiag-C norm estimates:   ", normsAllDiagEst(2)
     end if
  end if
  

  if (estimPrec) then
     normsAllDiagEst(2) =      normsAllDiagEst(2) * gr_hypreSolverAutoAbsTolFact
     relevantNorm = normsAllDiagEst(2)
     if (gr_meshMe==MASTER_PE .AND. gr_hyprePrintSolveInfo) then
        print 111,"proposed abs tol (norm ALL):", normsAllDiagEst(2)
     end if

     gr_hypreSolverAbsTolEff = relevantNorm

     if (gr_hypreAbsTol > 0.0) gr_hypreSolverAbsTolEff = max(gr_hypreSolverAbsTolEff, gr_hypreAbsTol)
  else
     if (gr_hypreAbsTol > 0.0) gr_hypreSolverAbsTolEff = gr_hypreAbsTol
  end if
  
  !!-----------------------------------------------------------------------
  !!     7. Solve AX = B
  !!-----------------------------------------------------------------------
  call gr_hypreSolve ()
  
  !!-----------------------------------------------------------------------
  !!     8. Update unk variable using X.
  !!-----------------------------------------------------------------------
  call gr_hypreUpdateSoln (iVar, blockCount, blockList)  
  
  
  call Timers_stop("Grid_advanceMagDiffusion") 
  
  firstCall = .FALSE.
  return
#endif
  
end subroutine Grid_advanceMagDiffusion
