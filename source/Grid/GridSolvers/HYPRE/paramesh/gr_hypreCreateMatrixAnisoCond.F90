!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreCreateMatrixAnisoCond
!!
!!  NAME 
!!
!!   gr_hypreCreateMatrixAnisoCond
!!
!!  SYNOPSIS
!!
!!   call gr_hypreCreateMatrixAnisoCond(integer(IN)           :: iVar,
!!                             integer(IN),dimension(GRID_PDE_DIFFCOEF_NCOMP) :: iFactorsB,
!!                             integer(IN)           :: iFactorA,
!!                             integer(IN)           :: bcTypes(6),
!!                             real(IN)              :: bcValues(2,6),
!!                             real(IN)              :: dt,
!!                             real(IN)              :: alpha,
!!                             integer(IN)           :: blockCount,
!!                             integer(IN)           :: blockList(blockCount),
!!                             logical(IN)           :: JacobiMatrix)
!!
!!
!!  DESCRIPTION 
!!      This routine computes one of the matrices A and B, depending on the
!!      logical input argument 'JacobiMatrix':
!!          Ax = b, where A is the matrix to be inverted
!!          B = MX, where M is a matrix whose product with iVar produces RHS B.
!!
!!      A*(df/dt) + C*f = div(B*grad(f)) + D
!!      f -> Variable to be diffused.
!!      C,D are optional factors (not implemented here, the caller should add them later.)
!!
!!      In the anisotropic case, B*grad(f) in above equation is replaced with
!!      Bani*b*(b dot grad(f)) + Biso*grad(f)
!!      where b is unit vector of Bfield, Biso and Bani are isotropic and anisotropic conductivities
!!      Biso = Bperp, Bani = Bpar - Bperp
!!      When diff_useCrossCond is TRUE, this adds Bcross*(b cross grad(f)) to the equation.
!!
!!
!! ARGUMENTS
!! 
!!   iVar         : Variable on which the diffusion operation is performed (e.g., TEMP_VAR)
!!   iFactorsB    : a factors in the equation with spatial variation.
!!   iFactorA     : a factors in the equation with spatial variation.
!!   bcTypes      : Boundary condition types.  Should be chosen from the constants
!!                  GRID_PDE_BND_* defined in Grid_interface.F90, or the special value VACUUM
!!                  defined in constants.h.
!!                  Presently OUTFLOW and VACUUM are supported, DIRICHLET less well tested.
!!   bcValues     : Values of iVar,iFactorB (!DEV: ??) on boundary (currently used for DIRICHLET and GIVENGRAD BCs).                        
!!   dt           : The time step.
!!   alpha        : varies scheme (0-> Explicit, 1-> backward euler, 0.5 -> Crank-Nicolson
!!   blockCount   : The number of blocks in the list.   
!!   blockList    : The list of blocks on which the solution must be updated.        
!!   JacobiMatrix : TRUE, computes A and FALSE computes M.
!!
!! SIDE EFFECTS
!!
!!   On return, the elements of the HYPRE matrix A that represent the second-derivative
!!   operator (div B grad) term have been defined, and it is ready for use.
!!   The gr_hypreData module variable gr_hypreMatA holds the
!!   handle for the HYPRE Solver object.
!!
!! NOTES
!!
!!   This routine does not actually 'create' the matrix object in the sense of HYPRE.
!!   It expects a matrix object already created and initialized; that is done,
!!   together with initialization of the grid object, in gr_hypreSetupGrid.
!!
!!   Currently, gr_hypreCreateMatrixFcB is called from Grid_advanceDiffusion with
!!   JacobiMatrix==.FALSE. only when the implicitness parameter theta passed to
!!   Grid_advanceDiffusion is 0. (KW 2012-12-05, corrected 2014-12-05)
!!
!! SEE ALSO
!!
!!  Grid_interface
!!***

!!REORDER(4): solnVec

subroutine gr_hypreCreateMatrixAnisoCond(iVar, iFactorsB, iFactorA, bcTypes, bcValues, dt, &
     alpha, blockCount, blockList, JacobiMatrix)
  
  use gr_hypreLocalInterface, ONLY: gr_hypreApplyBcToFaceAnisoCond
  use gr_hypreData,     ONLY : gr_hypreLower, gr_hypreUpper, &
                               gr_hypreMatA, &
                               gr_hypreRefineMIN, gr_hypreRefineMAX, gr_hypreNeghLevels, &
                               gr_hypreSurrBlkSum
  use gr_interface,   ONLY : gr_hypreCreateMatrix1BlkAnisoCond
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, &
    Grid_getBlkCornerID, Grid_getCellCoords, Grid_getFluxDataAnisoCond, Grid_getBlkData, &
                         Grid_getDeltas, Grid_getBlkRefineLevel
  use Timers_interface, ONLY : Timers_start, Timers_stop 
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
                               GRID_PDE_BND_NEUMANN,   &
                               GRID_PDE_BND_DIRICHLET, &
                               GRID_PDE_DIFFCOEF_NCOMP
  
  
#include "Flash_mpi_implicitNone.fh"
 
#include "Flash.h" 
#include "constants.h"
#include "HYPREf.h"    
  
  !!-----------------------------------------------------------------------
  !!         ARGUMENTS
  !!-----------------------------------------------------------------------
  integer, intent(IN) :: iVar
  integer, intent(IN) :: iFactorsB(GRID_PDE_DIFFCOEF_NCOMP)
  integer, intent(IN) :: iFactorA
  integer, intent(IN) :: bcTypes(6)
  real,    intent(IN) :: bcValues(2,6)
  real,    intent(IN) :: dt
  real,    intent(IN) :: alpha
  integer, intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  logical, intent(IN) :: JacobiMatrix
      
  !!-----------------------------------------------------------------------
  !!         LOCAL VARIABLES.
  !!-----------------------------------------------------------------------  
  integer :: ierr, pos(NDIM)
  real, dimension(MDIM)     :: del , delph, delmh
  real, dimension(19,MDIM) :: negh_del
  real :: CDiv 
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits 
  integer :: datasize(MDIM), datasizeGC(MDIM)
  integer ::  mypart,mylevel
  integer ::  var
  integer :: blockID
  integer ::  nentries, stencil_indices(19)  
  real    ::  values(19), graph_value(19) 
  integer :: i, j, k, ii, lb
!!$  integer :: left, center, right
  real   :: theta
  integer, dimension(2,MDIM):: faces 
  integer :: eachNegh,numNegh 

  real, allocatable, dimension(:,:,:,:,:) :: xflux, yflux, zflux
  real :: dirichlet_multiplier
  integer :: dir
  real, allocatable :: faceAreas  (:,:,:,:)  
  character(len=32) :: matfile
!?!  integer :: numGraph !?!, iter
  
  call Timers_start("gr_hypreCreateMatrixAnisoCond")  
  
  if(JacobiMatrix) then
     theta = alpha
     dirichlet_multiplier = 1.0
  else
     theta = alpha - 1.0
     dirichlet_multiplier = 0.0     
  end if
  
  nentries = 2*NDIM*NDIM + 1 
  do i = 1, nentries
     stencil_indices(i) = i-1
  enddo
  
  mypart = 0 !! part iterator 
  var    = 0  !! var iterator.  
  
  if (blockCount > 0) then
     call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)         
     datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1          
     allocate(xflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS),NDIM))
     allocate(yflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS),NDIM))
     allocate(zflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS),NDIM))
  end if
  


  if(blockCount == 0) then
     call Timers_start("gr_hypreCreateMatrix1BlkAnisoCond")  
     call Timers_stop("gr_hypreCreateMatrix1BlkAnisoCond")  
     call Timers_start("gr_hypreApplyBcToEdge")     
     call Timers_stop("gr_hypreApplyBcToEdge")     
  end if
  
  do lb = 1, blockCount     
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)    
     call Grid_getBlkPtr(blockID, solnVec)
     call Grid_getDeltas(blockID, del)
     call Grid_getBlkBC (blockID, faces)     
     call Grid_getBlkRefineLevel(blockID,mylevel)
     
     datasize  (1:MDIM)= blkLimits  (HIGH,1:MDIM)-blkLimits  (LOW,1:MDIM)+1
     datasizeGC(1:MDIM)= blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1
     
     mypart = mylevel - gr_hypreRefineMIN                  
     
     !!-----------------------------------------------------------------------
     !!         COMPUTE CELL FACE AREAS
     !!-----------------------------------------------------------------------     

     allocate(faceAreas(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS),   &
                        blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS),   &
                        blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS), NDIM))               
     
     call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, & 
          blkLimitsGC(LOW,:), faceAreas(:,:,:,IAXIS), datasizeGC)         
     
#if NDIM >= 2
     
     call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(:,:,:,JAXIS), datasizeGC)        
     
#if NDIM == 3
     
     call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(:,:,:,KAXIS), datasizeGC)        

#endif     
#endif          

     !! First element is actually current cell, not a neighbor
     negh_del(1,:) = del(:)
     
     if (mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,1+K3D)) then !!F/C
        negh_del(2,:) = del(:)*2.0
     else !! C/F
        negh_del(2,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,1+K3D)) then !!F/C
        negh_del(3,:) = del(:)*2.0
     else !! C/F
        negh_del(3,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,1+K3D)) then !!F/C
        negh_del(4,:) = del(:)*2.0
     else !! C/F
        negh_del(4,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,1+K3D)) then !!F/C
        negh_del(5,:) = del(:)*2.0
     else !! C/F
        negh_del(5,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,LEFT_EDGE,1+K3D)) then !!F/C
        negh_del(6,:) = del(:)*2.0
     else !! C/F
        negh_del(6,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,LEFT_EDGE,1+K3D)) then !!F/C
        negh_del(7,:) = del(:)*2.0
     else !! C/F
        negh_del(7,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,RIGHT_EDGE,1+K3D)) then !!F/C
        negh_del(8,:) = del(:)*2.0
     else !! C/F
        negh_del(8,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,RIGHT_EDGE,1+K3D)) then !!F/C
        negh_del(9,:) = del(:)*2.0
     else !! C/F
        negh_del(9,:) = del(:)/2.0
     end if
     
#if NDIM == 3
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,1+K2D,LEFT_EDGE)) then !!F/C
        negh_del(10,:) = del(:)*2.0
     else !! C/F
        negh_del(10,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,1+K2D,RIGHT_EDGE)) then !!F/C
        negh_del(11,:) = del(:)*2.0
     else !! C/F
        negh_del(11,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,LEFT_EDGE)) then !!F/C
        negh_del(12,:) = del(:)*2.0
     else !! C/F
        negh_del(12,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,RIGHT_EDGE)) then !!F/C
        negh_del(13,:) = del(:)*2.0
     else !! C/F
        negh_del(13,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,LEFT_EDGE)) then !!F/C
        negh_del(14,:) = del(:)*2.0
     else !! C/F
        negh_del(14,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,RIGHT_EDGE)) then !!F/C
        negh_del(15,:) = del(:)*2.0
     else !! C/F
        negh_del(15,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,LEFT_EDGE)) then !!F/C
        negh_del(16,:) = del(:)*2.0
     else !! C/F
        negh_del(16,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,LEFT_EDGE)) then !!F/C
        negh_del(17,:) = del(:)*2.0
     else !! C/F
        negh_del(17,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,RIGHT_EDGE)) then !!F/C
        negh_del(18,:) = del(:)*2.0
     else !! C/F
        negh_del(18,:) = del(:)/2.0
     end if
     
     if (mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,RIGHT_EDGE)) then !!F/C
        negh_del(19,:) = del(:)*2.0
     else !! C/F
        negh_del(19,:) = del(:)/2.0
     end if
#endif

     ! This assumes that calls to Grid_putFluxData and Grid_conserveFluxes have
     ! happened before.  Currently this is done in gr_hypreExchangeFacB. KW 2012-12-04
     xflux = 0.0
     yflux = 0.0
     zflux = 0.0
     call Grid_getFluxDataAnisoCond(blockID,IAXIS,xflux,datasizeGC)
#if NDIM >= 2
     call Grid_getFluxDataAnisoCond(blockID,JAXIS,yflux,datasizeGC)
#if NDIM == 3
     call Grid_getFluxDataAnisoCond(blockID,KAXIS,zflux,datasizeGC)
#endif
#endif

!!! This timer was causing errors for unknown reason. !!!
      call Timers_start("gr_hypreCreateMatrix1BlkAnisoCond")  
     call gr_hypreCreateMatrix1BlkAnisoCond(iVar, iFactorsB, dt, &
     theta, &
     blkLimits, datasize, solnVec, nentries, faces, mylevel, var, faceAreas, &
     del, negh_del, xflux,yflux,zflux, &
     lb, blockID)
     call Timers_stop("gr_hypreCreateMatrix1BlkAnisoCond")  

     call Timers_start("gr_hypreApplyBcToFaceAnisoCond")
     dir = ILO_FACE
     do i = IAXIS, NDIM
        do j = LOW, HIGH
           if (faces(j,i) /= NOT_BOUNDARY) then
              call gr_hypreApplyBcToFaceAnisoCond(blkLimits,blkLimitsGC,mypart,var,iFactorsB(1),bcTypes(dir),dir, &
                   bcValues(:,dir), dt, theta, del(i), gr_hypreLower(lb,:), dirichlet_multiplier, faceAreas(:,:,:,i), solnVec, &
                   blockID)
           end if
           dir = dir + 1
        end do
     end do
     call Timers_stop("gr_hypreApplyBcToFaceAnisoCond")

     call Grid_releaseBlkPtr(blockID, solnVec)
     deallocate (faceAreas)
!?!     deallocate (BoxVal)

  end do !! block

  !!-----------------------------------------------------------------------
 !!         THIS IS A GLOBAL CALL.
 !!-----------------------------------------------------------------------
 call HYPRE_SStructMatrixAssemble(gr_hypreMatA, ierr)

 if (blockCount > 0) then
    deallocate (xflux)
    deallocate (yflux)
    deallocate (zflux)
 end if

 call Timers_stop("gr_hypreCreateMatrixAnisoCond")

 return

end subroutine gr_hypreCreateMatrixAnisoCond
