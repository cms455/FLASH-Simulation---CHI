!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreCreateMatrixMag
!!
!!  NAME 
!!
!!   gr_hypreCreateMatrixMag
!!
!!  SYNOPSIS
!!
!!   call gr_hypreCreateMatrixMag(integer(IN)           :: iVar,
!!                             integer(IN),dimension(2) :: iFactorsB,
!!                             integer(IN)           :: iFactorA,
!!                             integer(IN)           :: bcTypes(6,3),
!!                             real(IN)              :: bcValues(2,6,3),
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
!!      This is the magnetic diffusion version of the CreateMatrix routine, see notes...
!!
!!  NOTES
!!      j = curl(B)
!!      jx = dBz/dy - dBy/dz
!!      jy = dBx/dz - dBz/dx
!!      jz = dBy/dx - dBx/dy
!!
!!      Isotropic equation:   dB/dt = - curl(etapar*j)
!!      Anisotropic equation: dB/dt = - curl(etaperp*j + (etapar-etaperp)*b*(b . j))
!!
!!      Isotropic part: dBx/dt = -(d/dy(isores*(dBy/dx-dBx/dy)) - d/dz(isores*(dBx/dz - dBz/dx)))
!!        dBx/dt = +d/dy(isores*dBx/dy) + d/dz(isores*dBx/dz) 
!!                 -d/dy(isores*dBy/dx) - d/dz(isores*dBz/dx)
!!
!!      Anisotropic part:
!!        b . curl(B) = bx*(dBz/dy - dBy/dz) + by*(dBx/dz - dBz/dx) + bz*(dBy/dx - dBx/dy)
!!        dBx/dt = -(d/dy(anires*bz*(b . curl(B))) - d/dz(anires*by*(b . curl(B))))
!!        dBx/dt = +d/dy(anires*bz*bz*dBx/dy) + d/dz(anires*by*by*dBx/dz)  !! like the
!!                 -d/dy(anires*bz*bz*dBy/dx) - d/dz(anires*by*by*dBz/dx)  !! iso terms
!!
!!                 -d/dy(anires*bz*bx*dBz/dy) - d/dz(anires*by*bx*dBy/dz)  !! different terms
!!                 +d/dy(anires*bz*by*dBz/dx) + d/dz(anires*by*bz*dBy/dx)  !! but similar to those
!!                 -d/dy(anires*bz*by*dBx/dz) - d/dz(anires*by*bz*dBx/dy)  !! from dBy/dt and dBz/dt
!!                 +d/dy(anires*bz*bx*dBy/dz) + d/dz(anires*by*bx*dBz/dy)
!!                 
!!        dBy/dt = -(d/dz(anires*bx*(b . curl(B))) - d/dx(anires*bz*(b . curl(B))))
!!        dBy/dt = +d/dz(anires*bx*bx*dBy/dz) + d/dx(anires*bz*bz*dBy/dx)  !! like the
!!                 -d/dz(anires*bx*bx*dBz/dy) - d/dx(anires*bz*bz*dBx/dy)  !! iso terms
!!
!!                 +d/dz(anires*bx*bz*dBx/dy) + d/dx(anires*bz*by*dBx/dz)
!!                 -d/dz(anires*bx*bz*dBy/dx) - d/dx(anires*bz*by*dBz/dx)
!!                 +d/dz(anires*bx*by*dBz/dx) - d/dx(anires*bz*bx*dBy/dz)
!!                 -d/dz(anires*bx*by*dBx/dz) + d/dx(anires*bz*bx*dBz/dy)
!!                 
!!        dBz/dt = -(d/dx(anires*by*(b . curl(B))) - d/dy(anires*bx*(b . curl(B))))
!!        dBz/dt = +d/dx(anires*by*by*dBz/dx) + d/dy(anires*bx*bx*dBz/dy)
!!                 -d/dx(anires*by*by*dBx/dz) - d/dy(anires*bx*bx*dBy/dz)
!!
!!                 -d/dx(anires*by*bx*dBz/dy) + d/dy(anires*bx*by*dBx/dz)
!!                 +d/dx(anires*by*bx*dBy/dz) - d/dy(anires*bx*by*dBz/dx)
!!                 -d/dx(anires*by*bz*dBy/dx) + d/dy(anires*bx*bz*dBy/dx)
!!                 +d/dx(anires*by*bz*dBx/dy) - d/dy(anires*bx*bz*dBx/dy)
!!
!!                 
!! ARGUMENTS
!! 
!!   iVar         : Variable on which the diffusion operation is performed (e.g., MAGX_VAR)
!!   iFactorsB    : B factors in the equation with spatial variation.
!!   iFactorA     : A factors in the equation with spatial variation.
!!   bcTypes      : Boundary condition types.  Should be chosen from the constants
!!                  GRID_PDE_BND_* defined in Grid_interface.F90, or the special value VACUUM
!!                  defined in constants.h.
!!                  Presently OUTFLOW and VACUUM are supported, DIRICHLET less well tested.
!!   bcValues     : Values of iVar,iFactorB (!DEV: ??) on boundary (currently used for DIRICHLET and GIVENGRAD BCs).                        
!!   dt           : The time step.
!!   alpha        : varies scheme (0-> Explicit, 1-> backward euler, 0.5 -> Crank-Nicolson
!!   blockCount   : The number of blocks in the list.   
!!   blockList    : The list of blocks on which the solution must be updated.        
!!   JacobiMatrix : TRUE computes A; FALSE computes M.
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
!!   Currently, gr_hypreCreateMatrixMag is called from Grid_advanceMagDiffusion with
!!   JacobiMatrix==.FALSE. only when the implicitness parameter theta passed to
!!   Grid_advanceMagDiffusion is 0.
!!
!! SEE ALSO
!!
!!  Grid_interface
!!***

!!REORDER(4): solnVec

subroutine gr_hypreCreateMatrixMag(iVar, iFactorsB, iFactorA, bcTypes, bcValues, dt, &
     alpha, blockCount, blockList, JacobiMatrix)
  
  use gr_hypreLocalInterface, ONLY: gr_hypreApplyBcToFaceMag
  use gr_hypreData,     ONLY : gr_hypreLower, gr_hypreUpper, &
                               gr_hypreMatA, &
                               gr_hypreSolverType, gr_hypreSlopeLimType, &
                               gr_hypreRefineMIN, gr_hypreRefineMAX, gr_hypreNeghLevels, &
                               gr_hypreSurrBlkSum, gr_hypreNVars, gr_hypreResistivityForm
  use gr_interface,   ONLY : gr_hypreCreateMatrix1BlkMag
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, &
    Grid_getBlkCornerID, Grid_getCellCoords, Grid_getBlkData, Grid_getDeltas, &
    Grid_getFluxDataMag, Grid_getBlkRefineLevel
  use Timers_interface, ONLY : Timers_start, Timers_stop 
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
                               GRID_PDE_BND_NEUMANN,   &
                               GRID_PDE_BND_DIRICHLET
  use gr_hypreSlopeLimiters, ONLY : minmod, mc, vanLeer
  use Driver_interface, ONLY : Driver_abortFlash
  use Grid_data, ONLY : gr_geometry 
  use MagneticResistivity_interface, ONLY : MagneticResistivity
  
  implicit none
#include "Flash.h"  
#include "constants.h"
#include "HYPREf.h"    
  
  !!-----------------------------------------------------------------------
  !!         ARGUMENTS
  !!-----------------------------------------------------------------------
  integer, intent(IN) :: iVar
  integer, intent(IN) :: iFactorsB(2)
  integer, intent(IN) :: iFactorA
  integer, intent(IN) :: bcTypes(6,3)
  real,    intent(IN) :: bcValues(2,6,3)
  real,    intent(IN) :: dt
  real,    intent(IN) :: alpha
  integer, intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  logical, intent(IN) :: JacobiMatrix
      
  !!-----------------------------------------------------------------------
  !!         LOCAL VARIABLES.
  !!-----------------------------------------------------------------------  
  real, PARAMETER :: TINY = 1.e-99
  integer :: ierr
  real, dimension(MDIM)     :: del
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  real :: facsolnVec(NUNK_VARS), dummy
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits 
  integer :: datasize(MDIM), datasizeGC(MDIM)
  integer ::  blockID
  integer ::  nentries 
  integer, allocatable :: stencil_indices(:)
  integer :: i, j, k,  lb
  integer, dimension(2,MDIM):: faces 
  integer :: offsets(19,3)
  real :: isoresimh, isoresiph    !! etapar or etaperp
  real :: isoresjmh, isoresjph
  real :: isoreskmh, isoreskph
  real :: aniresimh, aniresiph    !! (etapar - etaperp)
  real :: aniresjmh, aniresjph
  real :: anireskmh, anireskph
  real :: resimh, resiph          !! iso combined with ani and appropriate
  real :: resjmh, resjph          !! factors of bximh, byimh, bzimh, etc.
  real :: reskmh, reskph
  real :: theta
  real :: dirichlet_multiplier  
  integer :: dir, ii
  real, allocatable :: faceAreas  (:,:,:,:)   
  real, allocatable :: BoxVal(:)
  integer :: var, eqn, entBegin, entEnd
  real :: dx, dy, dz
  logical :: notLowerIBoundary, notUpperIBoundary
  logical :: notLowerJBoundary, notUpperJBoundary
  logical :: notLowerKBoundary, notUpperKBoundary

  !! Pointers for face magnetic fields in each direction
  real, pointer, dimension(:,:,:,:) :: Bfcx, Bfcy, Bfcz
  real :: bximh, bxiph, byimh, byiph, bzimh, bziph
  real :: bxjmh, bxjph, byjmh, byjph, bzjmh, bzjph
  real :: bxkmh, bxkph, bykmh, bykph, bzkmh, bzkph
  real :: modB
  integer :: cvarPARRES, cvarPERPRES
  integer :: fvarMAG, cvarMAGX, cvarMAGY, cvarMAGZ
  logical :: cylgeo
  real, allocatable, dimension(:) :: rCoord

  !! For AMR
  real, dimension(19, MDIM) :: negh_del
  integer ::  mypart, mylevel
  real, allocatable, dimension(:,:,:,:) :: xflux, yflux, zflux

#ifndef MAGZ_VAR
   return
#else

  call Timers_start("gr_hypreCreateMatrixMag")

  cylgeo = .false.
  if (gr_geometry == CYLINDRICAL) cylgeo = .true.

  cvarPARRES   = iFactorsB(1)
  cvarPERPRES  = iFactorsB(2)
  cvarMAGX = MAGX_VAR
  cvarMAGY = MAGY_VAR
  cvarMAGZ = MAGZ_VAR
#if NFACE_VARS > 0
  fvarMAG = MAG_FACE_VAR
#endif

  !! DEV: slope limiting is not implemented for magnetic diffusion, so we don't need these aborts.
  !! Should not use PCG solver if using slope limiter because it will not handle asymmetric matrices accurately.
!  if (gr_hypreSolverType == HYPRE_PCG .and. gr_hypreSlopeLimType /= HYPRESL_NONE) then
!     call Driver_abortFlash("ERROR: gr_hypreCreateMatrixMag is using a slope limiter &
!                            &on transverse B-field gradients, which can lead to an asymmetric matrix. &
!                            &Use a solver other than HYPRE_PCG or turn off slope limiting.")
!  end if

  !! The VanLeer slope limiter was not able to be implemented.
!  if (gr_hypreSlopeLimType == HYPRESL_VANLEER) then
!     call Driver_abortFlash("ERROR: gr_hypreCreateMatrixMag does not yet support VanLeer &
!                            &slope limiter for the transverse gradients. Set gr_hypreSlopeLimType &
!                            &to something other than HYPRESL_VANLEER.")
!  end if

  if(JacobiMatrix) then
     theta = alpha
     dirichlet_multiplier = 1.0
  else
     theta = alpha - 1.0
     dirichlet_multiplier = 0.0     
  end if
  
  nentries = (2*NDIM**2 + 1)*gr_hypreNVars
  !!nentries = 2*NDIM + 1

  mypart = 0 !! part iterator 
  var    = 0  !! var iterator.  
  
  if (blockCount > 0) then
     call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)         
     datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1          
     allocate(xflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
     allocate(yflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
     allocate(zflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
  end if
  
  if(blockCount == 0) then
     call Timers_start("gr_hypreCreateMatrix1BlkMag") 
     call Timers_stop("gr_hypreCreateMatrix1BlkMag")  
     call Timers_start("gr_hypreApplyBcToFaceMag")     
     call Timers_stop("gr_hypreApplyBcToFaceMag")     
  end if

  
  do lb = 1, blockCount 
     
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
     call Grid_getBlkPtr(blockID, solnVec)
     call Grid_getDeltas(blockID, del)
     call Grid_getBlkBC (blockID, faces)
     call Grid_getBlkRefineLevel(blockID,mylevel)

     mypart = mylevel - gr_hypreRefineMIN                  

     datasize(1:MDIM)   = blkLimits(HIGH,1:MDIM)   - blkLimits(LOW,1:MDIM)  +1 
     datasizeGC(1:MDIM) = blkLimitsGC(HIGH,1:MDIM) - blkLimitsGC(LOW,1:MDIM)+1

     
     !!-----------------------------------------------------------------------
     !!         COMPUTE CELL FACE AREAS
     !!-----------------------------------------------------------------------     

     allocate(faceAreas(NDIM, blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
                              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
                              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))              
     
     call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(IAXIS,:,:,:), datasizeGC)        

#if NDIM > 1     
     call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(JAXIS,:,:,:), datasizeGC)       
     
#if NDIM > 2
     call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(KAXIS,:,:,:), datasizeGC)   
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

#if NDIM >= 2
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
#endif

     ! This assumes that calls to Grid_putFluxDataMag and Grid_conserveFluxes have
     ! happened before.  Currently this is done in gr_hypreExchangeFacBMag
     xflux = 0.0
     yflux = 0.0
     zflux = 0.0
     call Grid_getFluxDataMag(blockID,IAXIS,xflux,datasizeGC)
#if NDIM >= 2
     call Grid_getFluxDataMag(blockID,JAXIS,yflux,datasizeGC)
#if NDIM == 3
     call Grid_getFluxDataMag(blockID,KAXIS,zflux,datasizeGC)
#endif
#endif

     call Timers_start("gr_hypreCreateMatrix1BlkMag") 
     call gr_hypreCreateMatrix1BlkMag(iVar, iFactorsB, dt, theta, &
       blkLimits, datasize, solnVec, nentries, faces, mylevel, var, faceAreas, &
       del, negh_del, xflux,yflux,zflux, lb, blockID)
     call Timers_stop("gr_hypreCreateMatrix1BlkMag") 

     call Timers_start("gr_hypreApplyBcToFaceMag")
     do eqn=0, gr_hypreNVars-1
        dir = ILO_FACE
        do i = IAXIS, NDIM
           do j = LOW, HIGH
              if (faces(j,i) /= NOT_BOUNDARY) then
                 call gr_hypreApplyBcToFaceMag(blkLimits,blkLimitsGC,mypart,eqn,iFactorsB,bcTypes(dir,eqn+1),dir, &
                      bcValues(:,dir,eqn+1), dt, theta, del(i), gr_hypreLower(lb,:), dirichlet_multiplier, &
                      faceAreas(i,:,:,:), solnVec, blockID)
              end if
              dir = dir + 1
           end do
        end do
     end do
     call Timers_stop("gr_hypreApplyBcToFaceMag")

     call Grid_releaseBlkPtr(blockID, solnVec)
     deallocate (faceAreas)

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

 call Timers_stop("gr_hypreCreateMatrixMag")

 return

#endif
end subroutine gr_hypreCreateMatrixMag
