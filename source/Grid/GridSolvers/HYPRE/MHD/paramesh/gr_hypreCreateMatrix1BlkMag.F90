!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreCreateMatrix1BlkMag
!!
!!  NAME 
!!
!!   gr_hypreCreateMatrix1BlkMag
!!
!!  SYNOPSIS
!!
!!   call gr_hypreCreateMatrix1BlkMag(integer(IN)       :: iVar,
!!                             integer(IN),dimension(2) :: iFactorsB,
!!                             real(IN)                 :: dt,
!!                             real(IN)                 :: theta,
!!                             integer(IN)              :: blkLimits,
!!                             integer(IN)              :: datasize,
!!                             real(IN)                 :: solnVec,
!!                             integer(IN)              :: nentries,
!!                             integer(IN)              :: faces,
!!                             integer(IN)              :: mylevel,
!!                             integer(IN)              :: var,
!!                             real(IN)                 :: faceAreas,
!!                             real(IN)                 :: del, negh_del
!!                             real(IN)                 :: xflux,yflux,zflux,
!!                             integer(IN)              ::  lb,
!!                             integer(IN)              :: blockID)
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
!!              -OR-          dB/dt = - curl(etaperp*j)
!!
!!      Isotropic part: dBx/dt = -(d/dy(isores*(dBy/dx-dBx/dy)) - d/dz(isores*(dBx/dz - dBz/dx)))
!!                      dBy/dt = -(-d/dx(isores*(dBy/dx-dBx/dy)) + d/dz(isores*(dBz/dy - dBy/dz)))
!!        dBx/dt = +d/dy(isores*dBx/dy) + d/dz(isores*dBx/dz) 
!!                 -d/dy(isores*dBy/dx) - d/dz(isores*dBz/dx)
!!
!!      Anisotropic equation is only implemented for explicit solver, or for
!!      implicit solver with UG (not AMR). 
!! 
!!      This AMR implementation only works in 1D or 2D, and in 2D, the transverse terms
!!      such as dBx/dt = -d/dy(isores*dBy/dx) are not yet implemented.
!!
!! 
!! ARGUMENTS
!! 
!!   iVar         : Variable on which the diffusion operation is performed (e.g., MAGX_VAR)
!!   iFactorsB    : B factors in the equation with spatial variation.
!!   dt           : The time step.
!!
!! SIDE EFFECTS
!!
!!   On return, the elements of the HYPRE matrix A that represent the second-derivative
!!   operator (div B grad) term have been defined, and it is ready for use.
!!   The gr_hypreData module variable gr_hypreMatA holds the
!!   handle for the HYPRE Solver object.
!!
!! MORE NOTES
!!
!!   This routine does not actually 'create' the matrix object in the sense of HYPRE.
!!   It expects a matrix object already created and initialized; that is done,
!!   together with initialization of the grid object, in gr_hypreSetupGrid.
!!
!! SEE ALSO
!!
!!  Grid_interface
!!***

!!REORDER(4): solnVec

subroutine gr_hypreCreateMatrix1BlkMag(iVar, iFactorsB, dt, theta, &
       blkLimits, datasize, solnVec, nentries, faces, mylevel, var, faceAreas, &
       del, negh_del, xflux,yflux,zflux, lb, blockID)
  
  use gr_hypreLocalInterface, ONLY: gr_hypreApplyBcToFaceMag
  use gr_hypreData,     ONLY : gr_hypreLower, gr_hypreUpper, &
                               gr_hypreMatA, &
                               gr_hypreSolverType, gr_hypreSlopeLimType, &
                               gr_hypreRefineMIN, gr_hypreRefineMAX, gr_hypreNeghLevels, &
                               gr_hypreNVars, gr_hypreResistivityForm, gr_hypreMagHarmonicAvg
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, &
    Grid_getBlkCornerID, Grid_getCellCoords, Grid_getBlkData, Grid_getDeltas
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
                               GRID_PDE_BND_NEUMANN,   &
                               GRID_PDE_BND_DIRICHLET
  use gr_hypreSlopeLimiters, ONLY : minmod, mc, vanLeer
  use Driver_interface, ONLY : Driver_abortFlash
  use Driver_data, ONLY : dr_simTime
  use Grid_data, ONLY : gr_geometry 
  use MagneticResistivity_interface, ONLY : MagneticResistivity
  
#ifdef FLASH_HYPRE_CUDA
  use, intrinsic :: iso_c_binding
  use, intrinsic :: iso_fortran_env, only: int64
  use gr_hypreCudaWrapper 
#endif

  implicit none
#include "Flash.h"  
#include "constants.h"
#include "HYPREf.h"    
  
  !!-----------------------------------------------------------------------
  !!         ARGUMENTS
  !!-----------------------------------------------------------------------
  integer, intent(IN) :: iVar
  integer, intent(IN) :: iFactorsB(2)
  real,    intent(IN) :: dt
  real,    intent(IN) :: theta
  real, intent(IN), dimension(MDIM)     :: del
  real, intent(IN), dimension(19,MDIM) :: negh_del
  integer, intent(IN), dimension(2,MDIM):: blkLimits 
  integer, intent(IN) :: datasize(MDIM)
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, intent(IN) ::  mylevel
  integer, intent(IN) ::  var
  integer, intent(IN) ::  nentries
  integer, dimension(2,MDIM), intent(IN) :: faces 
  real, intent(IN), dimension(:,:,:,:) :: xflux, yflux, zflux
  real, intent(IN) :: faceAreas(:,:,:,:)  
  integer, intent(IN) :: lb, blockID
      
  !!-----------------------------------------------------------------------
  !!         LOCAL VARIABLES.
  !!-----------------------------------------------------------------------  
  real, PARAMETER :: TINY = 1.e-99
  integer :: ierr
  integer, dimension(2,MDIM):: dummy, blkLimitsGC 
  integer, allocatable :: stencil_indices(:)
  integer :: i, j, k
  integer :: offsets(19,3)
  integer :: dir, iter
#ifdef FLASH_HYPRE_CUDA
  real, pointer :: BoxVal(:)
  type(c_ptr) :: p_values
  integer :: dataLen, stat 
#else
  real, allocatable :: BoxVal(:)
#endif

  integer :: eqn, entBegin, entEnd
  real :: dx, dy, dz
  logical :: notLowerIBoundary, notUpperIBoundary
  logical :: notLowerJBoundary, notUpperJBoundary
  logical :: notLowerKBoundary, notUpperKBoundary

  integer :: cvarPARRES, cvarPERPRES
  logical :: cylgeo
  real, allocatable, dimension(:) :: rCoord

  !! For AMR
  real, dimension(19,MDIM) :: mynegh_del
  integer :: myNeghLevel(nentries/gr_hypreNVars)
  integer :: mypart, pos(NDIM)
  integer :: numGraph
  real, allocatable, dimension(:,:,:,:) :: myflux
  real, allocatable :: graph_value(:)

  cylgeo = .false.
  if (gr_geometry == CYLINDRICAL) cylgeo = .true.

  cvarPARRES   = iFactorsB(1)
  cvarPERPRES  = iFactorsB(2)


  allocate(graph_value(1:nentries))
  allocate(stencil_indices(1:nentries))
  do i = 1, nentries
     stencil_indices(i) = i-1
  enddo


  !allocate(myflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
  allocate(myflux(size(xflux,DIM=1),size(xflux,DIM=2),size(xflux,DIM=3),size(xflux,DIM=4)))

  
#ifdef FLASH_HYPRE_CUDA
  dataLen=nentries*product(dataSize(1:NDIM))
  stat = device_malloc_managed(int(dataLen * 8, int64), p_values)
  call c_f_pointer(p_values, BoxVal, [dataLen])
#else
  allocate(BoxVal(nentries*product(datasize(1:NDIM))))
#endif

  mypart = mylevel - gr_hypreRefineMIN                  

     
  !! iter mappings  (iter+9 through iter+18 for 3D only)
  !! These mappings are initialized as offsets in gr_hypreSetupGrid()
  !! iter --> i,j,k         iter+1 --> i-1,j,k     iter+2 --> i+1,j,k
  !! iter+3 --> i,j-1,k     iter+4 --> i,j+1,k     iter+5 --> i-1,j-1,k
  !! iter+6 --> i+1,j-1,k   iter+7 --> i-1,j+1,k   iter+8 --> i+1,j+1,k
  !!
  !! iter+9 --> i,j,k-1      iter+10 --> i,j,k+1
  !! iter+11 --> i-1,j,k-1   iter+12 --> i-1,j,k+1   iter+13 --> i+1,j,k-1   iter+14 --> i+1,j,k+1
  !! iter+15 --> i,j-1,k-1   iter+16 --> i,j+1,k-1   iter+17 --> i,j-1,k+1   iter+18 --> i,j+1,k+1

  !! define offsets according to above iter mappings (used in slope limiter function)
  !! note that these offsets use the FLASH i,j,k convention, not HYPRE's
  offsets(:,:) = 0
  offsets(2,1) = -1
  offsets(3,1) = +1
#if NDIM > 1
  offsets(4,2) = -1
  offsets(5,2) = +1
#endif

  !! stencil offsets for full anisotropic implementation
#if NDIM > 1
  offsets(6,1) = -1
  offsets(6,2) = -1
  offsets(7,1) = +1
  offsets(7,2) = -1
  offsets(8,1) = -1
  offsets(8,2) = +1
  offsets(9,1) = +1
  offsets(9,2) = +1
#if NDIM > 2
  offsets(10,3) = -1
  offsets(11,3) = +1
  offsets(12,1) = -1
  offsets(12,3) = -1
  offsets(13,1) = -1
  offsets(13,3) = +1
  offsets(14,1) = +1
  offsets(14,3) = -1
  offsets(15,1) = +1
  offsets(15,3) = +1
  offsets(16,2) = -1
  offsets(16,3) = -1
  offsets(17,2) = +1
  offsets(17,3) = -1
  offsets(18,2) = -1
  offsets(18,3) = +1
  offsets(19,2) = +1
  offsets(19,3) = +1
#endif
#endif


  !! In cylindrical geometry, we also need the r-coordinate to add a
  !! geometrical source term for derivatives of the form 1/r*d(r*Bphi)/dr
  !! Terms that need to be altered are marked with @ symbol
  if (cylgeo) then
     call Grid_getBlkIndexLimits(blockID,dummy,blkLimitsGC)
     allocate(rCoord(blkLimitsGC(HIGH,IAXIS)))
     call Grid_getCellCoords(IAXIS,blockID, CENTER,.true.,rCoord, blkLimitsGC(HIGH,IAXIS))
  end if   

     

  !! We construct the matrix A (of AX=b) here, without taking into
  !! account those values in domain GC regions. For example, BoxVal at
  !! iter = blkLimits(LOW,IAXIS) or blkLimits(HIGH, IAXIS) when on a domain
  !! boundary does not include resimh or resiph in this do-loop (for "normal"
  !! terms, "transverse" terms can be non-zero on domain boundaries).
  !! This is effectively a homogeneous Neumann condition (all derivatives
  !! across domain boundaries are zero). Any other BC requires a call to
  !! gr_hypreApplyBcToFaceMag to modify cells on the boundaries.

  !! We loop over all 3 equations in this order:
  !!  dBx/dt, dBy/dt, dBz/dt

  do eqn = 0, gr_hypreNVars - 1

     iter = 1
     BoxVal = 0.0

     do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
        do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
           do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      

              !!-----------------------------------------------------------------------
              !!         SWAP INDICES FOR FLASH-HYPRE COMPATIBILITY.
              !!-----------------------------------------------------------------------
#if NDIM == 1
              pos(1) = gr_hypreLower(lb,1) + (i-blkLimits(LOW,IAXIS))
#endif
#if NDIM == 2                                 
              pos(1) = gr_hypreLower(lb,1) + (j-blkLimits(LOW,JAXIS))
              pos(2) = gr_hypreLower(lb,2) + (i-blkLimits(LOW,IAXIS))
#endif
#if NDIM == 3
              pos(1) = gr_hypreLower(lb,1) + (k-blkLimits(LOW,KAXIS))
              pos(2) = gr_hypreLower(lb,2) + (j-blkLimits(LOW,JAXIS))
              pos(3) = gr_hypreLower(lb,3) + (i-blkLimits(LOW,IAXIS))
#endif         
              
              !!-----------------------------------------------------------------------
              !!         STENCILED VALUES TO BE FED INTO HYPRE MATRIX.
              !!-----------------------------------------------------------------------

              !! Domain boundary logicals
              notLowerIBoundary = .FALSE.
              notUpperIBoundary = .FALSE.
              notLowerJBoundary = .FALSE.
              notUpperJBoundary = .FALSE.
              notLowerKBoundary = .FALSE.
              notUpperKBoundary = .FALSE.

              if ((i /= blkLimits(LOW, IAXIS)) .or. (faces(1,IAXIS) == NOT_BOUNDARY)) notLowerIBoundary = .TRUE.
              if ((i /= blkLimits(HIGH, IAXIS)) .or. (faces(2,IAXIS) == NOT_BOUNDARY)) notUpperIBoundary = .TRUE.
#if NDIM > 1
              if ((j /= blkLimits(LOW, JAXIS)) .or. (faces(1,JAXIS) == NOT_BOUNDARY)) notLowerJBoundary = .TRUE.
              if ((j /= blkLimits(HIGH, JAXIS)) .or. (faces(2,JAXIS) == NOT_BOUNDARY)) notUpperJBoundary = .TRUE.
#if NDIM > 2
              if ((k /= blkLimits(LOW, KAXIS)) .or. (faces(1,KAXIS) == NOT_BOUNDARY)) notLowerKBoundary = .TRUE.
              if ((k /= blkLimits(HIGH, KAXIS)) .or. (faces(2,KAXIS) == NOT_BOUNDARY)) notUpperKBoundary = .TRUE.
#endif
#endif

              !! Set my neighbor level array (-1 = neighbor is coarser, 0 = same level, +1 = neighbor is finer)
              !! Neighbor level is cell neighbor, and it can only be different at block boundaries.
              !! The negh_del array refers to the block neighbor, and does not store correct del
              !! if block neighbor is at same refinement level. So only use the negh_del array if 
              !! the gradient in question is at a block boundary and myNeghLevel /= 0.
              !! Need to correct negh_del at some corners, create and use mynegh_del array instead
              myNeghLevel = 0
              mynegh_del = negh_del
              if (notLowerIBoundary .and. i == blkLimits(LOW,IAXIS) .and. mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,1+K3D))&
                 myNeghLevel(2) = -1
              if (notLowerIBoundary .and. i == blkLimits(LOW,IAXIS) .and. mylevel < gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,1+K3D))&
                 myNeghLevel(2) = 1
              if (notUpperIBoundary .and. i == blkLimits(HIGH,IAXIS) .and. mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,1+K3D))&
                 myNeghLevel(3) = -1
              if (notUpperIBoundary .and. i == blkLimits(HIGH,IAXIS) .and. mylevel < gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,1+K3D))&
                 myNeghLevel(3) = 1
#if NDIM > 1
              if (notLowerJBoundary .and. j == blkLimits(LOW,JAXIS) .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,1+K3D))&
                 myNeghLevel(4) = -1
              if (notLowerJBoundary .and. j == blkLimits(LOW,JAXIS) .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,1+K3D))&
                 myNeghLevel(4) = 1
              if (notUpperJBoundary .and. j == blkLimits(HIGH,JAXIS) .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,1+K3D))&
                 myNeghLevel(5) = -1
              if (notUpperJBoundary .and. j == blkLimits(HIGH,JAXIS) .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,1+K3D))&
                 myNeghLevel(5) = 1

           if (notLowerIBoundary .and. notLowerJBoundary .and. i == blkLimits(LOW,IAXIS) .and. j == blkLimits(LOW,JAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,LEFT_EDGE,1+K3D)) then
              myNeghLevel(6) = -1
           else if (notLowerIBoundary .and. notLowerJBoundary .and. i == blkLimits(LOW,IAXIS) .and. j == blkLimits(LOW,JAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,LEFT_EDGE,LEFT_EDGE,1+K3D)) then
              myNeghLevel(6) = 1
           else if (notLowerIBoundary .and. i == blkLimits(LOW,IAXIS) .and. j /= blkLimits(LOW,JAXIS)) then
              myNeghLevel(6) = myNeghLevel(2)
              mynegh_del(6,:) = negh_del(2,:)
           else if (notLowerJBoundary .and. i /= blkLimits(LOW,IAXIS) .and. j == blkLimits(LOW,JAXIS)) then
              myNeghLevel(6) = myNeghLevel(4)
              mynegh_del(6,:) = negh_del(4,:)
           else if (.not. notLowerIBoundary) then
              myNeghLevel(6) = myNeghLevel(4)
           else if (.not. notLowerJBoundary) then
              myNeghLevel(6) = myNeghLevel(2)
           end if

           if (notUpperIBoundary .and. notLowerJBoundary .and. i == blkLimits(HIGH,IAXIS) .and. j == blkLimits(LOW,JAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,LEFT_EDGE,1+K3D)) then
              myNeghLevel(7) = -1
           else if (notUpperIBoundary .and. notLowerJBoundary .and. i == blkLimits(HIGH,IAXIS) .and. j == blkLimits(LOW,JAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,RIGHT_EDGE,LEFT_EDGE,1+K3D)) then
              myNeghLevel(7) = 1
           else if (notUpperIBoundary .and. i == blkLimits(HIGH,IAXIS) .and. j /= blkLimits(LOW,JAXIS)) then
              myNeghLevel(7) = myNeghLevel(3)
              mynegh_del(7,:) = negh_del(3,:)
           else if (notLowerJBoundary .and. i /= blkLimits(HIGH,IAXIS) .and. j == blkLimits(LOW,JAXIS)) then
              myNeghLevel(7) = myNeghLevel(4)
              mynegh_del(7,:) = negh_del(4,:)
           else if (.not. notUpperIBoundary) then
              myNeghLevel(7) = myNeghLevel(4)
           else if (.not. notLowerJBoundary) then
              myNeghLevel(7) = myNeghLevel(3)
           end if

           if (notLowerIBoundary .and. notUpperJBoundary .and. i == blkLimits(LOW,IAXIS) .and. j == blkLimits(HIGH,JAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,RIGHT_EDGE,1+K3D)) then
              myNeghLevel(8) = -1
           else if (notLowerIBoundary .and. notUpperJBoundary .and. i == blkLimits(LOW,IAXIS) .and. j == blkLimits(HIGH,JAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,LEFT_EDGE,RIGHT_EDGE,1+K3D)) then
              myNeghLevel(8) = 1
           else if (notLowerIBoundary .and. i == blkLimits(LOW,IAXIS) .and. j /= blkLimits(HIGH,JAXIS)) then
              myNeghLevel(8) = myNeghLevel(2)
              mynegh_del(8,:) = negh_del(2,:)
           else if (notUpperJBoundary .and. i /= blkLimits(LOW,IAXIS) .and. j == blkLimits(HIGH,JAXIS)) then
              myNeghLevel(8) = myNeghLevel(5)
              mynegh_del(8,:) = negh_del(5,:)
           else if (.not. notLowerIBoundary) then
              myNeghLevel(8) = myNeghLevel(5)
           else if (.not. notUpperJBoundary) then
              myNeghLevel(8) = myNeghLevel(2)
           end if

           if (notUpperIBoundary .and. notUpperJBoundary .and. i == blkLimits(HIGH,IAXIS) .and. j == blkLimits(HIGH,JAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,RIGHT_EDGE,1+K3D)) then
              myNeghLevel(9) = -1
           else if (notUpperIBoundary .and. notUpperJBoundary .and. i == blkLimits(HIGH,IAXIS) .and. j == blkLimits(HIGH,JAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,RIGHT_EDGE,RIGHT_EDGE,1+K3D)) then
              myNeghLevel(9) = 1
           else if (notUpperIBoundary .and. i == blkLimits(HIGH,IAXIS) .and. j /= blkLimits(HIGH,JAXIS)) then
              myNeghLevel(9) = myNeghLevel(3)
              mynegh_del(9,:) = negh_del(3,:)
           else if (notUpperJBoundary .and. i /= blkLimits(HIGH,IAXIS) .and. j == blkLimits(HIGH,JAXIS)) then
              myNeghLevel(9) = myNeghLevel(5)
              mynegh_del(9,:) = negh_del(5,:)
           else if (.not. notUpperIBoundary) then
              myNeghLevel(9) = myNeghLevel(5)
           else if (.not. notUpperJBoundary) then
              myNeghLevel(9) = myNeghLevel(3)
           end if
#endif

              !! Current cell dimensions
              dx = del(IAXIS)
              dy = del(JAXIS)
              dz = del(KAXIS)

              numGraph = 0

              !! Set box values depending on var (the component of the
              !! magnetic diffusion equation to be added to the matrix)
              !! eqn is the LHS of the current part of the equation:
              !! 0, 1, 2 --> Bx, By, Bz
              select case (eqn)

              case (0) !! dBx/dt = d/dy(eta*dBx/dy) + d/dz(eta*dBx/dz)
                       !!         -d/dy(eta*dBy/dx) - d/dz(eta*dBz/dx)
#if NDIM > 1
                 call addNormTerm(iter+3,iter+4,mydel(JAXIS,1,4),mydel(JAXIS,1,5),0,&
                    notLowerJBoundary,notUpperJBoundary)

                 call addTransTerm(1,1,1)    !! graddir, plane, comp
#endif

              case (1) !! dBy/dt = d/dz(eta*dBy/dz) + d/dx(eta*dBy/dx)
                       !!         -d/dz(eta*dBz/dy) - d/dx(eta*dBx/dy)
                 call addNormTerm(iter+1,iter+2,mydel(IAXIS,1,2),mydel(IAXIS,1,3),1,&
                    notLowerIBoundary,notUpperIBoundary)
#if NDIM > 1
                 call addTransTerm(2,1,0)
#endif

              case (2) !! dBz/dt = d/dx(eta*dBz/dx@) + d/dy(eta*dBz/dy)
                       !!         -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
                 if (cylgeo) then
                    call addNormTerm(iter+1,iter+2,mydel(IAXIS,1,2),mydel(IAXIS,1,3),2,&
                       notLowerIBoundary,notUpperIBoundary,cylgeo)
                 else
                    call addNormTerm(iter+1,iter+2,mydel(IAXIS,1,2),mydel(IAXIS,1,3),2,&
                       notLowerIBoundary,notUpperIBoundary)
                 end if
#if NDIM > 1
                 call addNormTerm(iter+3,iter+4,mydel(JAXIS,1,4),mydel(JAXIS,1,5),2,&
                    notLowerJBoundary,notUpperJBoundary)
#endif
              end select


              iter = iter + nentries
           end do
        end do
     end do

     call HYPRE_SStructMatrixSetBoxValues(gr_hypreMatA, mypart, gr_hypreLower(lb,1:NDIM), &
          gr_hypreUpper(lb,1:NDIM), eqn, nentries, stencil_indices(1:nentries), BoxVal(:), ierr)

  end do   !! eqn loop


  deallocate(myflux)

#ifdef FLASH_HYPRE_CUDA
  stat = device_free(p_values) !B.Liu
#else
  deallocate(BoxVal)
#endif

  if (cylgeo) deallocate(rCoord)
     
  deallocate (graph_value,stencil_indices)

  return

  
contains

  !! Function used to calculate distance between two neighboring cells
  !! direction is either IAXIS, JAXIS, or KAXIS
  !! index1 and index2 are the stencil indices of the neighboring cells
  function mydel(direction,index1,index2)
    implicit none
    real :: mydel
    integer, intent(IN) :: direction, index1, index2

    if (myNeghLevel(index1) == 0 .and. myNeghLevel(index2) == 0) mydel = del(direction) 
    if (myNeghLevel(index1) /= 0 .and. myNeghLevel(index2) == 0) mydel = 0.5*(mynegh_del(index1,direction) + del(direction))
    if (myNeghLevel(index1) == 0 .and. myNeghLevel(index2) /= 0) mydel = 0.5*(del(direction) + mynegh_del(index2,direction))
    if (myNeghLevel(index1) /= 0 .and. myNeghLevel(index2) /= 0) mydel = 0.5*(mynegh_del(index1,direction) &
                                                                              + mynegh_del(index2,direction))
  end function


  !! Gets number of neighbors
  function myNumNegh(direction,face)
    use gr_hypreData, ONLY : gr_hypreSurrBlkSum
    implicit none
    integer :: myNumNegh
    integer :: direction, face

    select case (direction)
    case (IAXIS)
       myNumNegh = gr_hypreSurrBlkSum(lb) % regionInfo(face,1+K2D,1+K3D) % numNegh 
    case (JAXIS)
       myNumNegh = gr_hypreSurrBlkSum(lb) % regionInfo(1+K1D,face,1+K3D) % numNegh 
    case (KAXIS)
       myNumNegh = gr_hypreSurrBlkSum(lb) % regionInfo(1+K1D,1+K2D,face) % numNegh 
    end select

  end function


  !! Gets face values when we are at a fine cell looking at a coarse cell,
  !! or when we are using the stenciled relationship.
  subroutine myGetFaceValues(myeta, direction, withoutArea)
    implicit none
    real, intent(OUT) :: myeta
    integer, intent(IN) :: direction
    logical, intent(IN), optional :: withoutArea
    logical :: withoutAreaLoc, harmonic
    real :: faceFactor, leftEta, rightEta

    harmonic = gr_hypreMagHarmonicAvg

    if (present(withoutArea)) then
       withoutAreaLoc = withoutArea
    else
       withoutAreaLoc = .false.
    end if

    !! For Bphi diffusion in cylindrical, we do not use the integral
    !! form of the flux conservation law. We instead do a finite
    !! difference, so we do not use the face area factor.
    if (withoutAreaLoc) then
       faceFactor = 1.0
    else
       select case (direction)
       case (ILO_FACE)
          faceFactor = faceAreas(IAXIS,i,j,k)
       case (IHI_FACE)
          faceFactor = faceAreas(IAXIS,i+1,j,k)
       case (JLO_FACE)
          faceFactor = faceAreas(JAXIS,i,j,k)
       case (JHI_FACE)
          faceFactor = faceAreas(JAXIS,i,j+1,k)
       case (KLO_FACE)
          faceFactor = faceAreas(KAXIS,i,j,k)
       case (KHI_FACE)
          faceFactor = faceAreas(KAXIS,i,j,k+1)
       end select
    end if

    select case (direction)
    case (ILO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          leftEta=solnVec(cvarPARRES,i-1,j,k)
          rightEta=solnVec(cvarPARRES,i,j,k)
       else
          leftEta=solnVec(cvarPERPRES,i-1,j,k)
          rightEta=solnVec(cvarPERPRES,i,j,k)
       end if

    case (IHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          leftEta=solnVec(cvarPARRES,i,j,k)
          rightEta=solnVec(cvarPARRES,i+1,j,k)
       else
          leftEta=solnVec(cvarPERPRES,i,j,k)
          rightEta=solnVec(cvarPERPRES,i+1,j,k)
       end if

    case (JLO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          leftEta=solnVec(cvarPARRES,i,j-1,k)
          rightEta=solnVec(cvarPARRES,i,j,k)
       else
          leftEta=solnVec(cvarPERPRES,i,j-1,k)
          rightEta=solnVec(cvarPERPRES,i,j,k)
       end if

    case (JHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          leftEta=solnVec(cvarPARRES,i,j,k)
          rightEta=solnVec(cvarPARRES,i,j+1,k)
       else
          leftEta=solnVec(cvarPERPRES,i,j,k)
          rightEta=solnVec(cvarPERPRES,i,j+1,k)
       end if

    case (KLO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          leftEta=solnVec(cvarPARRES,i,j,k-1)
          rightEta=solnVec(cvarPARRES,i,j,k)
       else
          leftEta=solnVec(cvarPERPRES,i,j,k-1)
          rightEta=solnVec(cvarPERPRES,i,j,k)
       end if

    case (KHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          leftEta=solnVec(cvarPARRES,i,j,k)
          rightEta=solnVec(cvarPARRES,i,j,k+1)
       else
          leftEta=solnVec(cvarPERPRES,i,j,k)
          rightEta=solnVec(cvarPERPRES,i,j,k+1)
       end if
    end select
    if (harmonic) then
      myeta = 2.*leftEta*rightEta/(leftEta+rightEta)
    else
      myeta = 0.5*(leftEta+rightEta)
    endif
    myeta = myeta*faceFactor

  end subroutine myGetFaceValues



  !! Adds term of the form d/dm(eta*d/dm), where m = x,y, or z
  !! Routine is given left-m index and right-m index, and dm
  subroutine addNormTerm(left,right,delleft,delright,comp,notLeftBoundary,notRightboundary,addcylfact)
    implicit none
    integer, intent(IN) :: left, right
    real, intent(IN) :: delleft, delright
    integer, intent(IN) :: comp
    logical, intent(IN) :: notLeftBoundary, notRightBoundary
    logical, intent(IN), optional :: addcylfact

    real :: etaleft, etaright
    integer :: compOffset
    logical :: addcylfactLoc
    real :: inv_dVr_im, inv_dVr_ip
    integer :: neghleft, neghright, eachNegh, numNegh, ii, firstNegh
    integer :: direction, ioff, joff, koff
    logical :: useFD

    !! For Bphi diffusion, use finite difference
    if (cylgeo .and. comp==2) then
       useFD = .true.
    else
       useFD = .false.
    end if

    neghleft = left-iter+1    !! 2, 4, or 10
    neghright = right-iter+1  !! 3, 5, or 11
    ioff = 0 ; joff = 0 ; koff = 0
    select case (neghleft)
    case (2)
       direction = IAXIS
       ioff = 1
       myflux = xflux
    case (4)
       direction = JAXIS
       joff = 1
       myflux = yflux
    case (10)
       direction = KAXIS
       koff = 1
       myflux = zflux
    end select

    compOffset = comp*nentries/gr_hypreNVars

    !! For Bphi diffusion in r-direction, add cylindrical r-factors
    if (present(addcylfact)) then
       addcylfactLoc = addcylfact
    else
       addcylfactLoc = .false.
    end if

    !! At F/C boundaries, values are stored using the hypre graph object
    !! Graph values must be assigned with care (with the correct ii index)
    !! In 1D, xflux(1,:,:,:) = eta*area
    !!        xflux(2,:,:,:) = eta
    !! In 2D, xflux(1:2,:,:,:) = eta*area
    !!        xflux(3:4,:,:,:) = eta
    !! In 3D, xflux(1:4,:,:,:) = eta*area
    !!        xflux(5:8,:,:,:) = eta
    !! Same for yflux and zflux
    if (useFD) then
       firstNegh = 2**(NDIM-1) + 1
    else
       firstNegh = 1
    end if


    etaleft = 0.
    if (notLeftBoundary) then
       if (myNeghLevel(neghleft) /= 0) then 
          !! F/C BOUNDARY
          numNegh = myNumNegh(direction,LEFT_EDGE)
          do eachNegh = 1, numNegh                                                            
             ii = nentries + eachNegh-1 + numGraph
             if (myNeghLevel(neghleft) > 0) then
                !! we are on coarse cell, use fine cell area on fluxes
                etaleft = myflux(firstNegh+eachNegh-1,i,j,k) 
                if (addcylfactLoc) then
                   inv_dVr_im = rCoord(i)*rCoord(i) - (rCoord(i-1)+0.25*dx)*abs(rCoord(i-1)+0.25*dx)
                   inv_dVr_im = 2.0/inv_dVr_im
                   etaleft = etaleft*inv_dVr_im
                   graph_value(1) = -0.5*etaleft*abs(rCoord(i-1)+0.25*dx)*theta*dt/dx
                else
                   if (useFD) etaleft = 0.5*etaleft/del(direction)
                   graph_value(1) = -etaleft*theta*dt/delleft
                end if
             else
                !! we are on fine cell and looking at coarse block, use regular averaging.
                if (addcylfactLoc) then
                   call myGetFaceValues(etaleft,2*direction-1,addcylfactLoc)
                   inv_dVr_im = rCoord(i)*rCoord(i) - (rCoord(i-1)-0.5*dx)*abs(rCoord(i-1)-0.5*dx)
                   inv_dVr_im = 2.0/inv_dVr_im
                   etaleft = etaleft*inv_dVr_im
                   graph_value(1) = -etaleft*abs(rCoord(i-1)-0.5*dx)*theta*dt/dx
                else
                   call myGetFaceValues(etaleft,2*direction-1,useFD)
                   if (useFD) etaleft = etaleft/del(direction)
                   graph_value(1) = -etaleft*theta*dt/delleft
                end if
             end if
             call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value,ierr)
          end do
          if (addcylfactLoc) then
             if (numNegh > 1) etaleft = sum(myflux(firstNegh:firstNegh+numNegh-1,i,j,k))&
                                        /real(numNegh)*inv_dVr_im
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + &
                theta*dt*rCoord(i)*etaleft/dx
          else
             if (numNegh > 1) then
                etaleft = sum(myflux(firstNegh:firstNegh+numNegh-1,i,j,k))
                if (useFD) etaleft = etaleft/real(numNegh)/del(direction)
             endif
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaleft/delleft
          end if
          numGraph = numGraph + numNegh                    
       else
          !! STENCILED RELATIONSHIP
          !! In cylindrical, dBz/dx --> 1/r*d(r*Bphi)/dr = d(2*r*Bphi)/d(r**2)
          !! etaleft is always non-zero, so we need to check if we're next to the
          !! lower-r boundary before we use that term, whereas etaright should 
          !! only be zero when next to the upper-r boundary
          if (addcylfactLoc) then
             call myGetFaceValues(etaleft,2*direction-1,addcylfactLoc)
             inv_dVr_im = rCoord(i)*rCoord(i) - rCoord(i-1)*abs(rCoord(i-1))
             inv_dVr_im = 2.0/inv_dVr_im
             BoxVal(left+compOffset) = BoxVal(left+compOffset) - &
                theta*dt*etaleft*abs(rCoord(i-1))*inv_dVr_im/dx
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + &
                theta*dt*rCoord(i)*etaleft*inv_dVr_im/dx
          else
             call myGetFaceValues(etaleft,2*direction-1,useFD)
             if (useFD) etaleft = etaleft/del(direction)
             BoxVal(left+compOffset) = BoxVal(left+compOffset) - theta*dt*etaleft/del(direction)
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaleft/del(direction)
          end if
       end if
    end if
    
    !! If we're next to the r=0  boundary, we need to include a special BC:
    !! Bphi_i-1 = -Bphi_i
    if (addcylfactLoc .and. (.not. notLeftBoundary)) then
       if (rCoord(i-1) < 0.) then
          call myGetFaceValues(etaleft,2*direction-1,addcylfactLoc)
          inv_dVr_im = rCoord(i)*rCoord(i) - rCoord(i-1)*abs(rCoord(i-1))
          inv_dVr_im = 2.0/inv_dVr_im
          BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + &
             theta*dt*etaleft*inv_dVr_im*(rCoord(i) + abs(rCoord(i-1)))/dx
       end if
    end if


    etaright = 0.
    if (notRightBoundary) then
       if (myNeghLevel(neghright) /= 0) then 
          !! F/C BOUNDARY
          numNegh = myNumNegh(direction,RIGHT_EDGE)
          do eachNegh = 1, numNegh                                                            
             ii = nentries + eachNegh-1 + numGraph
             if (myNeghLevel(neghright) > 0) then
                !! we are on coarse cell, use fine cell area on fluxes
                etaright = myflux(firstNegh+eachNegh-1,i+ioff,j+joff,k+koff) 
                if (addcylfactLoc) then
                   inv_dVr_ip = (rCoord(i+1)-0.25*dx)*(rCoord(i+1)-0.25*dx) - rCoord(i)*abs(rCoord(i))
                   inv_dVr_ip = 2.0/inv_dVr_ip
                   etaright = etaright*inv_dVr_ip
                   graph_value(1) = -0.5*etaright*(rCoord(i+1)-0.25*dx)*theta*dt/dx
                else
                   if (useFD) etaright = 0.5*etaright/del(direction)
                   graph_value(1) = -etaright*theta*dt/delright
                end if
             else
                !! we are on fine cell and looking at coarse block, use regular averaging.
                if (addcylfactLoc) then
                   call myGetFaceValues(etaright,2*direction,addcylfactLoc)
                   inv_dVr_ip = (rCoord(i+1)+0.5*dx)*(rCoord(i+1)+0.5*dx) - rCoord(i)*abs(rCoord(i))
                   inv_dVr_ip = 2.0/inv_dVr_ip
                   etaright = etaright*inv_dVr_ip
                   graph_value(1) = -etaright*(rCoord(i+1)+0.5*dx)*theta*dt/dx
                else
                   call myGetFaceValues(etaright,2*direction,useFD)
                   if (useFD) etaright = etaright/del(direction)
                   graph_value(1) = -etaright*theta*dt/delright
                end if
             end if
             call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value,ierr)
          end do
          if (addcylfactLoc) then
             if (numNegh > 1) etaright = sum(myflux(firstNegh:firstNegh+numNegh-1,i+ioff,j+joff,k+koff))&
                                         /real(numNegh)*inv_dVr_ip
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + &
                theta*dt*rCoord(i)*etaright/dx
          else
             if (numNegh > 1) then
                etaright = sum(myflux(firstNegh:firstNegh+numNegh-1,i+ioff,j+joff,k+koff))
                if (useFD) etaright = etaright/real(numNegh)/del(direction)
             endif
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaright/delright
          end if
          numGraph = numGraph + numNegh                    
       else
          !! STENCILED RELATIONSHIP
          if (addcylfactLoc) then
             call myGetFaceValues(etaright,2*direction,addcylfactLoc)
             inv_dVr_ip = rCoord(i+1)*rCoord(i+1) - rCoord(i)*abs(rCoord(i))
             inv_dVr_ip = 2.0/inv_dVr_ip
             BoxVal(right+compOffset) = BoxVal(right+compOffset) - &
                theta*dt*etaright*rCoord(i+1)*inv_dVr_ip/dx
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + &
                theta*dt*rCoord(i)*etaright*inv_dVr_ip/dx
          else
             call myGetFaceValues(etaright,2*direction,useFD)
             if (useFD) etaright = etaright/del(direction)
             BoxVal(right+compOffset) = BoxVal(right+compOffset) - theta*dt*etaright/del(direction)
             BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaright/del(direction)
          end if
       end if
    end if

  end subroutine addNormTerm


  !! Adds term of the form -d/dm(eta*d/dn), where m,n = x,y, or z, and m /= n
  !! Routine is given the direction of the n gradient, the m-n plane,
  !! and the B-field component in the d/dn gradient.
  !!
  !!   transverse terms are trickier: we always have the
  !!   face values even on boundaries,  but we only add
  !!   certain BoxValues depending on which boundary we are on
  !!
  !!          +-------+-------+-------+
  !!          |       | upper |       |
  !!          |       |       |       |
  !!          | l1|   | l2|r1 | r2|   |
  !!          =---|---+---|---|---|---|
  !!          |   v   |   v   |   v   |
  !!          | left  |       | right |  grad numbering
  !!          | l3|   | l4|r3 | r4|   | 
  !!          =---|---+---|---|---|---|
  !!          |   v   |   v   |   v   |
  !!          |       |       |       |
  !!          |       | lower |       |
  !!          +-------+-------+-------+
  !!
  !!         
  subroutine addTransTerm(graddir,plane,comp)
    implicit none
    integer, intent(IN) :: graddir, plane
    integer, intent(IN) :: comp
 
   real  :: etam, etap
    integer :: center, left, right, lleft, lright, uleft, uright, lower, upper
    integer :: neghleft, neghright, neghlleft, neghlright, neghuleft, neghuright, neghlower, neghupper
    integer :: compOffset, ioff, joff, koff
    integer :: eachNegh, numNegh, ii, firstNegh
    real :: avgFactm, avgFactp, bcFactm, bcFactp, bcFactl, bcFactu
    real :: delm, delp, dell, delu

    compOffset = comp*nentries/gr_hypreNVars

    !! set stencil indices based on plane
    center = iter+compOffset
    select case(plane)
    case (1)  !! ij-plane
       left = iter+1+compOffset   ; right = iter+2+compOffset 
       lower = iter+3+compOffset  ; upper = iter+4+compOffset 
       lleft = iter+5+compOffset  ; lright = iter+6+compOffset
       uleft = iter+7+compOffset  ; uright = iter+8+compOffset
    case (2)  !! ki-plane
    case (3)  !! jk-plane
    end select

    !! The 'negh' indices are the local stencil indices (2-9 in 2D)
    neghleft = left-iter-compOffset+1
    neghright = right-iter-compOffset+1
    neghlower = lower-iter-compOffset+1
    neghupper = upper-iter-compOffset+1
    neghlleft = lleft-iter-compOffset+1
    neghlright = lright-iter-compOffset+1
    neghuleft = uleft-iter-compOffset+1
    neghuright = uright-iter-compOffset+1

    !! With simple averaging, the transverse term contributions will always
    !! have a factor of 1/3 or 1/4 depending on how many derivatives are being averaged.
    !! myflux is set according to the face of the outer d/dm derivative
    avgFactm = 0.25*theta*dt
    avgFactp = 0.25*theta*dt
    bcFactm = 1. ; bcFactp = 1.
    bcFactl = 1. ; bcFactu = 1.
    ioff = 0 ; joff = 0 ; koff = 0
    select case(plane)
    case (1)  !! ij-plane
       if (graddir==IAXIS) then
          if (myNeghLevel(neghlower) /= 0) avgFactm = 1./3.*theta*dt
          if (myNeghLevel(neghupper) /= 0) avgFactp = 1./3.*theta*dt
          myflux = yflux
          joff = 1
          if (myNeghLevel(neghlower) <= 0) call myGetFaceValues(etam,JLO_FACE)
          if (myNeghLevel(neghupper) <= 0) call myGetFaceValues(etap,JHI_FACE)
          if (.not. notLowerJBoundary) bcFactm = 2.  !! effectively applies Neumann BC
          if (.not. notUpperJBoundary) bcFactp = 2.
          if (.not. notLowerIBoundary) bcFactl = 0.  !! effectively applies Neumann BC
          if (.not. notUpperIBoundary) bcFactu = 0.
          dell = mydel(graddir,1,neghleft)
          delu = mydel(graddir,1,neghright)
       endif
       if (graddir==JAXIS) then
          if (myNeghLevel(neghleft) /= 0)  avgFactm = 1./3.*theta*dt
          if (myNeghLevel(neghright) /= 0) avgFactp = 1./3.*theta*dt
          myflux = xflux
          ioff = 1
          if (myNeghLevel(neghleft) <= 0) call myGetFaceValues(etam,ILO_FACE)
          if (myNeghLevel(neghright) <= 0) call myGetFaceValues(etap,IHI_FACE)
          if (.not. notLowerIBoundary) bcFactm = 2.  !! effectively applies Neumann BC
          if (.not. notUpperIBoundary) bcFactp = 2.
          if (.not. notLowerJBoundary) bcFactl = 0.  !! effectively applies Neumann BC
          if (.not. notUpperJBoundary) bcFactu = 0.
          dell = mydel(graddir,1,neghlower)
          delu = mydel(graddir,1,neghupper)
       endif
    case (2)  !! ki-plane
    case (3)  !! jk-plane
    end select

    !! At F/C boundaries, values are stored using the hypre graph object
    !! Graph values must be assigned with care (with the correct ii index)
    !! In 1D, xflux(1,:,:,:) = eta*area
    !!        xflux(2,:,:,:) = eta
    !! In 2D, xflux(1:2,:,:,:) = eta*area
    !!        xflux(3:4,:,:,:) = eta
    !! In 3D, xflux(1:4,:,:,:) = eta*area
    !!        xflux(5:8,:,:,:) = eta
    !! Same for yflux and zflux
    firstNegh = 1   !! hard-coded to use entries with area


    select case(plane)
    case (1)  !! ij-plane
       !! i-1, j, k
       if (notLowerIBoundary) then
          if (graddir==IAXIS) then
             if (myNeghLevel(neghlower) > 0) etam = myflux(firstNegh,i,j,k) 
             if (myNeghLevel(neghupper) > 0) etap = myflux(firstNegh,i+ioff,j+joff,k+koff) 
          elseif (graddir==JAXIS) then
             delm = mydel(graddir,neghleft,neghlleft)
             delp = mydel(graddir,neghleft,neghuleft)
          end if
          if (myNeghLevel(neghleft) /= 0) then 
             !! F/C BOUNDARY
             numNegh = myNumNegh(IAXIS,LEFT_EDGE)
             do eachNegh = firstNegh, firstNegh+numNegh-1 
                ii = nentries + eachNegh-1 + numGraph
                if (myNeghLevel(neghleft) > 0) then
                   !! we are on coarse cell looking at fine neighbors
                   if (graddir==IAXIS) then
                      if (eachNegh==firstNegh) graph_value(1) = bcFactm*avgFactm*etam/dell
                      if (eachNegh==firstNegh+1) graph_value(1) = -bcFactp*avgFactp*etap/dell
                      BoxVal(center) = BoxVal(center) - graph_value(1)
                   elseif (graddir==JAXIS) then   !! includes neighbor-to-neighbor contributions
                      if (eachNegh==firstNegh) then
                         graph_value(1) = -bcFactl*avgFactm*myflux(firstNegh,i,j,k)/delm + &
                                               avgFactm*myflux(firstNegh,i,j,k)/(0.5*dy) + &
                                               avgFactm*myflux(firstNegh+1,i,j,k)/(0.5*dy)
                      elseif (eachNegh==firstNegh+1) then
                         graph_value(1) = bcFactu*avgFactm*myflux(firstNegh+1,i,j,k)/delp - &
                                              avgFactm*myflux(firstNegh+1,i,j,k)/(0.5*dy) - &
                                              avgFactm*myflux(firstNegh,i,j,k)/(0.5*dy)
                      end if
                   end if
                else
                   !! we are on fine cell looking at coarse neighbor (eta already computed)
                   if (graddir==IAXIS) then
                      if (mod(j,2) /= 0) then
                         graph_value(1) = (bcFactm*avgFactm*etam - 2.*avgFactp*etap)/dell
                         BoxVal(center) = BoxVal(center) - (bcFactm*avgFactm*etam - avgFactp*etap)/dell
                      else
                         graph_value(1) = (2.*avgFactm*etam - bcFactp*avgFactp*etap)/dell
                         BoxVal(center) = BoxVal(center) - (avgFactm*etam - bcFactp*avgFactp*etap)/dell
                      end if
                   elseif (graddir==JAXIS) then
                      if (mod(j,2) /= 0) then
                         graph_value(1) = -bcFactl*avgFactm*etam/delm
                      else
                         graph_value(1) = bcFactu*avgFactm*etam/delp
                      end if
                   end if
                end if
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else
             !! STENCILED RELATIONSHIP
             if (graddir==IAXIS) then
                BoxVal(left) = BoxVal(left) + (bcFactm*avgFactm*etam-bcFactp*avgFactp*etap)/dell
                BoxVal(center) = BoxVal(center) - (bcFactm*avgFactm*etam-bcFactp*avgFactp*etap)/dell
             elseif (graddir==JAXIS) then
                BoxVal(left) = BoxVal(left) - bcFactl*avgFactm*etam/delm + bcFactu*avgFactm*etam/delp
             end if
          end if
       end if

       !! i+1, j, k
       if (notUpperIBoundary) then
          if (graddir==IAXIS) then
             if (myNeghLevel(neghlower) > 0) etam = myflux(firstNegh+1,i,j,k) 
             if (myNeghLevel(neghupper) > 0) etap = myflux(firstNegh+1,i+ioff,j+joff,k+koff) 
          elseif (graddir==JAXIS) then
             delm = mydel(graddir,neghright,neghlright)
             delp = mydel(graddir,neghright,neghuright)
          end if
          if (myNeghLevel(neghright) /= 0) then 
             !! F/C BOUNDARY
             numNegh = myNumNegh(IAXIS,RIGHT_EDGE)
             do eachNegh = firstNegh, firstNegh+numNegh-1 
                ii = nentries + eachNegh-1 + numGraph
                if (myNeghLevel(neghright) > 0) then
                   !! we are on coarse cell looking at fine neighbors
                   if (graddir==IAXIS) then
                      if (eachNegh==firstNegh) graph_value(1) = -bcFactm*avgFactm*etam/delu
                      if (eachNegh==firstNegh+1) graph_value(1) = bcFactp*avgFactp*etap/delu
                      BoxVal(center) = BoxVal(center) - graph_value(1)
                   elseif (graddir==JAXIS) then  !! includes neighbor-to-neighbor contributions
                      if (eachNegh==firstNegh) then
                         graph_value(1) = bcFactl*avgFactp*myflux(firstNegh,i+ioff,j+joff,k+koff)/delm - &
                                              avgFactp*myflux(firstNegh,i+ioff,j+joff,k+koff)/(0.5*dy) - &
                                              avgFactp*myflux(firstNegh+1,i+ioff,j+joff,k+koff)/(0.5*dy)
                      elseif (eachNegh==firstNegh+1) then
                         graph_value(1) = -bcFactu*avgFactp*myflux(firstNegh+1,i+ioff,j+joff,k+koff)/delp + &
                                               avgFactp*myflux(firstNegh+1,i+ioff,j+joff,k+koff)/(0.5*dy) + &
                                               avgFactp*myflux(firstNegh,i+ioff,j+joff,k+koff)/(0.5*dy)
                      end if
                   end if
                else
                   !! we are on fine cell looking at coarse neighbor (eta already computed)
                   if (graddir==IAXIS) then
                      if (mod(j,2) /= 0) then
                         graph_value(1) = (-bcFactm*avgFactm*etam + 2.*avgFactp*etap)/delu
                         BoxVal(center) = BoxVal(center) + (bcFactm*avgFactm*etam - avgFactp*etap)/delu
                      else
                         graph_value(1) = (-2.*avgFactm*etam + bcFactp*avgFactp*etap)/delu
                         BoxVal(center) = BoxVal(center) + (avgFactm*etam - bcFactp*avgFactp*etap)/delu
                      end if
                   elseif (graddir==JAXIS) then
                      if (mod(j,2) /= 0) then
                         graph_value(1) = bcFactl*avgFactp*etap/delm
                      else
                         graph_value(1) = -bcFactu*avgFactp*etap/delp
                      end if
                   end if
                end if
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else
             !! STENCILED RELATIONSHIP
             if (graddir==IAXIS) then
                BoxVal(right) = BoxVal(right) + (-bcFactm*avgFactm*etam+bcFactp*avgFactp*etap)/delu
                BoxVal(center) = BoxVal(center) + (bcFactm*avgFactm*etam-bcFactp*avgFactp*etap)/delu
             elseif (graddir==JAXIS) then
                BoxVal(right) = BoxVal(right) + bcFactl*avgFactp*etap/delm - bcFactu*avgFactp*etap/delp
             end if
          end if
       end if

       !! i, j-1, k
       if (notLowerJBoundary) then
          if (graddir==JAXIS) then
             if (myNeghLevel(neghleft) > 0) etam = myflux(firstNegh,i,j,k) 
             if (myNeghLevel(neghright) > 0) etap = myflux(firstNegh,i+ioff,j+joff,k+koff) 
          elseif (graddir==IAXIS) then
             delm = mydel(graddir,neghlower,neghlleft)
             delp = mydel(graddir,neghlower,neghlright)
          end if
          if (myNeghLevel(neghlower) /= 0) then 
             !! F/C BOUNDARY
             numNegh = myNumNegh(JAXIS,LEFT_EDGE)
             do eachNegh = firstNegh, firstNegh+numNegh-1 
                ii = nentries + eachNegh-1 + numGraph
                if (myNeghLevel(neghlower) > 0) then
                   !! we are on coarse cell looking at fine neighbors
                   if (graddir==JAXIS) then
                      if (eachNegh==firstNegh) graph_value(1) = bcFactm*avgFactm*etam/dell
                      if (eachNegh==firstNegh+1) graph_value(1) = -bcFactp*avgFactp*etap/dell
                      BoxVal(center) = BoxVal(center) - graph_value(1)
                   elseif (graddir==IAXIS) then   !! includes neighbor-to-neighbor contributions
                      if (eachNegh==firstNegh) then
                         graph_value(1) = -bcFactl*avgFactm*myflux(firstNegh,i,j,k)/delm + &
                                               avgFactm*myflux(firstNegh,i,j,k)/(0.5*dx) + &
                                               avgFactm*myflux(firstNegh+1,i,j,k)/(0.5*dx)
                      elseif (eachNegh==firstNegh+1) then
                         graph_value(1) = bcFactu*avgFactm*myflux(firstNegh+1,i,j,k)/delp - &
                                              avgFactm*myflux(firstNegh+1,i,j,k)/(0.5*dx) - &
                                              avgFactm*myflux(firstNegh,i,j,k)/(0.5*dx)
                      end if
                   end if
                else
                   !! we are on fine cell looking at coarse neighbor (eta already computed)
                   if (graddir==JAXIS) then
                      if (mod(i,2) /= 0) then
                         graph_value(1) = (bcFactm*avgFactm*etam - 2.*avgFactp*etap)/dell
                         BoxVal(center) = BoxVal(center) - (bcFactm*avgFactm*etam - avgFactp*etap)/dell
                      else
                         graph_value(1) = (2.*avgFactm*etam - bcFactp*avgFactp*etap)/dell
                         BoxVal(center) = BoxVal(center) - (avgFactm*etam - bcFactp*avgFactp*etap)/dell
                      end if
                   elseif (graddir==IAXIS) then
                      if (mod(i,2) /= 0) then
                         graph_value(1) = -bcFactl*avgFactm*etam/delm
                      else
                         graph_value(1) = bcFactu*avgFactm*etam/delp
                      end if
                   end if
                end if
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else
             !! STENCILED RELATIONSHIP
             if (graddir==JAXIS) then
                BoxVal(lower) = BoxVal(lower) + (bcFactm*avgFactm*etam-bcFactp*avgFactp*etap)/dell
                BoxVal(center) = BoxVal(center) - (bcFactm*avgFactm*etam-bcFactp*avgFactp*etap)/dell
             elseif (graddir==IAXIS) then
                BoxVal(lower) = BoxVal(lower) - bcFactl*avgFactm*etam/delm + bcFactu*avgFactm*etam/delp
             end if
          end if
       end if

       !! i, j+1, k
       if (notUpperJBoundary) then
          if (graddir==JAXIS) then
             if (myNeghLevel(neghleft) > 0) etam = myflux(firstNegh+1,i,j,k) 
             if (myNeghLevel(neghright) > 0) etap = myflux(firstNegh+1,i+ioff,j+joff,k+koff) 
          elseif (graddir==IAXIS) then
             delm = mydel(graddir,neghupper,neghuleft)
             delp = mydel(graddir,neghupper,neghuright)
          end if
          if (myNeghLevel(neghupper) /= 0) then 
             !! F/C BOUNDARY
             numNegh = myNumNegh(JAXIS,RIGHT_EDGE)
             do eachNegh = firstNegh, firstNegh+numNegh-1 
                ii = nentries + eachNegh-1 + numGraph
                if (myNeghLevel(neghupper) > 0) then
                   !! we are on coarse cell looking at fine neighbors
                   if (graddir==JAXIS) then
                      if (eachNegh==firstNegh) graph_value(1) = -bcFactm*avgFactm*etam/delu
                      if (eachNegh==firstNegh+1) graph_value(1) = bcFactp*avgFactp*etap/delu
                      BoxVal(center) = BoxVal(center) - graph_value(1)
                   elseif (graddir==IAXIS) then  !! includes neighbor-to-neighbor contributions
                      if (eachNegh==firstNegh) then
                         graph_value(1) = bcFactl*avgFactp*myflux(firstNegh,i+ioff,j+joff,k+koff)/delm - &
                                              avgFactp*myflux(firstNegh,i+ioff,j+joff,k+koff)/(0.5*dx) - &
                                              avgFactp*myflux(firstNegh+1,i+ioff,j+joff,k+koff)/(0.5*dx)
                      elseif (eachNegh==firstNegh+1) then
                         graph_value(1) = -bcFactu*avgFactp*myflux(firstNegh+1,i+ioff,j+joff,k+koff)/delp + &
                                               avgFactp*myflux(firstNegh+1,i+ioff,j+joff,k+koff)/(0.5*dx) + &
                                               avgFactp*myflux(firstNegh,i+ioff,j+joff,k+koff)/(0.5*dx)
                      end if
                   end if
                else
                   !! we are on fine cell looking at coarse neighbor (eta already computed)
                   if (graddir==JAXIS) then
                      if (mod(i,2) /= 0) then
                         graph_value(1) = (-bcFactm*avgFactm*etam + 2.*avgFactp*etap)/delu
                         BoxVal(center) = BoxVal(center) + (bcFactm*avgFactm*etam - avgFactp*etap)/delu
                      else
                         graph_value(1) = (-2.*avgFactm*etam + bcFactp*avgFactp*etap)/delu
                         BoxVal(center) = BoxVal(center) + (avgFactm*etam - bcFactp*avgFactp*etap)/delu
                      end if
                   elseif (graddir==IAXIS) then
                      if (mod(i,2) /= 0) then
                         graph_value(1) = bcFactl*avgFactp*etap/delm
                      else
                         graph_value(1) = -bcFactu*avgFactp*etap/delp
                      end if
                   end if
                end if
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else
             !! STENCILED RELATIONSHIP
             if (graddir==JAXIS) then
                BoxVal(upper) = BoxVal(upper) + (-bcFactm*avgFactm*etam+bcFactp*avgFactp*etap)/delu
                BoxVal(center) = BoxVal(center) + (bcFactm*avgFactm*etam-bcFactp*avgFactp*etap)/delu
             elseif (graddir==IAXIS) then
                BoxVal(upper) = BoxVal(upper) + bcFactl*avgFactp*etap/delm - bcFactu*avgFactp*etap/delp
             end if
          end if
       end if

       !! i-1, j-1, k
       if (notLowerIBoundary .and. notLowerJBoundary) then
          if ((graddir==IAXIS .and. myNeghLevel(neghlower) > 0) .or. &
              (graddir==JAXIS .and. myNeghLevel(neghleft) > 0)) then
             etam = myflux(firstNegh,i,j,k) 
          end if
          numNegh = 0
          if (myNeghLevel(neghlleft) > 0) numNegh = NDIM-1
          if (myNeghLevel(neghlleft) < 0 .and. mod(i,2) /= 0 .and. mod(j,2) /= 0) numNegh = 1
          if (numNegh > 0) then
             !! F/C BOUNDARY
             do eachNegh = 1, numNegh
                ii = nentries+eachNegh-1+numGraph 
                if (graddir==IAXIS) graph_value(1) = avgFactm*etam/mydel(graddir,neghlower,neghlleft)
                if (graddir==JAXIS) graph_value(1) = avgFactm*etam/mydel(graddir,neghleft,neghlleft)
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else if (myNeghLevel(neghlleft) == 0) then
             !! STENCILED RELATIONSHIP
             if (graddir==IAXIS) BoxVal(lleft) = BoxVal(lleft) + avgFactm*etam/mydel(graddir,neghlower,neghlleft)
             if (graddir==JAXIS) BoxVal(lleft) = BoxVal(lleft) + avgFactm*etam/mydel(JAXIS,neghleft,neghlleft)
          end if
       end if

       !! i+1, j-1, k
       if (notUpperIBoundary .and. notLowerJBoundary) then
          if (graddir==IAXIS .and. myNeghLevel(neghlower) > 0) then
             etam = myflux(firstNegh+1,i,j,k) 
          end if
          if (graddir==JAXIS .and. myNeghLevel(neghright) > 0) then
             etap = myflux(firstNegh,i+ioff,j+joff,k+koff) 
          end if
	  numNegh = 0
          if (myNeghLevel(neghlright) > 0) numNegh = NDIM-1
          if (myNeghLevel(neghlright) < 0 .and. mod(i,2) == 0 .and. mod(j,2) /= 0) numNegh = 1
          if (numNegh > 0) then
             !! F/C BOUNDARY
             do eachNegh = 1, numNegh
                ii = nentries+eachNegh-1+numGraph 
                if (graddir==IAXIS) graph_value(1) = -avgFactm*etam/mydel(graddir,neghlower,neghlright)
                if (graddir==JAXIS) graph_value(1) = -avgFactp*etap/mydel(graddir,neghright,neghlright)
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else if (myNeghLevel(neghlright) == 0) then
             !! STENCILED RELATIONSHIP
             if (graddir==IAXIS) BoxVal(lright) = BoxVal(lright) - avgFactm*etam/mydel(graddir,neghlower,neghlright)
             if (graddir==JAXIS) BoxVal(lright) = BoxVal(lright) - avgFactp*etap/mydel(graddir,neghright,neghlright)
          end if
       end if

       !! i-1, j+1, k
       if (notLowerIBoundary .and. notUpperJBoundary) then
          if (graddir==IAXIS .and. myNeghLevel(neghupper) > 0) then
             etap = myflux(firstNegh,i+ioff,j+joff,k+koff) 
          end if
          if (graddir==JAXIS .and. myNeghLevel(neghleft) > 0) then
             etam = myflux(firstNegh+1,i,j,k) 
          end if
          numNegh = 0
          if (myNeghLevel(neghuleft) > 0) numNegh = NDIM-1
          if (myNeghLevel(neghuleft) < 0 .and. mod(i,2) /= 0 .and. mod(j,2) == 0) numNegh = 1
          if (numNegh > 0) then
             !! F/C BOUNDARY
             do eachNegh = 1, numNegh
                ii = nentries+eachNegh-1+numGraph 
                if (graddir==IAXIS) graph_value(1) = -avgFactp*etap/mydel(graddir,neghupper,neghuleft)
                if (graddir==JAXIS) graph_value(1) = -avgFactm*etam/mydel(graddir,neghleft,neghuleft)
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else if (myNeghLevel(neghuleft) == 0) then
             !! STENCILED RELATIONSHIP
             if (graddir==IAXIS) BoxVal(uleft) = BoxVal(uleft) - avgFactp*etap/mydel(graddir,neghupper,neghuleft)
             if (graddir==JAXIS) BoxVal(uleft) = BoxVal(uleft) - avgFactm*etam/mydel(graddir,neghleft,neghuleft)
          end if
       end if

       !! i+1, j+1, k
       if (notUpperIBoundary .and. notUpperJBoundary) then
          if ((graddir==IAXIS .and. myNeghLevel(neghupper) > 0) .or. &
              (graddir==JAXIS .and. myNeghLevel(neghright) > 0)) then
             etap = myflux(firstNegh+1,i+ioff,j+joff,k+koff) 
          end if
          numNegh = 0
          if (myNeghLevel(neghuright) > 0) numNegh = NDIM-1
          if (myNeghLevel(neghuright) < 0 .and. mod(i,2) == 0 .and. mod(j,2) == 0) numNegh = 1
          if (numNegh > 0) then
             !! F/C BOUNDARY
             do eachNegh = 1, numNegh
                ii = nentries+eachNegh-1+numGraph 
                if (graddir==IAXIS) graph_value(1) = avgFactp*etap/mydel(graddir,neghupper,neghuright)
                if (graddir==JAXIS) graph_value(1) = avgFactp*etap/mydel(graddir,neghright,neghuright)
                call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value, ierr)
             end do
             numGraph = numGraph + numNegh
          else if (myNeghLevel(neghuright) == 0) then
             !! STENCILED RELATIONSHIP
             if (graddir==IAXIS) BoxVal(uright) = BoxVal(uright) + avgFactp*etap/mydel(graddir,neghupper,neghuright)
             if (graddir==JAXIS) BoxVal(uright) = BoxVal(uright) + avgFactp*etap/mydel(graddir,neghright,neghuright)
          end if
       end if

    case (2)  !! ki-plane
    case (3)  !! jk-plane
    end select

  end subroutine addTransTerm

end subroutine gr_hypreCreateMatrix1BlkMag
