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
!!        dBx/dt = +d/dy(isores*dBx/dy) + d/dz(isores*dBx/dz) 
!!                 -d/dy(isores*dBy/dx) - d/dz(isores*dBz/dx)
!!
!!      Anisotropic equation is only implemented for explicit solver, or for
!!      implicit solver with UG (not AMR). 
!! 
!!      This AMR implementation only works for diffusion of MAGZ in 1D or 2D.
!!      MAGX and MAGY should be zero.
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
                               gr_hypreNVars, gr_hypreResistivityForm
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
  real, intent(IN), dimension(7,MDIM) :: negh_del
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
  real, allocatable :: BoxVal(:)
  integer :: eqn, entBegin, entEnd
  real :: dx, dy, dz
  logical :: notLowerIBoundary, notUpperIBoundary
  logical :: notLowerJBoundary, notUpperJBoundary
  logical :: notLowerKBoundary, notUpperKBoundary

  integer :: cvarPARRES, cvarPERPRES
  logical :: cylgeo
  real, allocatable, dimension(:) :: rCoord

  !! For AMR
  real, dimension(7,MDIM) :: mynegh_del
  integer :: myNeghLevel(nentries)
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


!   allocate(myflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
  allocate(myflux(size(xflux,DIM=1),size(xflux,DIM=2),size(xflux,DIM=3),size(xflux,DIM=4)))

  
  allocate(BoxVal(nentries*product(datasize(1:NDIM))))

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
#if (0)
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
#endif
#if NDIM > 1
           if (notLowerJBoundary .and. j == blkLimits(LOW,JAXIS) .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,1+K3D))&
               myNeghLevel(4) = -1
           if (notLowerJBoundary .and. j == blkLimits(LOW,JAXIS) .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,1+K3D))&
               myNeghLevel(4) = 1
           if (notUpperJBoundary .and. j == blkLimits(HIGH,JAXIS) .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,1+K3D))&
               myNeghLevel(5) = -1
           if (notUpperJBoundary .and. j == blkLimits(HIGH,JAXIS) .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,1+K3D))&
               myNeghLevel(5) = 1
#endif

              !! Current cell dimensions
              dx = del(IAXIS)
              dy = del(JAXIS)
              dz = del(KAXIS)

              numGraph = 0

              !! Set box values depending on var (the component of the
              !! magnetic diffusion equation to be added to the matrix)
              !! eqn is the LHS of the current part of the equation:
              !! 0, 1, 2 --> Bx, By, Bz in full anisotropic implementation, but
              !! for now 0 corresponds to Bz.
              select case (eqn)
              case (0) !! dBz/dt = d/dx(eta*dBz/dx@) + d/dy(eta*dBz/dy)
                       !!         -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
                 if (cylgeo) then
                    call addNormTerm(iter+1,iter+2,mydel(IAXIS,1,2),mydel(IAXIS,1,3),0,&
                       notLowerIBoundary,notUpperIBoundary,cylgeo)
                 else
                    call addNormTerm(iter+1,iter+2,mydel(IAXIS,1,2),mydel(IAXIS,1,3),0,&
                       notLowerIBoundary,notUpperIBoundary)
                 end if
#if NDIM > 1
                 call addNormTerm(iter+3,iter+4,mydel(JAXIS,1,4),mydel(JAXIS,1,5),0,&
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

  deallocate(BoxVal)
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
    logical :: withoutAreaLoc
    real :: faceFactor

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
          myeta = 0.5*(solnVec(cvarPARRES,i-1,j,k) + solnVec(cvarPARRES,i,j,k))*faceFactor
       else
          myeta = 0.5*(solnVec(cvarPERPRES,i-1,j,k) + solnVec(cvarPERPRES,i,j,k))*faceFactor
       end if

    case (IHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          myeta = 0.5*(solnVec(cvarPARRES,i,j,k) + solnVec(cvarPARRES,i+1,j,k))*faceFactor
       else
          myeta = 0.5*(solnVec(cvarPERPRES,i,j,k) + solnVec(cvarPERPRES,i+1,j,k))*faceFactor
       end if

    case (JLO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          myeta = 0.5*(solnVec(cvarPARRES,i,j-1,k) + solnVec(cvarPARRES,i,j,k))*faceFactor
       else
          myeta = 0.5*(solnVec(cvarPERPRES,i,j-1,k) + solnVec(cvarPERPRES,i,j,k))*faceFactor
       end if

    case (JHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          myeta = 0.5*(solnVec(cvarPARRES,i,j+1,k) + solnVec(cvarPARRES,i,j,k))*faceFactor
       else
          myeta = 0.5*(solnVec(cvarPERPRES,i,j,k) + solnVec(cvarPERPRES,i,j+1,k))*faceFactor
       end if

    case (KLO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          myeta = 0.5*(solnVec(cvarPARRES,i,j,k-1) + solnVec(cvarPARRES,i,j,k))*faceFactor
       else
          myeta = 0.5*(solnVec(cvarPERPRES,i,j,k-1) + solnVec(cvarPERPRES,i,j,k))*faceFactor
       end if

    case (KHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          myeta = 0.5*(solnVec(cvarPARRES,i,j,k+1) + solnVec(cvarPARRES,i,j,k))*faceFactor
       else
          myeta = 0.5*(solnVec(cvarPERPRES,i,j,k) + solnVec(cvarPERPRES,i,j,k+1))*faceFactor
       end if
    end select

  end subroutine myGetFaceValues



  !! Adds term of the form d/dm(eta*d/dm), where m = x,y, or z
  !! Routine is given eta on left-m and right-m face, and dm
  subroutine addNormTerm(left,right,delleft,delright,comp,notLeftBoundary,notRightboundary,addcylfact)
    implicit none
    integer, intent(IN) :: left, right
    real, intent(IN) :: delleft, delright
    integer, intent(IN) :: comp
    logical, intent(IN) :: notLeftBoundary, notRightBoundary
    logical, intent(IN), optional :: addcylfact
    real :: etaleft, etaright, etaCenter
    integer :: compOffset
    logical :: addcylfactLoc
    real :: inv_dVr_im, inv_dVr_ip
    integer :: neghleft, neghright, eachNegh, numNegh, ii, firstNegh
    integer :: direction, ioff, joff, koff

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
    firstNegh = 1  !! use eta's with areas at F/C boundaries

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
                graph_value(1) = -theta*dt*etaleft/delleft
             else
                !! we are on fine cell and looking at coarse block, use regular averaging.
                call myGetFaceValues(etaleft,2*direction-1)
                graph_value(1) = -theta*dt*etaleft/delleft
             end if
             call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value,ierr)
          end do
          if (numNegh > 1) etaleft = sum(myflux(firstNegh:firstNegh+numNegh-1,i,j,k))
          BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaleft/delleft
          numGraph = numGraph + numNegh                    
       else
          !! STENCILED RELATIONSHIP
          !! In cylindrical, dBz/dx --> 1/r*d(r*Bphi)/dr = d(2*r*Bphi)/d(r**2)
          !! etaleft is always non-zero, so we need to check if we're next to the
          !! lower-r boundary before we use that term, whereas etaright should 
          !! only be zero when next to the upper-r boundary
          call myGetFaceValues(etaleft,2*direction-1)
          BoxVal(left+compOffset) = BoxVal(left+compOffset) - theta*dt*etaleft/del(direction)
          BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaleft/del(direction)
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
                graph_value(1) = -theta*dt*etaright/delright
             else
                !! we are on fine cell and looking at coarse block, use regular averaging.
                call myGetFaceValues(etaright,2*direction)
                graph_value(1) = -theta*dt*etaright/delright
             end if
             call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), eqn, 1, ii, graph_value,ierr)
          end do
          if (numNegh > 1) etaright = sum(myflux(firstNegh:firstNegh+numNegh-1,i+ioff,j+joff,k+koff))
          BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaright/delright
          numGraph = numGraph + numNegh                    
       else
          !! STENCILED RELATIONSHIP
          call myGetFaceValues(etaright,2*direction)
          BoxVal(right+compOffset) = BoxVal(right+compOffset) - theta*dt*etaright/del(direction)
          BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + theta*dt*etaright/del(direction)
       end if
    end if

    !! source terms for cylindrical geometry
    if (addcylfactLoc) then
       if (gr_hypreResistivityForm == PARALLEL) then
         etaLeft   = solnVec(cvarPARRES,i-1,j,k)
         etaCenter = solnVec(cvarPARRES,i  ,j,k)
         etaRight  = solnVec(cvarPARRES,i+1,j,k)
       else
         etaLeft   = solnVec(cvarPERPRES,i-1,j,k)
         etaCenter = solnVec(cvarPERPRES,i  ,j,k)
         etaRight  = solnVec(cvarPERPRES,i+1,j,k)
       end if
       BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + &
          theta*dt*(etaCenter*2.*PI*del(JAXIS)*del(IAXIS)/rCoord(i) - &
                   (etaRight-etaLeft)*PI*del(JAXIS))
    endif

  end subroutine addNormTerm


  !! Adds term of the form -d/dm(eta*d/dn), where m,n = x,y, or z, and m /= n
  !! Routine is given eta on left-m and right-m face, the direction of the n
  !! gradient, the m-n plane, dn, and boundary info for m and n directions, respectively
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
  subroutine addTransTerm(graddir,plane,etaleft,etaright,delta,comp,&
                          notleftbnd,notrightbnd,notlowbnd,notupbnd,addcylfact)
    implicit none
    integer, intent(IN) :: graddir, plane
    real, intent(IN) :: etaleft, etaright, delta
    logical, intent(IN) :: notleftbnd, notrightbnd, notlowbnd, notupbnd
    integer, intent(IN) :: comp
    logical, intent(IN), optional :: addcylfact
    integer :: left, right, lleft, lright, uleft, uright, lower, upper
    real :: lgrad1, lgrad2, lgrad3, lgrad4
    real :: rgrad1, rgrad2, rgrad3, rgrad4
    integer :: compOffset
    integer :: flip  !! used to flip index of slope-limiter factor because the slfactor
                     !! function sometimes has  a different numbering than lgrad and rgrad
    logical :: addcylfactLoc, onLowerRBoundary
    real :: gfact   !! geometric multiplicative factor

    compOffset = comp*nentries/gr_hypreNVars

    if (present(addcylfact)) then
       addcylfactLoc = addcylfact
       onLowerRBoundary = .not. notlowbnd
    else
       addcylfactLoc = .false.
       onLowerRboundary = .false.
    end if

    !! Need special treatment at lower-i boundary for cylindrical
    if (onLowerRBoundary) then
       gfact = 2.
    else
       gfact = 1.
    end if

    lgrad1 = 0. ; lgrad2 = 0. ; lgrad3 = 0. ; lgrad4 = 0.
    rgrad1 = 0. ; rgrad2 = 0. ; rgrad3 = 0. ; rgrad4 = 0.

    !! set stencil indices: 'lower' and 'upper' always correspond
    !! to the cells normal to center cell in direction of the gradients
    select case(plane)
    case (1)  !! ij-plane
       if (graddir == IAXIS) then
          left = iter+3+compOffset    ; right = iter+4+compOffset 
          lower = iter+1+compOffset   ; upper = iter+2+compOffset 
          lright = iter+7+compOffset  ; uleft = iter+6+compOffset 
          flip = 1
       elseif (graddir == JAXIS) then
          left = iter+1+compOffset   ; right = iter+2+compOffset 
          lower = iter+3+compOffset  ; upper = iter+4+compOffset 
          lright = iter+6+compOffset ; uleft = iter+7+compOffset 
          flip = 0
       end if
       lleft = iter+5+compOffset   ; uright = iter+8+compOffset 
    case (2)  !! ki-plane
       if (graddir == KAXIS) then
          left = iter+1+compOffset    ; right = iter+2+compOffset 
          lower = iter+9+compOffset   ; upper = iter+10+compOffset 
       elseif (graddir == IAXIS) then
          left = iter+9+compOffset    ; right = iter+10+compOffset 
          lower = iter+1+compOffset   ; upper = iter+2+compOffset 
       end if
       lleft = iter+11+compOffset   ; lright = iter+12+compOffset 
       uleft = iter+13+compOffset   ; uright = iter+14+compOffset 
    case (3)  !! jk-plane
       if (graddir == JAXIS) then
          left = iter+9+compOffset    ; right = iter+10+compOffset 
          lower = iter+3+compOffset   ; upper = iter+4+compOffset 
       elseif (graddir == KAXIS) then
          left = iter+3+compOffset    ; right = iter+4+compOffset 
          lower = iter+9+compOffset   ; upper = iter+10+compOffset 
       end if
       lleft = iter+15+compOffset   ; lright = iter+16+compOffset 
       uleft = iter+17+compOffset   ; uright = iter+18+compOffset 
    end select

    if (notupbnd) lgrad2 = 0.25*theta*dt*etaleft/delta
    if (notlowbnd .or. onLowerRBoundary) lgrad4 = 0.25*theta*dt*gfact*etaleft/delta
    lgrad1 = lgrad2
    lgrad3 = lgrad4

    if (notupbnd) rgrad1 = 0.25*theta*dt*etaright/delta
    if (notlowbnd .or. onLowerRBoundary) rgrad3 = 0.25*theta*dt*gfact*etaright/delta
    rgrad2 = rgrad1
    rgrad4 = rgrad3

    if (notleftbnd)  BoxVal(left) = BoxVal(left) + lgrad1 - lgrad3
    if (notrightbnd) BoxVal(right) = BoxVal(right) - rgrad2 + rgrad4
    if (notlowbnd) BoxVal(lower) = BoxVal(lower) + lgrad4 - rgrad3
    if (notupbnd) BoxVal(upper) = BoxVal(upper) - lgrad2 + rgrad1

    if (notleftbnd  .and. notlowbnd) BoxVal(lleft) = BoxVal(lleft) + lgrad3
    if (notrightbnd .and. notlowbnd) BoxVal(lright) = BoxVal(lright) - rgrad4
    if (notleftbnd  .and. notupbnd)  BoxVal(uleft) = BoxVal(uleft) - lgrad1
    if (notrightbnd .and. notupbnd)  BoxVal(uright) = BoxVal(uright) + rgrad2

    BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + lgrad2 - lgrad4 - rgrad1 + rgrad3

    !! The next several lines effectively apply the remaining part of the default BC
    if (.not. notleftbnd) then
       if (notupbnd) BoxVal(upper) = BoxVal(upper) - lgrad1
       if (notlowbnd) BoxVal(lower) = BoxVal(lower) + lgrad3
       BoxVal(iter+compOffset) = BoxVal(iter+compOffset) + lgrad1 - lgrad3
    end if
    if (.not. notrightbnd) then
       if (notupbnd) BoxVal(upper) = BoxVal(upper) + rgrad2
       if (notlowbnd) BoxVal(lower) = BoxVal(lower) - rgrad4
       BoxVal(iter+compOffset) = BoxVal(iter+compOffset) - rgrad2 + rgrad4
    end if

    !! Add geometric source factors (Bphi/r) for CYLINDRICAL geometry
    if (addcylfactLoc) then
       if (notleftbnd) BoxVal(left) = BoxVal(left) - theta*dt*etaleft*0.5/rCoord(i)
       if (notrightbnd) BoxVal(right) = BoxVal(right) + theta*dt*etaright*0.5/rCoord(i)
       BoxVal(iter+compOffset) = BoxVal(iter+CompOffset) - theta*dt*(etaleft-etaright)*0.5/rCoord(i)
       if (.not. notleftbnd) BoxVal(iter+compOffset) = BoxVal(iter+CompOffset) - theta*dt*etaleft*0.5/rCoord(i)
       if (.not. notrightbnd) BoxVal(iter+compOffset) = BoxVal(iter+CompOffset) + theta*dt*etaright*0.5/rCoord(i)
    end if

  end subroutine addTransTerm


end subroutine gr_hypreCreateMatrix1BlkMag
