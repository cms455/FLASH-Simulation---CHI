!!****if* source/Grid/GridSolvers/HYPRE/UG/gr_hypreCreateMatrixMag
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
                               gr_hypreNVars, gr_hypreResistivityForm, &
                               gr_hypreMagHarmonicAvg
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, &
    Grid_getBlkCornerID, Grid_getCellCoords, Grid_getBlkData, Grid_getDeltas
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
  integer, parameter ::  mypart = 0  !! HYPRE part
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
     theta = alpha - 1.0   !! alpha should be 0 in this case, making theta = -1
     dirichlet_multiplier = 0.0     
  end if
  
  nentries = (2*NDIM**2 + 1)*gr_hypreNVars
  !nentries = 5

  allocate(stencil_indices(1:nentries))
  do i = 1, nentries
     stencil_indices(i) = i-1
  enddo
  
  do lb = 1, blockCount 
     
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
     call Grid_getBlkPtr(blockID, solnVec)
     call Grid_getDeltas(blockID, del)
     call Grid_getBlkBC (blockID, faces)

     dx = del(IAXIS)
     dy = del(JAXIS)
     dz = del(KAXIS)
     if (NDIM==1) dy = 1.    ! prevents divide by zero
     if (NDIM==2) dz = 1.    ! prevents divide by zero

     ! Note that facevariables are only defined for multidimensional MHD
#if NFACE_VARS > 0
     call Grid_getBlkPtr(blockID, Bfcx, FACEX)
     call Grid_getBlkPtr(blockID, Bfcy, FACEY)
     if (NDIM == 3) call Grid_getBlkPtr(blockID, Bfcz, FACEZ)
#endif

     datasize(1:MDIM)   = blkLimits(HIGH,1:MDIM)   - blkLimits(LOW,1:MDIM)  +1 
     datasizeGC(1:MDIM) = blkLimitsGC(HIGH,1:MDIM) - blkLimitsGC(LOW,1:MDIM)+1

     
     allocate(BoxVal(nentries*product(datasize(1:NDIM)))) !nentries * total number of grid cells per block 
!!$print*,product((/1,2,3/)),datasize(1:NDIM)
!!$print*,nentries,product(datasize(1:NDIM)),nentries*product(datasize(1:NDIM));stop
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


     !! In cylindrical geometry, we also need the r-coordinate to add a
     !! geometrical source term for derivatives of the form 1/r*d(r*Bphi)/dr
     !! Terms that need to be altered are marked with @ symbol
     if (cylgeo) then
        allocate(rCoord(blkLimitsGC(HIGH,IAXIS)))
        call Grid_getCellCoords(IAXIS,blockID, CENTER,.true.,rCoord, blkLimitsGC(HIGH,IAXIS))
     end if   

     
     !! ii mappings  (ii+9 through ii+18 for 3D only)
     !! These mappings are initialized as offsets in gr_hypreSetupGrid()
     !! ii --> i,j,k         ii+1 --> i-1,j,k     ii+2 --> i+1,j,k
     !! ii+3 --> i,j-1,k     ii+4 --> i,j+1,k     ii+5 --> i-1,j-1,k
     !! ii+6 --> i+1,j-1,k   ii+7 --> i-1,j+1,k   ii+8 --> i+1,j+1,k
     !!
     !! ii+9 --> i,j,k-1      ii+10 --> i,j,k+1
     !! ii+11 --> i-1,j,k-1   ii+12 --> i-1,j,k+1   ii+13 --> i+1,j,k-1   ii+14 --> i+1,j,k+1
     !! ii+15 --> i,j-1,k-1   ii+16 --> i,j+1,k-1   ii+17 --> i,j-1,k+1   ii+18 --> i,j+1,k+1

     !! define offsets according to above ii mappings (used in slope limiter function)
     !! note that these offsets use the FLASH i,j,k convention, not HYPRE's
     offsets(:,:) = 0
     offsets(2,1) = -1
     offsets(3,1) = +1
#if NDIM > 1
     offsets(4,2) = -1
     offsets(5,2) = +1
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

     !! We construct the matrix A (of AX=b) here, without taking into
     !! account those values in domain GC regions. For example, BoxVal at
     !! ii = blkLimits(LOW,IAXIS) or blkLimits(HIGH, IAXIS) when on a domain
     !! boundary does not include resimh or resiph in this do-loop (for "normal"
     !! terms, "transverse" terms can be non-zero on domain boundaries).
     !! This is effectively a homogeneous Neumann condition (all derivatives
     !! across domain boundaries are zero). Any other BC requires a call to
     !! gr_hypreApplyBcToFaceMag to modify cells on the boundaries.

     !! We loop over all 3 equations in this order:
     !!  dBx/dt, dBy/dt, dBz/dt

     do eqn = 0, gr_hypreNVars - 1

     ii = 1
     BoxVal = 0.0

     do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
        do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
           do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      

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


              call zeroValues(ILO_FACE)
              call zeroValues(IHI_FACE)
#if NDIM > 1
              call zeroValues(JLO_FACE)
              call zeroValues(JHI_FACE)
#if NDIM > 2
              call zeroValues(KLO_FACE)
              call zeroValues(KHI_FACE)
#endif
#endif


              !! Set box values depending on var (the component of the
              !! magnetic diffusion equation to be added to the matrix)
              !! eqn is the LHS of the current part of the equation:
              !! 0, 1, 2 --> Bx, By, Bz
              select case (eqn)

              case (0) !! dBx/dt = d/dy(eta*dBx/dy) + d/dz(eta*dBx/dz)
                       !!         -d/dy(eta*dBy/dx) - d/dz(eta*dBz/dx)
                       !!         +d/dy(anires*bz*bz*dBx/dy) + d/dz(anires*by*by*dBx/dz)  !! like the
                       !!         -d/dy(anires*bz*bz*dBy/dx) - d/dz(anires*by*by*dBz/dx)  !! iso terms
#if NDIM > 1
                 if (notLowerJBoundary) call myGetFaceValues(JLO_FACE)
                 if (notUpperJBoundary) call myGetFaceValues(JHI_FACE)
                 resjmh = isoresjmh + aniresjmh*bzjmh*bzjmh
                 resjph = isoresjph + aniresjph*bzjph*bzjph
                 call addNormTerm(ii+3,ii+4,resjmh,resjph,dy,0)
#if NDIM > 2
                 if (notLowerKBoundary) call myGetFaceValues(KLO_FACE)
                 if (notUpperKBoundary) call myGetFaceValues(KHI_FACE)
                 reskmh = isoreskmh + anireskmh*bykmh*bykmh
                 reskph = isoreskph + anireskph*bykph*bykph
                 call addNormTerm(ii+9,ii+10,reskmh,reskph,dz,0)
#endif
#endif
#if NDIM > 1
                 call myGetFaceValues(JLO_FACE)
                 call myGetFaceValues(JHI_FACE)
                 resjmh = isoresjmh + aniresjmh*bzjmh*bzjmh
                 resjph = isoresjph + aniresjph*bzjph*bzjph
                 call addTransTerm(IAXIS, 1, resjmh, resjph, dx, 1, &
                    notLowerJBoundary,notUpperJBoundary,notLowerIBoundary,notUpperIBoundary)
#if NDIM > 2
                 call myGetFaceValues(KLO_FACE)
                 call myGetFaceValues(KHI_FACE)
                 reskmh = isoreskmh + anireskmh*bykmh*bykmh
                 reskph = isoreskph + anireskph*bykph*bykph
                 call addTransTerm(IAXIS, 2, reskmh, reskph, dx, 2, &
                    notLowerKBoundary,notUpperKBoundary,notLowerIBoundary,notUpperIBoundary)
#endif
#endif

              case (1) !! dBy/dt = d/dz(eta*dBy/dz) + d/dx(eta*dBy/dx)
                       !!         -d/dz(eta*dBz/dy) - d/dx(eta*dBx/dy)
                       !!         +d/dz(anires*bx*bx*dBy/dz) + d/dx(anires*bz*bz*dBy/dx)  !! like the
                       !!         -d/dz(anires*bx*bx*dBz/dy) - d/dx(anires*bz*bz*dBx/dy)  !! iso terms
                 if (notLowerIBoundary) call myGetFaceValues(ILO_FACE)
                 if (notUpperIBoundary) call myGetFaceValues(IHI_FACE)
                 resimh = isoresimh + aniresimh*bzimh*bzimh
                 resiph = isoresiph + aniresiph*bziph*bziph
                 call addNormTerm(ii+1,ii+2,resimh,resiph,dx,1)
#if NDIM > 2
                 if (notLowerKBoundary) call myGetFaceValues(KLO_FACE)
                 if (notUpperKBoundary) call myGetFaceValues(KHI_FACE)
                 reskmh = isoreskmh + anireskmh*bxkmh*bxkmh
                 reskph = isoreskph + anireskph*bxkph*bxkph
                 call addNormTerm(ii+9,ii+10,reskmh,reskph,dz,1)

                 call myGetFaceValues(KLO_FACE)
                 call myGetFaceValues(KHI_FACE)
                 reskmh = isoreskmh + anireskmh*bxkmh*bxkmh
                 reskph = isoreskph + anireskph*bxkph*bxkph
                 call addTransTerm(JAXIS, 3, reskmh, reskph, dy, 2, &
                    notLowerKBoundary,notUpperKBoundary,notLowerJBoundary,notUpperJBoundary)
#endif
#if NDIM > 1
                 call myGetFaceValues(ILO_FACE)
                 call myGetFaceValues(IHI_FACE)
                 resimh = isoresimh + aniresimh*bzimh*bzimh
                 resiph = isoresiph + aniresiph*bziph*bziph
                 call addTransTerm(JAXIS, 1, resimh, resiph, dy, 0, &
                    notLowerIBoundary,notUpperIBoundary,notLowerJBoundary,notUpperJBoundary)
#endif

              case (2) !! dBz/dt = d/dx(eta*dBz/dx@) + d/dy(eta*dBz/dy)
                       !!         -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
                       !!         +d/dx(anires*by*by*dBz/dx@) + d/dy(anires*bx*bx*dBz/dy)
                       !!         -d/dx(anires*by*by*dBx/dz) - d/dy(anires*bx*bx*dBy/dz)
                 !! Always get the lower face value in cylindrical
                 if (cylgeo) then
                    call myGetFaceValues(ILO_FACE,cylgeo)
                 else
                    if (notLowerIBoundary) call myGetFaceValues(ILO_FACE)
                 end if
                 if (notUpperIBoundary) call myGetFaceValues(IHI_FACE,cylgeo)
                 resimh = isoresimh + aniresimh*byimh*byimh
                 resiph = isoresiph + aniresiph*byiph*byiph
                 if (cylgeo) then
                    call addNormTerm(ii+1,ii+2,resimh,resiph,dx,2,cylgeo,notLowerIBoundary)
                 else
                    call addNormTerm(ii+1,ii+2,resimh,resiph,dx,2)
                 endif
#if NDIM > 1
                 if (notLowerJBoundary) call myGetFaceValues(JLO_FACE,cylgeo)
                 if (notUpperJBoundary) call myGetFaceValues(JHI_FACE,cylgeo)
                 resjmh = isoresjmh + aniresjmh*bxjmh*bxjmh
                 resjph = isoresjph + aniresjph*bxjph*bxjph
                 call addNormTerm(ii+3,ii+4,resjmh,resjph,dy,2,cylgeo)
#if NDIM > 2
                 call myGetFaceValues(ILO_FACE,cylgeo)
                 call myGetFaceValues(IHI_FACE,cylgeo)
                 resimh = isoresimh + aniresimh*byimh*byimh
                 resiph = isoresiph + aniresiph*byiph*byiph
                 call addTransTerm(KAXIS, 2, resimh, resiph, dz, 0, &
                    notLowerIBoundary,notUpperIBoundary,notLowerKBoundary,notUpperKBoundary)

                 call myGetFaceValues(JLO_FACE)
                 call myGetFaceValues(JHI_FACE)
                 resjmh = isoresjmh + aniresjmh*bxjmh*bxjmh
                 resjph = isoresjph + aniresjph*bxjph*bxjph
                 call addTransTerm(KAXIS, 3, resjmh, resjph, dz, 1, &
                    notLowerJBoundary,notUpperJBoundary,notLowerKBoundary,notUpperKBoundary)
#endif
#endif
              end select


              !! These terms only appear for the anisotropic case, and
              !! are different than simply altering the isotropic terms
              if (gr_hypreResistivityForm == FULLANISO) then
                 !! to be safe, reset face values to zero
                 call zeroValues(ILO_FACE)
                 call zeroValues(IHI_FACE)
#if NDIM > 1
                 call zeroValues(JLO_FACE)
                 call zeroValues(JHI_FACE)
#if NDIM > 2
                 call zeroValues(KLO_FACE)
                 call zeroValues(KHI_FACE)
#endif
#endif
                 select case (eqn)
                 case (0)  !! dBx/dt = -d/dy(anires*bz*bx*dBz/dy) - d/dz(anires*by*bx*dBy/dz)
                           !!          +d/dy(anires*bz*by*dBz/dx@) + d/dz(anires*by*bz*dBy/dx)
                           !!          -d/dy(anires*bz*by*dBx/dz) - d/dz(anires*by*bz*dBx/dy)
                           !!          +d/dy(anires*bz*bx*dBy/dz) + d/dz(anires*by*bx*dBz/dy)
#if NDIM > 1
                    !! -d/dy(anires*bz*bx*dBz/dy)
                    if (notLowerJBoundary) call myGetFaceValues(JLO_FACE)
                    if (notUpperJBoundary) call myGetFaceValues(JHI_FACE)
                    resjmh = -aniresjmh*bzjmh*bxjmh
                    resjph = -aniresjph*bzjph*bxjph
                    call addNormTerm(ii+3,ii+4,resjmh,resjph,dy,2)

                    !! +d/dy(anires*bz*by*dBz/dx@)
                    call myGetFaceValues(JLO_FACE)
                    call myGetFaceValues(JHI_FACE)
                    resjmh = -aniresjmh*bzjmh*byjmh
                    resjph = -aniresjph*bzjph*byjph
                    if (cylgeo) then
                       call addTransTerm(IAXIS, 1, resjmh, resjph, dx, 2, &
                          notLowerJBoundary,notUpperJBoundary,notLowerIBoundary,notUpperIBoundary,cylgeo)
                    else
                       call addTransTerm(IAXIS, 1, resjmh, resjph, dx, 2, &
                          notLowerJBoundary,notUpperJBoundary,notLowerIBoundary,notUpperIBoundary)
                    endif

#if NDIM > 2
                    !! -d/dz(anires*by*bx*dBy/dz)
                    if (notLowerKBoundary) call myGetFaceValues(KLO_FACE)
                    if (notUpperKBoundary) call myGetFaceValues(KHI_FACE)
                    reskmh = -anireskmh*bykmh*bxkmh
                    reskph = -anireskph*bykph*bxkph
                    call addNormTerm(ii+9,ii+10,reskmh,reskph,dz,1)

                    !! +d/dz(anires*by*bz*dBy/dx)
                    call myGetFaceValues(KLO_FACE)
                    call myGetFaceValues(KHI_FACE)
                    reskmh = -anireskmh*bykmh*bzkmh
                    reskph = -anireskph*bykph*bzkph
                    call addTransTerm(IAXIS, 2, reskmh, reskph, dx, 1, &
                       notLowerKBoundary,notUpperKBoundary,notLowerIBoundary,notUpperIBoundary)

                    !! -d/dy(anires*bz*by*dBx/dz) 
                    resjmh = aniresjmh*bzjmh*byjmh
                    resjph = aniresjph*bzjph*byjph
                    call addTransTerm(KAXIS, 3, resjmh, resjph, dz, 0, &
                       notLowerJBoundary,notUpperJBoundary,notLowerKBoundary,notUpperKBoundary)

                    !! -d/dz(anires*by*bz*dBx/dy)
                    reskmh = anireskmh*bykmh*bzkmh
                    reskph = anireskph*bykph*bzkph
                    call addTransTerm(JAXIS, 3, reskmh, reskph, dy, 0, &
                       notLowerKBoundary,notUpperKBoundary,notLowerJBoundary,notUpperJBoundary)

                    !! +d/dy(anires*bz*bx*dBy/dz) 
                    resjmh = -aniresjmh*bzjmh*bxjmh
                    resjph = -aniresjph*bzjph*bxjph
                    call addTransTerm(KAXIS, 3, resjmh, resjph, dz, 1, &
                       notLowerJBoundary,notUpperJBoundary,notLowerKBoundary,notUpperKBoundary)

                    !! +d/dz(anires*by*bx*dBz/dy)
                    reskmh = -anireskmh*bykmh*bxkmh
                    reskph = -anireskph*bykph*bxkph
                    call addTransTerm(JAXIS, 3, reskmh, reskph, dy, 2, &
                       notLowerKBoundary,notUpperKBoundary,notLowerJBoundary,notUpperJBoundary)

#endif
#endif
                 case (1)  !! dBy/dt = +d/dz(anires*bx*bz*dBx/dy) + d/dx(anires*bz*by*dBx/dz)
                           !!          -d/dz(anires*bx*bz*dBy/dx) - d/dx(anires*bz*by*dBz/dx@)
                           !!          +d/dz(anires*bx*by*dBz/dx) - d/dx(anires*bz*bx*dBy/dz)
                           !!          -d/dz(anires*bx*by*dBx/dz) + d/dx(anires*bz*bx*dBz/dy)
                    !! -d/dx(anires*bz*by*dBz/dx@)
                    if (notLowerIBoundary .or. cylgeo) call myGetFaceValues(ILO_FACE)
                    if (notUpperIBoundary) call myGetFaceValues(IHI_FACE)
                    resimh = -aniresimh*bzimh*byimh
                    resiph = -aniresiph*bziph*byiph
                    if (cylgeo) then
                       call addNormTerm(ii+1,ii+2,resimh,resiph,dx,2,cylgeo,notLowerIBoundary)
                    else
                       call addNormTerm(ii+1,ii+2,resimh,resiph,dx,2)
                    endif

#if NDIM > 1
                    !! +d/dx(anires*bz*bx*dBz/dy)
                    call myGetFaceValues(ILO_FACE)
                    call myGetFaceValues(IHI_FACE)
                    resimh = -aniresimh*bzimh*bximh
                    resiph = -aniresiph*bziph*bxiph
                    call addTransTerm(JAXIS, 1, resimh, resiph, dy, 2, &
                       notLowerIBoundary,notUpperIBoundary,notLowerJBoundary,notUpperJBoundary)

#if NDIM > 2
                    !! +d/dx(anires*bz*by*dBx/dz)
                    resimh = -aniresimh*bzimh*byimh
                    resiph = -aniresiph*bziph*byiph
                    call addTransTerm(KAXIS, 2, resimh, resiph, dz, 0, &
                       notLowerIBoundary,notUpperIBoundary,notLowerKBoundary,notUpperKBoundary)

                    !! -d/dx(anires*bz*bx*dBy/dz)
                    resimh = aniresimh*bzimh*bximh
                    resiph = aniresiph*bziph*bxiph
                    call addTransTerm(KAXIS, 2, resimh, resiph, dz, 1, &
                       notLowerIBoundary,notUpperIBoundary,notLowerKBoundary,notUpperKBoundary)

                    !! -d/dz(anires*bx*by*dBx/dz)
                    if (notLowerKBoundary) call myGetFaceValues(KLO_FACE)
                    if (notUpperKBoundary) call myGetFaceValues(KHI_FACE)
                    reskmh = -anireskmh*bxkmh*bykmh
                    reskph = -anireskph*bxkph*bykph
                    call addNormTerm(ii+9,ii+10,reskmh,reskph,dz,0)

                    !! +d/dz(anires*bx*bz*dBx/dy)
                    call myGetFaceValues(KLO_FACE)
                    call myGetFaceValues(KHI_FACE)
                    reskmh = -anireskmh*bxkmh*bzkmh
                    reskph = -anireskph*bxkph*bzkph
                    call addTransTerm(JAXIS, 3, reskmh, reskph, dy, 0, &
                       notLowerKBoundary,notUpperKBoundary,notLowerJBoundary,notUpperJBoundary)

                    !! -d/dz(anires*bx*bz*dBy/dx)
                    reskmh = anireskmh*bxkmh*bzkmh
                    reskph = anireskph*bxkph*bzkph
                    call addTransTerm(IAXIS, 2, reskmh, reskph, dx, 1, &
                       notLowerKBoundary,notUpperKBoundary,notLowerIBoundary,notUpperIBoundary)

                    !! +d/dz(anires*bx*by*dBz/dx)
                    reskmh = -anireskmh*bxkmh*bykmh
                    reskph = -anireskph*bxkph*bykph
                    call addTransTerm(IAXIS, 2, reskmh, reskph, dx, 2, &
                       notLowerKBoundary,notUpperKBoundary,notLowerIBoundary,notUpperIBoundary)
#endif
#endif
                 case (2)  !! dBz/dt = -d/dx(anires*by*bx*dBz/dy) + d/dy(anires*bx*by*dBx/dz)
                           !!          +d/dx(anires*by*bx*dBy/dz) - d/dy(anires*bx*by*dBz/dx@)
                           !!          -d/dx(anires*by*bz*dBy/dx) + d/dy(anires*bx*bz*dBy/dx)
                           !!          +d/dx(anires*by*bz*dBx/dy) - d/dy(anires*bx*bz*dBx/dy)

                    !! -d/dx(anires*by*bz*dBy/dx)
                    if (notLowerIBoundary) call myGetFaceValues(ILO_FACE)
                    if (notUpperIBoundary) call myGetFaceValues(IHI_FACE)
                    resimh = -aniresimh*byimh*bzimh
                    resiph = -aniresiph*byiph*bziph
                    call addNormTerm(ii+1,ii+2,resimh,resiph,dx,1)
#if NDIM > 1
                    !! -d/dx(anires*by*bx*dBz/dy)
                    call myGetFaceValues(ILO_FACE)
                    call myGetFaceValues(IHI_FACE)
                    resimh = aniresimh*byimh*bximh
                    resiph = aniresiph*byiph*bxiph
                    call addTransTerm(JAXIS, 1, resimh, resiph, dy, 2, &
                       notLowerIBoundary,notUpperIBoundary,notLowerJBoundary,notUpperJBoundary)

                    !! +d/dx(anires*by*bz*dBx/dy)
                    resimh = -aniresimh*byimh*bzimh
                    resiph = -aniresiph*byiph*bziph
                    call addTransTerm(JAXIS, 1, resimh, resiph, dy, 0, &
                       notLowerIBoundary,notUpperIBoundary,notLowerJBoundary,notUpperJBoundary)

                    !! -d/dy(anires*bx*bz*dBx/dy)
                    if (notLowerJBoundary) call myGetFaceValues(JLO_FACE)
                    if (notUpperJBoundary) call myGetFaceValues(JHI_FACE)
                    resjmh = -aniresjmh*bxjmh*bzjmh
                    resjph = -aniresjph*bxjph*bzjph
                    call addNormTerm(ii+3,ii+4,resjmh,resjph,dy,0)

                    !! -d/dy(anires*bx*by*dBz/dx@)
                    call myGetFaceValues(JLO_FACE)
                    call myGetFaceValues(JHI_FACE)
                    resjmh = aniresjmh*bxjmh*byjmh
                    resjph = aniresjph*bxjph*byjph
                    if (cylgeo) then
                       call addTransTerm(IAXIS, 1, resjmh, resjph, dx, 2, &
                          notLowerJBoundary,notUpperJBoundary,notLowerIBoundary,notUpperIBoundary,cylgeo)
                    else
                       call addTransTerm(IAXIS, 1, resjmh, resjph, dx, 2, &
                          notLowerJBoundary,notUpperJBoundary,notLowerIBoundary,notUpperIBoundary)
                    endif

                    !! +d/dy(anires*bx*bz*dBy/dx)
                    resjmh = -aniresjmh*bxjmh*bzjmh
                    resjph = -aniresjph*bxjph*bzjph
                    call addTransTerm(IAXIS, 1, resjmh, resjph, dx, 1, &
                       notLowerJBoundary,notUpperJBoundary,notLowerIBoundary,notUpperIBoundary)
#if NDIM > 2
                    !! +d/dx(anires*by*bx*dBy/dz)
                    resimh = -aniresimh*byimh*bximh
                    resiph = -aniresiph*byiph*bxiph
                    call addTransTerm(KAXIS, 2, resimh, resiph, dz, 1, &
                       notLowerIBoundary,notUpperIBoundary,notLowerKBoundary,notUpperKBoundary)

                    !! +d/dy(anires*bx*by*dBx/dz)
                    resjmh = -aniresjmh*bxjmh*byjmh
                    resjph = -aniresjph*bxjph*byjph
                    call addTransTerm(KAXIS, 3, resjmh, resjph, dz, 0, &
                       notLowerJBoundary,notUpperJBoundary,notLowerKBoundary,notUpperKBoundary)
#endif
#endif
                 end select
              end if  !! if gr_hypreResistivityForm == FULLANISO
            
              ii = ii + nentries
           end do
        end do
     end do

     !! Uncomment these lines to check some box values
#if (0)
     if (lb == 1) then
        PRINT*, "LOWER-I, LOWER-J BOUNDARY (i,j) = (1,1)"
        PRINT*, "eqn = ", eqn
        PRINT*, "BoxVal(1:9)   (Bx) = ", BoxVal(1:9)
        PRINT*, ""
        PRINT*, "BoxVal(10:18) (By) = ", BoxVal(10:18)
        PRINT*, ""
        PRINT*, "BoxVal(19:27) (Bz) = ", BoxVal(19:27)
        PRINT*, ""
        PRINT*, "LOWER I BOUNDARY, NOT J BOUNDARY  (i,j) = (1,2)"
        PRINT*, "eqn = ", eqn
        PRINT*, "BoxVal(1:9)   (Bx) = ", BoxVal(1+nentries*(1):9+nentries*(1))
        PRINT*, ""
        PRINT*, "BoxVal(10:18)   (By) = ", BoxVal(10+nentries*(1):18+nentries*(1))
        PRINT*, ""
        PRINT*, "BoxVal(19:27)   (Bz) = ", BoxVal(19+nentries*(1):27+nentries*(1))
        PRINT*, ""
        PRINT*, "NOT I BOUNDARY, LOWER J BOUNDARY  (i,j) = (2,1)"
        PRINT*, "eqn = ", eqn
        PRINT*, "BoxVal(1:9)   (Bx) = ", BoxVal(1+nentries*(16):9+nentries*(16))
        PRINT*, ""
        PRINT*, "BoxVal(10:18)   (By) = ", BoxVal(10+nentries*(16):18+nentries*(16))
        PRINT*, ""
        PRINT*, "BoxVal(19:27)   (Bz) = ", BoxVal(19+nentries*(16):27+nentries*(16))
        PRINT*, ""
        PRINT*, "NOT I BOUNDARY, NOT J BOUNDARY  (i,j) = (2,2)"
        PRINT*, "eqn = ", eqn
        PRINT*, "BoxVal(1:9)   (Bx) = ", BoxVal(1+nentries*(17):9+nentries*(17))
        PRINT*, ""
        PRINT*, "BoxVal(10:18)   (By) = ", BoxVal(10+nentries*(17):18+nentries*(17))
        PRINT*, ""
        PRINT*, "BoxVal(19:27)   (Bz) = ", BoxVal(19+nentries*(17):27+nentries*(17))
        PRINT*, ""
        !!if (eqn == 2) STOP
     end if
#endif

     ! print*, "gr_hypreCreateMatrixMag: calling HYPRE_SStructMatrixSetBoxValues, ierr=", ierr
     call HYPRE_SStructMatrixSetBoxValues(gr_hypreMatA, mypart, gr_hypreLower(lb,1:NDIM), &
          gr_hypreUpper(lb,1:NDIM), eqn, nentries, stencil_indices(1:nentries), BoxVal(:), ierr)
     ! print*, "gr_hypreCreateMatrixMag: called HYPRE_SStructMatrixSetBoxValues, ierr=", ierr

     !! We fix BoxVal at the block boundaries.
     !! DEV: BCs are not fully implemented. Some of gr_hypreApplyBcToFaceMag has
     !! leftover code from thermal diffusion, but there is one section that
     !! works and has been tested: a DIRICHLET upper-x BC for magz. To modify,
     !! alter diff_mag*BoundaryType in flash.par, can set bcValues in diff_advanceMag
     !! The default behavior is to do nothing, a homogeneous Neumann condition
     dir = ILO_FACE
     do i = IAXIS, NDIM
        do j = LOW, HIGH
           if (faces(j,i) /= NOT_BOUNDARY) then               
              call gr_hypreApplyBcToFaceMag(blkLimits, blkLimitsGC, mypart, eqn, iFactorsB, &
                   bcTypes(dir,eqn+1), dir, bcValues(:,dir,eqn+1), dt, theta, del(i), gr_hypreLower(lb,:), &
                   dirichlet_multiplier, faceAreas(i,:,:,:), solnVec, blockID)
           end if
           dir = dir + 1
        end do
     end do
     
     end do   !! eqn loop

     call Grid_releaseBlkPtr(blockID, solnVec)

     !! Note that facevariables are only defined for multidimensional MHD
#if NFACE_VARS > 0
     call Grid_releaseBlkPtr(blockID, Bfcx, FACEX)
     call Grid_releaseBlkPtr(blockID, Bfcy, FACEY)
     if (NDIM == 3) call Grid_releaseBlkPtr(blockID, Bfcz, FACEZ)
#endif
     
     deallocate (faceAreas)     
     deallocate (BoxVal)
     if (cylgeo) deallocate(rCoord)
     
  end do !! block
  
  deallocate (stencil_indices)

  !!-----------------------------------------------------------------------
  !!         THIS IS A GLOBAL CALL.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixAssemble(gr_hypreMatA, ierr)    
  
  call Timers_stop("gr_hypreCreateMatrixMag")
  
  return

  
contains
  !! Sets face values to zero
  subroutine zeroValues(direction)
    implicit none
    integer, intent(IN) :: direction

    select case (direction)
    case (ILO_FACE)
       isoresimh = 0.
       aniresimh = 0.
       bximh = 0. ; byimh = 0. ; bzimh = 0.
    case (IHI_FACE)
       isoresiph = 0.
       aniresiph = 0.
       bxiph = 0. ; byiph = 0. ; bziph = 0.
    case (JLO_FACE)
       isoresjmh = 0.
       aniresjmh = 0.
       bxjmh = 0. ; byjmh = 0. ; bzjmh = 0.
    case (JHI_FACE)
       isoresjph = 0.
       aniresjph = 0.
       bxjph = 0. ; byjph = 0. ; bzjph = 0.
    case (KLO_FACE)
       isoreskmh = 0.
       anireskmh = 0.
       bxkmh = 0. ; bykmh = 0. ; bzkmh = 0.
    case (KHI_FACE)
       isoreskph = 0.
       anireskph = 0.
       bxkph = 0. ; bykph = 0. ; bzkph = 0.
    end select

    modB = 0.

  end subroutine zeroValues


  !! Gets face values when we are at a fine cell looking at a coarse cell,
  !! or when we are using the stenciled relationship.
  subroutine myGetFaceValues(direction, withoutArea)
    implicit none
    integer, intent(IN) :: direction
    logical, intent(IN), optional :: withoutArea
    logical :: withoutAreaLoc
    real :: faceFactor
    integer :: resvar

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
          if (gr_hypreMagHarmonicAvg) then
             isoresimh = 2./(1./solnVec(cvarPARRES,i-1,j,k) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor
          else
             isoresimh = 0.5*(solnVec(cvarPARRES,i-1,j,k) + solnVec(cvarPARRES,i,j,k))*faceFactor
          endif
          aniresimh = 0.
       else
          if (gr_hypreMagHarmonicAvg) then
             isoresimh = 2./(1./solnVec(cvarPERPRES,i-1,j,k) + 1./solnVec(cvarPERPRES,i,j,k))*faceFactor
          else
             isoresimh = 0.5*(solnVec(cvarPERPRES,i-1,j,k) + solnVec(cvarPERPRES,i,j,k))*faceFactor
          endif
          if (gr_hypreResistivityForm == FULLANISO) then
             if (gr_hypreMagHarmonicAvg) then
                aniresimh = 2./(1./solnVec(cvarPARRES,i-1,j,k) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor - isoresimh
             else
                aniresimh = 0.5*(solnVec(cvarPARRES,i-1,j,k) + solnVec(cvarPARRES,i,j,k))*faceFactor - isoresimh
             end if
          else
             aniresimh = 0.
          end if
       end if
       bximh = 0.5*(solnVec(cvarMAGX,i-1,j,k) + solnVec(cvarMAGX,i,j,k))
       byimh = 0.5*(solnVec(cvarMAGY,i-1,j,k) + solnVec(cvarMAGY,i,j,k))
       bzimh = 0.5*(solnVec(cvarMAGZ,i-1,j,k) + solnVec(cvarMAGZ,i,j,k))
#if NFACE_VARS > 0
       bximh = Bfcx(fvarMAG,i,j,k)
       byimh = 0.25*(Bfcy(fvarMAG,i,j,k)   + Bfcy(fvarMAG,i,j+1,k) + &
                     Bfcy(fvarMAG,i-1,j,k) + Bfcy(fvarMAG,i-1,j+1,k))
#if NDIM > 2
       bzimh = 0.25*(Bfcz(fvarMAG,i,j,k)   + Bfcz(fvarMAG,i,j,k+1) + &
                     Bfcz(fvarMAG,i-1,j,k) + Bfcz(fvarMAG,i-1,j,k+1))
#endif             
#endif             
       modB = sqrt(bximh**2+byimh**2+bzimh**2+TINY)
       bximh = bximh/modB
       byimh = byimh/modB
       bzimh = bzimh/modB

    case (IHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          if (gr_hypreMagHarmonicAvg) then
             isoresiph = 2./(1./solnVec(cvarPARRES,i,j,k) + 1./solnVec(cvarPARRES,i+1,j,k))*faceFactor
          else
             isoresiph = 0.5*(solnVec(cvarPARRES,i,j,k) + solnVec(cvarPARRES,i+1,j,k))*faceFactor
          end if
          aniresiph = 0.
       else
          if (gr_hypreMagHarmonicAvg) then
             isoresiph = 2./(1./solnVec(cvarPERPRES,i,j,k) + 1./solnVec(cvarPERPRES,i+1,j,k))*faceFactor
          else
             isoresiph = 0.5*(solnVec(cvarPERPRES,i,j,k) + solnVec(cvarPERPRES,i+1,j,k))*faceFactor
          end if
          if (gr_hypreResistivityForm == FULLANISO) then
             if (gr_hypreMagHarmonicAvg) then
                aniresiph = 2./(1./solnVec(cvarPARRES,i,j,k) + 1./solnVec(cvarPARRES,i+1,j,k))*faceFactor - isoresiph
             else
                aniresiph = 0.5*(solnVec(cvarPARRES,i,j,k) + solnVec(cvarPARRES,i+1,j,k))*faceFactor - isoresiph
             end if
          else
             aniresiph = 0.
          end if
       end if
       bxiph = 0.5*(solnVec(cvarMAGX,i,j,k) + solnVec(cvarMAGX,i+1,j,k))
       byiph = 0.5*(solnVec(cvarMAGY,i,j,k) + solnVec(cvarMAGY,i+1,j,k))
       bziph = 0.5*(solnVec(cvarMAGZ,i,j,k) + solnVec(cvarMAGZ,i+1,j,k))
#if NFACE_VARS > 0
       bxiph = Bfcx(fvarMAG,i+1,j,k)
       byiph = 0.25*(Bfcy(fvarMAG,i,j,k)   + Bfcy(fvarMAG,i,j+1,k) + &
                     Bfcy(fvarMAG,i+1,j,k) + Bfcy(fvarMAG,i+1,j+1,k))
#if NDIM > 2
       bziph = 0.25*(Bfcz(fvarMAG,i,j,k)   + Bfcz(fvarMAG,i,j,k+1) + &
                     Bfcz(fvarMAG,i+1,j,k) + Bfcz(fvarMAG,i+1,j,k+1))
#endif             
#endif
       modB = sqrt(bxiph**2+byiph**2+bziph**2+TINY)
       bxiph = bxiph/modB
       byiph = byiph/modB
       bziph = bziph/modB

    case (JLO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          if (gr_hypreMagHarmonicAvg) then
             isoresjmh = 2./(1./solnVec(cvarPARRES,i,j-1,k) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor
          else
             isoresjmh = 0.5*(solnVec(cvarPARRES,i,j-1,k) + solnVec(cvarPARRES,i,j,k))*faceFactor
          end if
          aniresjmh = 0.
       else
          if (gr_hypreMagHarmonicAvg) then
             isoresjmh = 2./(1./solnVec(cvarPERPRES,i,j-1,k) + 1./solnVec(cvarPERPRES,i,j,k))*faceFactor
          else
             isoresjmh = 0.5*(solnVec(cvarPERPRES,i,j-1,k) + solnVec(cvarPERPRES,i,j,k))*faceFactor
          end if
          
          if (gr_hypreResistivityForm == FULLANISO) then
             if (gr_hypreMagHarmonicAvg) then
                aniresjmh = 2./(1./solnVec(cvarPARRES,i,j-1,k) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor - isoresjmh
             else
                aniresjmh = 0.5*(solnVec(cvarPARRES,i,j-1,k) + solnVec(cvarPARRES,i,j,k))*faceFactor - isoresjmh
             end if
          else
             aniresjmh = 0.
          end if
       end if
       bxjmh = 0.25*(Bfcx(fvarMAG,i,j,k)   + Bfcx(fvarMAG,i+1,j,k) + &
                     Bfcx(fvarMAG,i,j-1,k) + Bfcx(fvarMAG,i+1,j-1,k))
       byjmh = Bfcy(fvarMAG,i,j,k)
       bzjmh = 0.5*(solnVec(cvarMAGZ,i,j-1,k) + solnVec(cvarMAGZ,i,j,k))
#if NDIM > 2
       bzjmh = 0.25*(Bfcz(fvarMAG,i,j,k)   + Bfcz(fvarMAG,i,j,k+1) + &
                     Bfcz(fvarMAG,i,j-1,k) + Bfcz(fvarMAG,i,j-1,k+1))
#endif             
       modB = sqrt(bxjmh**2+byjmh**2+bzjmh**2+TINY)
       bxjmh = bxjmh/modB
       byjmh = byjmh/modB
       bzjmh = bzjmh/modB

    case (JHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          if (gr_hypreMagHarmonicAvg) then
             isoresjph = 2./(1./solnVec(cvarPARRES,i,j+1,k) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor
          else
             isoresjph = 0.5*(solnVec(cvarPARRES,i,j+1,k) + solnVec(cvarPARRES,i,j,k))*faceFactor
          end if
          aniresjph = 0.
       else
          if (gr_hypreMagHarmonicAvg) then
             isoresjph = 2./(1./solnVec(cvarPERPRES,i,j,k) + 1./solnVec(cvarPERPRES,i,j+1,k))*faceFactor
          else
             isoresjph = 0.5*(solnVec(cvarPERPRES,i,j,k) + solnVec(cvarPERPRES,i,j+1,k))*faceFactor
          end if
          if (gr_hypreResistivityForm == FULLANISO) then
             if (gr_hypreMagHarmonicAvg) then
                aniresjph = 2./(1./solnVec(cvarPARRES,i,j,k) + 1./solnVec(cvarPARRES,i,j+1,k))*faceFactor - isoresjph
             else
                aniresjph = 0.5*(solnVec(cvarPARRES,i,j,k) + solnVec(cvarPARRES,i,j+1,k))*faceFactor - isoresjph
             end if
          else
             aniresjph = 0.
          end if
       end if
       bxjph = 0.25*(Bfcx(fvarMAG,i,j,k)   + Bfcx(fvarMAG,i+1,j,k) + &
                     Bfcx(fvarMAG,i,j+1,k) + Bfcx(fvarMAG,i+1,j+1,k))
       byjph = Bfcy(fvarMAG,i,j+1,k)
       bzjph = 0.5*(solnVec(cvarMAGZ,i,j+1,k) + solnVec(cvarMAGZ,i,j,k))
#if NDIM > 2
       bzjph = 0.25*(Bfcz(fvarMAG,i,j,k)   + Bfcz(fvarMAG,i,j,k+1) + &
                     Bfcz(fvarMAG,i,j+1,k) + Bfcz(fvarMAG,i,j+1,k+1))
#endif             
       modB = sqrt(bxjph**2+byjph**2+bzjph**2+TINY)
       bxjph = bxjph/modB
       byjph = byjph/modB
       bzjph = bzjph/modB

    case (KLO_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          if (gr_hypreMagHarmonicAvg) then
             isoreskmh = 2./(1./solnVec(cvarPARRES,i,j,k-1) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor
          else 
             isoreskmh = 0.5*(solnVec(cvarPARRES,i,j,k-1) + solnVec(cvarPARRES,i,j,k))*faceFactor
          end if
          anireskmh = 0.
       else
          if (gr_hypreMagHarmonicAvg) then
             isoreskmh = 2./(1./solnVec(cvarPERPRES,i,j,k-1) + 1./solnVec(cvarPERPRES,i,j,k))*faceFactor
          else
             isoreskmh = 0.5*(solnVec(cvarPERPRES,i,j,k-1) + solnVec(cvarPERPRES,i,j,k))*faceFactor
          end if
          if (gr_hypreResistivityForm == FULLANISO) then
             if (gr_hypreMagHarmonicAvg) then
                anireskmh = 2./(1./solnVec(cvarPARRES,i,j,k-1) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor - isoreskmh
             else
                anireskmh = 0.5*(solnVec(cvarPARRES,i,j,k-1) + solnVec(cvarPARRES,i,j,k))*faceFactor - isoreskmh
             end if
          else
             anireskmh = 0.
          end if
       end if
       bxkmh = 0.25*(Bfcx(fvarMAG,i,j,k)   + Bfcx(fvarMAG,i+1,j,k) + &
                     Bfcx(fvarMAG,i,j,k-1) + Bfcx(fvarMAG,i+1,j,k-1))
       bykmh = 0.25*(Bfcy(fvarMAG,i,j,k)   + Bfcy(fvarMAG,i,j+1,k) + &
                     Bfcy(fvarMAG,i,j,k-1) + Bfcy(fvarMAG,i,j+1,k-1))
       bzkmh = Bfcz(fvarMAG,i,j,k)
       modB = sqrt(bxkmh**2+bykmh**2+bzkmh**2+TINY)
       bxkmh = bxkmh/modB
       bykmh = bykmh/modB
       bzkmh = bzkmh/modB

    case (KHI_FACE)
       if (gr_hypreResistivityForm == PARALLEL) then
          if (gr_hypreMagHarmonicAvg) then
             isoreskph = 2./(1./solnVec(cvarPARRES,i,j,k+1) + 1./solnVec(cvarPARRES,i,j,k))*faceFactor
          else
             isoreskph = 0.5*(solnVec(cvarPARRES,i,j,k+1) + solnVec(cvarPARRES,i,j,k))*faceFactor
          end if
          anireskph = 0.
       else
          if (gr_hypreMagHarmonicAvg) then
             isoreskph = 2./(1./solnVec(cvarPERPRES,i,j,k) + 1./solnVec(cvarPERPRES,i,j,k+1))*faceFactor
          else
             isoreskph = 0.5*(solnVec(cvarPERPRES,i,j,k) + solnVec(cvarPERPRES,i,j,k+1))*faceFactor
          end if
          if (gr_hypreResistivityForm == FULLANISO) then
             if (gr_hypreMagHarmonicAvg) then
                anireskph = 2./(1./solnVec(cvarPARRES,i,j,k) + 1./solnVec(cvarPARRES,i,j,k+1))*faceFactor - isoreskph
             else
                anireskph = 0.5*(solnVec(cvarPARRES,i,j,k) + solnVec(cvarPARRES,i,j,k+1))*faceFactor - isoreskph
             end if
          else
             anireskph = 0.
          end if
       end if
       bxkph = 0.25*(Bfcx(fvarMAG,i,j,k)   + Bfcx(fvarMAG,i+1,j,k) + &
                     Bfcx(fvarMAG,i,j,k+1) + Bfcx(fvarMAG,i+1,j,k+1))
       bykph = 0.25*(Bfcy(fvarMAG,i,j,k)   + Bfcy(fvarMAG,i,j+1,k) + &
                     Bfcy(fvarMAG,i,j,k+1) + Bfcy(fvarMAG,i,j+1,k+1))
       bzkph = Bfcz(fvarMAG,i,j,k+1)
       modB = sqrt(bxkph**2+bykph**2+bzkph**2+TINY)
       bxkph = bxkph/modB
       bykph = bykph/modB
       bzkph = bzkph/modB
    end select


  end subroutine myGetFaceValues


  !! Adds term of the form d/dm(eta*d/dm), where m = x,y, or z
  !! Routine is given eta on left-m and right-m face, and dm
  subroutine addNormTerm(left,right,etaleft,etaright,delta,comp,addcylfact,notLowerRBoundary)
    implicit none
    integer, intent(IN) :: left, right
    real, intent(IN) :: etaleft, etaright, delta
    integer, intent(IN) :: comp
    logical, intent(IN), optional :: addcylfact
    logical, intent(IN), optional :: notLowerRBoundary
    integer :: compOffset
    logical :: addcylfactLoc, rdirection
    real :: inv_dVr_im, inv_dVr_ip

    compOffset = comp*nentries/gr_hypreNVars

    if (present(notLowerRBoundary)) then
       rdirection = .true.
    else
       rdirection = .false.
    endif

    if (present(addcylfact)) then
       addcylfactLoc = addcylfact
    else
       addcylfactLoc = .false.
    end if

    !! In cylindrical, dBz/dx --> 1/r*d(r*Bphi)/dr = d(2*r*Bphi)/d(r**2)
    !! etaleft is always non-zero, so we need to check if we're next to the
    !! lower-r boundary before we use that term, whereas etaright should 
    !! only be zero when next to the upper-r boundary
    if (addcylfactLoc .and. rdirection) then
       inv_dVr_im = rCoord(i)*rCoord(i) - rCoord(i-1)*abs(rCoord(i-1))
       inv_dVr_im = 2.0/inv_dVr_im
       inv_dVr_ip = rCoord(i+1)*rCoord(i+1) - rCoord(i)*abs(rCoord(i))
       inv_dVr_ip = 2.0/inv_dVr_ip
       if (notLowerRBoundary) then
          BoxVal(left+compOffset) = BoxVal(left+compOffset) - &
             theta*dt*etaleft*abs(rCoord(i-1))*inv_dVr_im/delta  ! B(i-1)
          BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + &
             theta*dt*rCoord(i)*etaleft*inv_dVr_im/delta ! B(i)
       end if
       if (etaright /= 0.) then
          BoxVal(right+compOffset) = BoxVal(right+compOffset) - &
             theta*dt*etaright*rCoord(i+1)*inv_dVr_ip/delta  ! B(i+1)
          BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + &
             theta*dt*rCoord(i)*etaright*inv_dVr_ip/delta ! B(i)
       end if

       !! If we're next to the r=0  boundary, we need to include a special BC:
       !! Bphi_i-1 = -Bphi_i
       if (.not. notLowerRBoundary .and. rCoord(i-1) < 0.) then
          BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + &
             theta*dt*etaleft*inv_dVr_im*(rCoord(i) + abs(rCoord(i-1)))/delta
       end if

    elseif (addcylfactLoc .and. (.not. rdirection)) then
       if (etaleft /= 0.) BoxVal(left+compOffset) = BoxVal(left+compOffset) - theta*dt*etaleft/delta/delta
       if (etaright /= 0.) BoxVal(right+compOffset) = BoxVal(right+compOffset) - theta*dt*etaright/delta/delta
       BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + theta*dt*(etaleft + etaright)/delta/delta
    else
       if (etaleft /= 0.) BoxVal(left+compOffset) = BoxVal(left+compOffset) - theta*dt*etaleft/delta 
       if (etaright /= 0.) BoxVal(right+compOffset) = BoxVal(right+compOffset) - theta*dt*etaright/delta
       BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + theta*dt*(etaleft + etaright)/delta
    end if
    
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
    real :: slleft(4), slright(4)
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
          left = ii+3+compOffset    ; right = ii+4+compOffset 
          lower = ii+1+compOffset   ; upper = ii+2+compOffset 
          lright = ii+7+compOffset  ; uleft = ii+6+compOffset 
          slleft = slfactors(JLO_FACE,plane,comp)
          slright = slfactors(JHI_FACE,plane,comp)
          flip = 1
       elseif (graddir == JAXIS) then
          left = ii+1+compOffset   ; right = ii+2+compOffset 
          lower = ii+3+compOffset  ; upper = ii+4+compOffset 
          lright = ii+6+compOffset ; uleft = ii+7+compOffset 
          slleft = slfactors(ILO_FACE,plane,comp)
          slright = slfactors(IHI_FACE,plane,comp)
          flip = 0
       end if
       lleft = ii+5+compOffset   ; uright = ii+8+compOffset 
    case (2)  !! ki-plane
       if (graddir == KAXIS) then
          left = ii+1+compOffset    ; right = ii+2+compOffset 
          lower = ii+9+compOffset   ; upper = ii+10+compOffset 
       elseif (graddir == IAXIS) then
          left = ii+9+compOffset    ; right = ii+10+compOffset 
          lower = ii+1+compOffset   ; upper = ii+2+compOffset 
       end if
       lleft = ii+11+compOffset   ; lright = ii+12+compOffset 
       uleft = ii+13+compOffset   ; uright = ii+14+compOffset 
    case (3)  !! jk-plane
       if (graddir == JAXIS) then
          left = ii+9+compOffset    ; right = ii+10+compOffset 
          lower = ii+3+compOffset   ; upper = ii+4+compOffset 
       elseif (graddir == KAXIS) then
          left = ii+3+compOffset    ; right = ii+4+compOffset 
          lower = ii+9+compOffset   ; upper = ii+10+compOffset 
       end if
       lleft = ii+15+compOffset   ; lright = ii+16+compOffset 
       uleft = ii+17+compOffset   ; uright = ii+18+compOffset 
    end select

    if (notupbnd) lgrad2 = 0.25*theta*dt*etaleft/delta
    if (notlowbnd .or. onLowerRBoundary) lgrad4 = 0.25*theta*dt*gfact*etaleft/delta
    lgrad1 = lgrad2
    lgrad3 = lgrad4

    if (notupbnd) rgrad1 = 0.25*theta*dt*etaright/delta
    if (notlowbnd .or. onLowerRBoundary) rgrad3 = 0.25*theta*dt*gfact*etaright/delta
    rgrad2 = rgrad1
    rgrad4 = rgrad3

!    lgrad1 = slleft(1+flip)*theta*dt*etaleft/delta
!    lgrad2 = slleft(2-flip)*theta*dt*etaleft/delta
!    lgrad3 = slleft(3+flip)*theta*dt*etaleft/delta
!    lgrad4 = slleft(4-flip)*theta*dt*etaleft/delta

!    rgrad1 = slright(1+flip)*theta*dt*etaright/delta
!    rgrad2 = slright(2-flip)*theta*dt*etaright/delta
!    rgrad3 = slright(3+flip)*theta*dt*etaright/delta
!    rgrad4 = slright(4-flip)*theta*dt*etaright/delta

    if (notleftbnd)  BoxVal(left) = BoxVal(left) + lgrad1 - lgrad3
    if (notrightbnd) BoxVal(right) = BoxVal(right) - rgrad2 + rgrad4
    if (notlowbnd) BoxVal(lower) = BoxVal(lower) + lgrad4 - rgrad3
    if (notupbnd) BoxVal(upper) = BoxVal(upper) - lgrad2 + rgrad1

    if (notleftbnd  .and. notlowbnd) BoxVal(lleft) = BoxVal(lleft) + lgrad3
    if (notrightbnd .and. notlowbnd) BoxVal(lright) = BoxVal(lright) - rgrad4
    if (notleftbnd  .and. notupbnd)  BoxVal(uleft) = BoxVal(uleft) - lgrad1
    if (notrightbnd .and. notupbnd)  BoxVal(uright) = BoxVal(uright) + rgrad2

    BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + lgrad2 - lgrad4 - rgrad1 + rgrad3

    !! The next several lines effectively apply the remaining part of the default BC
    if (.not. notleftbnd) then
       if (notupbnd) BoxVal(upper) = BoxVal(upper) - lgrad1
       if (notlowbnd) BoxVal(lower) = BoxVal(lower) + lgrad3
       BoxVal(ii+compOffset) = BoxVal(ii+compOffset) + lgrad1 - lgrad3
    end if
    if (.not. notrightbnd) then
       if (notupbnd) BoxVal(upper) = BoxVal(upper) + rgrad2
       if (notlowbnd) BoxVal(lower) = BoxVal(lower) - rgrad4
       BoxVal(ii+compOffset) = BoxVal(ii+compOffset) - rgrad2 + rgrad4
    end if

    !! Add geometric source factors (Bphi/r) for CYLINDRICAL geometry
    if (addcylfactLoc) then
       if (notleftbnd) BoxVal(left) = BoxVal(left) - theta*dt*etaleft*0.5/rCoord(i)
       if (notrightbnd) BoxVal(right) = BoxVal(right) + theta*dt*etaright*0.5/rCoord(i)
       BoxVal(ii+compOffset) = BoxVal(ii+CompOffset) - theta*dt*(etaleft-etaright)*0.5/rCoord(i)
       if (.not. notleftbnd) BoxVal(ii+compOffset) = BoxVal(ii+CompOffset) - theta*dt*etaleft*0.5/rCoord(i)
       if (.not. notrightbnd) BoxVal(ii+compOffset) = BoxVal(ii+CompOffset) + theta*dt*etaright*0.5/rCoord(i)
    end if

  end subroutine addTransTerm


  !! Function used to slope-limit a transverse gradient. Helps preserve monotonicty, so that field does
  !! not diffuse from a weak cell to a stronger cell.
  !! face   : face of the desired transverse gradient (e.g., ILO_FACE, JHI_FACE, etc.)
  !! plane  : plane of the desired transverse gradient (1 = ij, 2 = ki, 3 = jk)
  !!          face and plane uniquely determine a particular transverse gradient
  !!
  !!          +-------+-------+
  !!          |       |       |
  !!          |       |       |
  !!          | 1 |   | 2 |   |
  !!          =---|---+---|---|
  !!          |   v   |   v   |
  !!          |       |       |   slfactors array numbering
  !!          | 3 |   | 4 |   |
  !!          =---|---+---|---|
  !!          |   v   |   v   |
  !!          |       |       |
  !!          |       |       |
  !!          +-------+-------+
  !!
  !! EXAMPLE :  Say I want to slope limit the transverse gradient dBx/dy at the lower x-face. Calling
  !!            this function will give the factors or multipliers that are applied to each of the 4 
  !!            gradients pictured above. The correct usage would be: slfactors(ILO_FACE,1,0)

  function slfactors(face,plane,comp)
    implicit none

    real :: slfactors(4)
    integer, intent(IN) :: face, plane, comp
    integer :: cells(6), method, iloc
    real :: dB1, dB2, dB3, dB4, dB13, dB24, dBfinal, dBdiff(22)
    integer :: iVarLoc

    slfactors(:) = 1.0
    return

    method = gr_hypreSlopeLimType

    !! set the 6 stencil cells that this gradient depends on
    select case (face)
    case (ILO_FACE)
       if (plane == 1) then
          cells = (/8,5,2,1,6,4/)
       elseif (plane == 2) then
          cells = (/11,13,1,2,10,12/)
       end if
    case (IHI_FACE)
       if (plane == 1) then
          cells = (/5,9,1,3,4,7/)
       elseif (plane == 2) then
          cells = (/15,11,3,1,14,10/)
       end if
    case (JLO_FACE)
       if (plane == 1) then
          cells = (/3,7,1,4,2,6/)
       elseif (plane == 3) then
          cells = (/18,11,4,1,16,10/)
       end if
    case (JHI_FACE)
       if (plane == 1) then
          cells = (/9,3,5,1,8,2/)
       elseif (plane == 3) then
          cells = (/11,19,1,5,10,17/)
       end if
    case (KLO_FACE)
       if (plane == 2) then
          cells = (/14,3,10,1,12,2/)
       elseif (plane == 3) then
          cells = (/5,17,1,10,4,16/)
       end if
    case (KHI_FACE)
       if (plane == 2) then
          cells = (/3,15,1,11,2,13/)
       elseif (plane == 3) then
          cells = (/19,5,11,1,18,4/)
       end if
    end select

    !! calculate gradients
    iVarLoc = MAGX_VAR + comp
    dB1 = abs(solnVec(iVarLoc,i+offsets(cells(1),1),j+offsets(cells(1),2),k+offsets(cells(1),3))) &
          - abs(solnVec(iVarLoc,i+offsets(cells(3),1),j+offsets(cells(3),2),k+offsets(cells(3),3)))
    dB2 = abs(solnVec(iVarLoc,i+offsets(cells(2),1),j+offsets(cells(2),2),k+offsets(cells(2),3))) &
          - abs(solnVec(iVarLoc,i+offsets(cells(4),1),j+offsets(cells(4),2),k+offsets(cells(4),3)))
    dB3 = abs(solnVec(iVarLoc,i+offsets(cells(3),1),j+offsets(cells(3),2),k+offsets(cells(3),3))) &
          - abs(solnVec(iVarLoc,i+offsets(cells(5),1),j+offsets(cells(5),2),k+offsets(cells(5),3)))
    dB4 = abs(solnVec(iVarLoc,i+offsets(cells(4),1),j+offsets(cells(4),2),k+offsets(cells(4),3))) &
          - abs(solnVec(iVarLoc,i+offsets(cells(6),1),j+offsets(cells(6),2),k+offsets(cells(6),3)))

    !! ensure gradients are consistent with the homogeneous Neumann boundary condition
    select case (face)
    case (ILO_FACE)
       if (plane == 1) then
          if (.not. notLowerJBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperJBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notLowerIBoundary) then
             dB1 = dB2
             dB3 = dB4
          end if
       elseif (plane == 2) then
          if (.not. notLowerKBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperKBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notLowerIBoundary) then
             dB2 = dB1
             dB4 = dB3
          end if
       end if
    case (IHI_FACE)
       if (plane == 1) then
          if (.not. notLowerJBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperJBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notUpperIBoundary) then
             dB2 = dB1
             dB4 = dB3
          end if
       elseif (plane == 2) then
          if (.not. notLowerKBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperKBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notUpperIBoundary) then
             dB1 = dB2
             dB3 = dB4
          end if
       end if
    case (JLO_FACE)
       if (plane == 1) then
          if (.not. notLowerIBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperIBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notLowerJBoundary) then
             dB2 = dB1
             dB4 = dB3
          end if
       elseif (plane == 3) then
          if (.not. notLowerKBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperKBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notLowerJBoundary) then
             dB1 = dB2
             dB3 = dB4
          end if
       end if
    case (JHI_FACE)
       if (plane == 1) then
          if (.not. notLowerIBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperIBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notUpperJBoundary) then
             dB1 = dB2
             dB3 = dB4
          end if
       elseif (plane == 3) then
          if (.not. notLowerKBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperKBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notUpperJBoundary) then
             dB2 = dB1
             dB4 = dB3
          end if
       end if
    case (KLO_FACE)
       if (plane == 2) then
          if (.not. notLowerIBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperIBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notLowerKBoundary) then
             dB1 = dB2
             dB3 = dB4
          end if
       elseif (plane == 3) then
          if (.not. notLowerJBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperJBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notLowerKBoundary) then
             dB2 = dB1
             dB4 = dB3
          end if
       end if
    case (KHI_FACE)
       if (plane == 2) then
          if (.not. notLowerIBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperIBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notUpperKBoundary) then
             dB2 = dB1
             dB4 = dB3
          end if
       elseif (plane == 3) then
          if (.not. notLowerJBoundary) then
             dB3 = 0.
             dB4 = 0.
          elseif (.not. notUpperJBoundary) then
             dB1 = 0.
             dB2 = 0.
          end if
          if (.not. notUpperKBoundary) then
             dB1 = dB2
             dB3 = dB4
          end if
       end if
    end select

    !! apply slope limiter and return the multipliers
    select case (method)
    case (HYPRESL_MINMOD)
       !! minmod(a,b) =.5 * (sign(1.,a) + sign(1.,b))*min(abs(a),abs(b))
       dB13 = minmod(dB1,dB3)       !! 0, dB1, or dB3
       dB24 = minmod(dB2,dB4)       !! 0, dB2, or dB4
       dBfinal = minmod(dB13,dB24)  !! 0, dB1, dB2, dB3, or dB4

       if (dBfinal == 0) then
          slfactors(:) = 0.
       elseif (dBfinal == dB1) then
          slfactors = (/1., 0., 0., 0./)
       elseif (dBfinal == dB2) then
          slfactors = (/0., 1., 0., 0./)
       elseif (dBfinal == dB3) then
          slfactors = (/0., 0., 1., 0./)
       elseif (dBfinal == dB4) then
          slfactors = (/0., 0., 0., 1./)
       end if

    case (HYPRESL_MC)
       !! mc(a,b) = (sign(1.,a)+sign(1.,b))*min(abs(a),.25*abs(a+b),abs(b))
       dB13 = mc(dB1,dB3)         !! 0, 2*dB1, 0.5*(dB1+dB3), or 2*dB3
       dB24 = mc(dB2,dB4)         !! 0, 2*dB2, 0.5*(dB2+dB4), or 2*dB4
       dBfinal = mc(dB13,dB24)    !! 0, 2*dB13, 0.5*(dB13+dB24), or 2*dB24

       !! Unlike minmod, the mc method can have rounding or precision errors because of all
       !! the adding. So instead of using an if construct to check for equality, we create this
       !! array of differences, which allows us to determine which result dBfinal is closest to.
       dBdiff = abs(dBfinal - (/ 0., dB1, dB2, dB3, dB4, 4*dB1, 4*dB2, 4*dB3, 4*dB4, &
                                 dB1+dB2, dB1+dB3, dB1+dB4, dB2+dB3, dB2+dB4, dB3+dB4, &
                                 0.25*(dB1+dB3), 0.25*(dB2+dB4), 0.25*(dB1+dB3)+dB2, &
                                 0.25*(dB1+dB3)+dB4, 0.25*(dB2+dB4)+dB1, 0.25*(dB2+dB4)+dB3, &
                                 0.25*(dB1+dB2+dB3+dB4) /))
       iloc = minloc(dBdiff,1)

       select case (iloc)
       case (1)
          slfactors(:) = 0.
       case (2)
          slfactors = (/1., 0., 0., 0./)
       case (3)
          slfactors = (/0., 1., 0., 0./)
       case (4)
          slfactors = (/0., 0., 1., 0./)
       case (5)
          slfactors = (/0., 0., 0., 1./)
       case (6)
          slfactors = (/4., 0., 0., 0./)
       case (7)
          slfactors = (/0., 4., 0., 0./)
       case (8)
          slfactors = (/0., 0., 4., 0./)
       case (9)
          slfactors = (/0., 0., 0., 4./)
       case (10)
          slfactors = (/1., 1., 0., 0./)
       case (11)
          slfactors = (/1., 0., 1., 0./)
       case (12)
          slfactors = (/1., 0., 0., 1./)
       case (13)
          slfactors = (/0., 1., 1., 0./)
       case (14)
          slfactors = (/0., 1., 0., 1./)
       case (15)
          slfactors = (/0., 0., 1., 1./)
       case (16)
          slfactors = (/0.25, 0., 0.25, 0./)
       case (17)
          slfactors = (/0., 0.25, 0., 0.25/)
       case (18)
          slfactors = (/0.25, 1., 0.25, 0./)
       case (19)
          slfactors = (/0.25, 0., 0.25, 1./)
       case (20)
          slfactors = (/1., 0.25, 0., 0.25/)
       case (21)
          slfactors = (/0., 0.25, 1., 0.25/)
       case (22)
          slfactors(:) = 0.25
       case default
          slfactors(:) = 0.25   !! regular averaging (acts as a safeguard, but this should never happen)
          !!PRINT*, "*** gr_hypreCreateMatrix1BlkMag: MC ERROR ***"
          !!PRINT*, "* used regular averaging instead of slope-limiter *"
       end select

    case (HYPRESL_VANLEER)
       !! if (a*b <=0.) then
       !!    vanLeer(a,b)=0.
       !! else
       !!    vanLeer(a,b)=2.*a*b/(a+b)
       !! endif
       dB13 = vanLeer(dB1,dB3)
       dB24 = vanLeer(dB2,dB4)
       dBfinal = vanLeer(dB13,dB24)

       !! can't back-out what slfactors should be, use regular averaging
       !!PRINT*, "*** gr_hypreCreateMatrix1BlkMag: VANLEER ERROR ***"
       !!PRINT*, "* used regular averaging instead of slope-limiter *"
       slfactors(:) = 0.25

    case (HYPRESL_NONE)
       !! regular averaging
       slfactors(:) = 0.25
    end select

  end function
#endif
end subroutine gr_hypreCreateMatrixMag
