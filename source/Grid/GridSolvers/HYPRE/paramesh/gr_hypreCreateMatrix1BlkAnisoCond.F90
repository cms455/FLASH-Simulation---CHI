!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreCreateMatrix1BlkAnisoCond
!!
!!  NAME 
!!
!!   gr_hypreCreateMatrix1BlkAnisoCond
!!
!!  SYNOPSIS
!!
!!   call gr_hypreCreateMatrix1BlkAnisoCond(integer(IN)           :: iVar,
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
!!
!! ARGUMENTS
!! 
!!   iVar         : Variable on which the diffusion operation is performed (e.g., TEMP_VAR)
!!   iFactorsB    : factors in the equation with spatial variation.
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

subroutine gr_hypreCreateMatrix1BlkAnisoCond(iVar, iFactorsB, dt, &
     theta, &
     blkLimits, datasize, solnVec, nentries, faces, mylevel, var, faceAreas, &
     del, negh_del, xflux,yflux,zflux, &
     lb, blockID)
  
  use gr_hypreData,     ONLY : gr_hypreSolverType,gr_hypreLower, gr_hypreUpper, &
                               gr_hypreMatA, &
                               gr_hypreRefineMIN, gr_hypreRefineMAX, gr_hypreNeghLevels, &
                               gr_hypreSurrBlkSum, &
                               gr_hypreSolverType, gr_hypreSlopeLimType
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, &
    Grid_getBlkCornerID, Grid_getCellCoords, Grid_getFluxData, Grid_getBlkData, Grid_getDeltas, Grid_getBlkRefineLevel
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
                               GRID_PDE_BND_NEUMANN,   &
                               GRID_PDE_BND_DIRICHLET, &
                               GRID_PDE_DIFFCOEF_NCOMP
  use gr_hypreSlopeLimiters, ONLY : minmod, mc, vanLeer
  use Driver_interface, ONLY : Driver_abortFlash
  use Grid_data, ONLY : gr_geometry 
  
#ifdef FLASH_HYPRE_CUDA
  use, intrinsic :: iso_c_binding
  use, intrinsic :: iso_fortran_env, only: int64
  use gr_hypreCudaWrapper 
#endif

#include "Flash_mpi_implicitNone.fh"
 
#include "Flash.h" 
#include "constants.h"
#include "HYPREf.h"    
  
  !!-----------------------------------------------------------------------
  !!         ARGUMENTS
  !!-----------------------------------------------------------------------
  integer, intent(IN) :: iVar
  integer, intent(IN) :: iFactorsB(GRID_PDE_DIFFCOEF_NCOMP)
  real,    intent(IN) :: dt
  real,    intent(IN) :: theta
  real, intent(IN), dimension(MDIM)     :: del
  real, intent(IN), dimension(19,MDIM) :: negh_del
  integer, intent(IN), dimension(2,MDIM):: blkLimits 
  integer, intent(IN) :: datasize(MDIM)
  integer, intent(IN) ::  mylevel
  integer, intent(IN) ::  var
  integer, intent(IN) ::  nentries
  integer, dimension(2,MDIM), intent(IN) :: faces 
  real, intent(IN), dimension(:,:,:,:,:) :: xflux, yflux, zflux
  real, intent(IN) :: faceAreas  (:,:,:,:)  
  integer, intent(IN) :: lb, blockID
      
  !!-----------------------------------------------------------------------
  !!         LOCAL VARIABLES.
  !!-----------------------------------------------------------------------  
  real, parameter :: TINY = 1.D-99
  integer :: ierr, pos(NDIM)
  real :: CDiv 
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer ::  mypart
  integer ::  stencil_indices(19)  
  real    ::  values(19), graph_value(19) 
  integer :: offsets(19,3)
  integer :: i, j, k, ii
  real   :: condiphx, condimhx
  real   :: condjphx, condjmhx
  real   :: condkphx, condkmhx
  real   :: condiphy, condimhy
  real   :: condjphy, condjmhy
  real   :: condkphy, condkmhy
  real   :: condiphz, condimhz
  real   :: condjphz, condjmhz
  real   :: condkphz, condkmhz
  integer :: eachNegh, numNegh, graphCount
  real   :: dx, dy, dz
  real, dimension(19,MDIM) :: mynegh_del

  integer :: dir
  integer :: numGraph, iter

#ifdef FLASH_HYPRE_CUDA
  real, pointer :: BoxVal(:)
  type(c_ptr) :: p_values
  integer :: dataLen, stat 
#else
  real, allocatable :: BoxVal(:)
#endif

  integer, parameter :: nFluxVars = 2**(NDIM-1)*NDIM

  !!-----------------------------------------------------------------------
  !! Anisotropic diffuusion; intended for
  !! anisotropic heat conduction along magnetic fields with HYPRE.
  !! Clearly, this feature is intended for use with MHD.
  real :: Bximh, Bxiph, Byimh, Byiph, Bzimh, Bziph
  real :: Bxjmh, Bxjph, Byjmh, Byjph, Bzjmh, Bzjph
  real :: Bxkmh, Bxkph, Bykmh, Bykph, Bzkmh, Bzkph
  real :: modB
  real :: isocondimh, isocondiph
  real :: isocondjmh, isocondjph
  real :: isocondkmh, isocondkph
  real :: anicondimh, anicondiph
  real :: anicondjmh, anicondjph
  real :: anicondkmh, anicondkph
  real :: crosscondimh, crosscondiph
  real :: crosscondjmh, crosscondjph
  real :: crosscondkmh, crosscondkph
  real :: slimy(4), slipy(4), sljmx(4), sljpx(4)   !! slope limiter factors. Each transverse gradient
  real :: slimz(4), slipz(4), slkmx(4), slkpx(4)   !! has 4 factors or multipliers for the 4 gradients
  real :: sljmz(4), sljpz(4), slkmy(4), slkpy(4)   !! that go into the desired transverse gradient
  real :: gfact
  !!-----------------------------------------------------------------------
  integer :: cvarPARCOND, cvarPERPCOND, cvarCROSSCOND
  integer :: cvarMAGX, cvarMAGY, cvarMAGZ
  logical :: notLowerIBoundary, notUpperIBoundary
  logical :: notLowerJBoundary, notUpperJBoundary
  logical :: notLowerKBoundary, notUpperKBoundary
  logical :: doCrossTerms
  integer :: myNeghLevel(nentries)

  !! Cross terms have to be multiplied by a factor of -1
  !! in cylindrical geometry because of the cross product.
  if (gr_geometry == CARTESIAN) then
     gfact = 1.0
  elseif (gr_geometry == CYLINDRICAL) then
     gfact = -1.0
  endif

  !! Righi-Leduc term for ions should have opposite sign as electrons
#ifdef TION_VAR
  if (iVar == TION_VAR) gfact = -1.*gfact
#endif

!! Encompassing NDIM statement, because this routine should never be used in 1D setups
#if NDIM >= 2

  cvarPARCOND   = iFactorsB(1)
  cvarPERPCOND  = iFactorsB(2)
  cvarCROSSCOND = iFactorsB(3)
#ifdef FLASH_DIFFU_SUPPORTANISO
  cvarMAGX = MAGX_VAR
  cvarMAGY = MAGY_VAR
  cvarMAGZ = MAGZ_VAR
#else
  call Driver_abortFlash("ERROR: gr_hypreCreateMatrix1BlkAnisoCond should only be called if &
                         &FLASH_DIFFU_SUPPORTANISO is defined")
#endif
  doCrossTerms = (cvarCROSSCOND > 0)

  !! Should not use PCG solver if using slope limiter because it will not handle asymmetric matrices accurately.
  if (gr_hypreSolverType == HYPRE_PCG .and. gr_hypreSlopeLimType /= HYPRESL_NONE) then
     call Driver_abortFlash("ERROR: gr_hypreCreateMatrix1BlkAnisoCond is using a slope limiter &
                            &on transverse temperature gradients, which can lead to an asymmetric matrix. &
                            &Use a solver other than HYPRE_PCG or turn off slope limiting.")
  end if

  !! The VanLeer slope limiter was not able to be implemented.
  if (gr_hypreSlopeLimType == HYPRESL_VANLEER) then
     call Driver_abortFlash("ERROR: gr_hypreCreateMatrix1BlkAnisoCond does not yet support VanLeer &
                            &slope limiter for the transverse gradients. Set gr_hypreSlopeLimType &
                            &to something other than HYPRESL_VANLEER.")
  end if
 
  do i = 1, nentries
     stencil_indices(i) = i-1
  enddo
  
#ifdef FLASH_HYPRE_CUDA
  dataLen=nentries*product(dataSize(1:NDIM))
  stat = device_malloc_managed(int(dataLen * 8, int64), p_values)
  call c_f_pointer(p_values, BoxVal, [dataLen])
#else
  allocate(BoxVal(nentries*product(datasize(1:NDIM))))
#endif
     
  mypart = mylevel - gr_hypreRefineMIN                  
     
  iter = 1
  BoxVal = 0.0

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
#if NDIM == 3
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
     
  do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)                                   
     do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
        do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)                    
              
           !!-----------------------------------------------------------------------
           !!         SWAP INDICES FOR FLASH-HYPRE COMPATIBILITY.
           !!-----------------------------------------------------------------------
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
           if ((i /= blkLimits(LOW,IAXIS)) .or. (faces(1,IAXIS) == NOT_BOUNDARY)) notLowerIBoundary = .TRUE.
           if ((i /= blkLimits(HIGH,IAXIS)) .or. (faces(2,IAXIS) == NOT_BOUNDARY)) notUpperIBoundary = .TRUE.
           if ((j /= blkLimits(LOW,JAXIS)) .or. (faces(1,JAXIS) == NOT_BOUNDARY)) notLowerJBoundary = .TRUE.
           if ((j /= blkLimits(HIGH,JAXIS)) .or. (faces(2,JAXIS) == NOT_BOUNDARY)) notUpperJBoundary = .TRUE.
#if NDIM == 3
           if ((k /= blkLimits(LOW,KAXIS)) .or. (faces(1,KAXIS) == NOT_BOUNDARY)) notLowerKBoundary = .TRUE.
           if ((k /= blkLimits(HIGH,KAXIS)) .or. (faces(2,KAXIS) == NOT_BOUNDARY)) notUpperKBoundary = .TRUE.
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

#if NDIM == 3
           if (notLowerKBoundary .and. k == blkLimits(LOW,KAXIS) .and. &
               mylevel > gr_hypreNeghLevels(lb,1+K1D,1+K2D,LEFT_EDGE)) myNeghLevel(10) = -1
           if (notLowerKBoundary .and. k == blkLimits(LOW,KAXIS) .and. &
               mylevel < gr_hypreNeghLevels(lb,1+K1D,1+K2D,LEFT_EDGE)) myNeghLevel(10) = 1
           if (notUpperKBoundary .and. k == blkLimits(HIGH,KAXIS) .and. &
               mylevel > gr_hypreNeghLevels(lb,1+K1D,1+K2D,RIGHT_EDGE)) myNeghLevel(11) = -1
           if (notUpperKBoundary .and. k == blkLimits(HIGH,KAXIS) .and. &
               mylevel < gr_hypreNeghLevels(lb,1+K1D,1+K2D,RIGHT_EDGE)) myNeghLevel(11) = 1

           if (notLowerKBoundary .and. notLowerIBoundary .and. k == blkLimits(LOW,KAXIS) .and. i == blkLimits(LOW,IAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,LEFT_EDGE)) then
              myNeghLevel(12) = -1
           else if (notLowerKBoundary .and. notLowerIBoundary .and. k == blkLimits(LOW,KAXIS) .and. i == blkLimits(LOW,IAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,LEFT_EDGE)) then
              myNeghLevel(12) = 1
           else if (notLowerKBoundary .and. k == blkLimits(LOW,KAXIS) .and. i /= blkLimits(LOW,IAXIS)) then
              myNeghLevel(12) = myNeghLevel(10)
              mynegh_del(12,:) = negh_del(10,:)
           else if (notLowerIBoundary .and. k /= blkLimits(LOW,KAXIS) .and. i == blkLimits(LOW,IAXIS)) then
              myNeghLevel(12) = myNeghLevel(2)
              mynegh_del(12,:) = negh_del(2,:)
           else if (.not. notLowerKBoundary) then
              myNeghLevel(12) = myNeghLevel(2)
           else if (.not. notLowerIBoundary) then
              myNeghLevel(12) = myNeghLevel(10)
           end if

           if (notUpperKBoundary .and. notLowerIBoundary .and. k == blkLimits(HIGH,KAXIS) .and. i == blkLimits(LOW,IAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,RIGHT_EDGE)) then
              myNeghLevel(13) = -1
           else if (notUpperKBoundary .and. notLowerIBoundary .and. k == blkLimits(HIGH,KAXIS) .and. i == blkLimits(LOW,IAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,LEFT_EDGE,1+K2D,RIGHT_EDGE)) then
              myNeghLevel(13) = 1
           else if (notUpperKBoundary .and. k == blkLimits(HIGH,KAXIS) .and. i /= blkLimits(LOW,IAXIS)) then
              myNeghLevel(13) = myNeghLevel(11)
              mynegh_del(13,:) = negh_del(11,:)
           else if (notLowerIBoundary .and. k /= blkLimits(HIGH,KAXIS) .and. i == blkLimits(LOW,IAXIS)) then
              myNeghLevel(13) = myNeghLevel(2)
              mynegh_del(13,:) = negh_del(2,:)
           else if (.not. notUpperKBoundary) then
              myNeghLevel(13) = myNeghLevel(2)
           else if (.not. notLowerIBoundary) then
              myNeghLevel(13) = myNeghLevel(11)
           end if

           if (notLowerKBoundary .and. notUpperIBoundary .and. k == blkLimits(LOW,KAXIS) .and. i == blkLimits(HIGH,IAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,LEFT_EDGE)) then
              myNeghLevel(14) = -1
           else if (notLowerKBoundary .and. notUpperIBoundary .and. k == blkLimits(LOW,KAXIS) .and. i == blkLimits(HIGH,IAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,LEFT_EDGE)) then
              myNeghLevel(14) = 1
           else if (notLowerKBoundary .and. k == blkLimits(LOW,KAXIS) .and. i /= blkLimits(HIGH,IAXIS)) then
              myNeghLevel(14) = myNeghLevel(10)
              mynegh_del(14,:) = negh_del(10,:)
           else if (notUpperIBoundary .and. k /= blkLimits(LOW,KAXIS) .and. i == blkLimits(HIGH,IAXIS)) then
              myNeghLevel(14) = myNeghLevel(3)
              mynegh_del(14,:) = negh_del(3,:)
           else if (.not. notLowerKBoundary) then
              myNeghLevel(14) = myNeghLevel(3)
           else if (.not. notUpperIBoundary) then
              myNeghLevel(14) = myNeghLevel(10)
           end if

           if (notUpperKBoundary .and. notUpperIBoundary .and. k == blkLimits(HIGH,KAXIS) .and. i == blkLimits(HIGH,IAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,RIGHT_EDGE)) then
              myNeghLevel(15) = -1
           else if (notUpperKBoundary .and. notUpperIBoundary .and. k == blkLimits(HIGH,KAXIS) .and. i == blkLimits(HIGH,IAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,RIGHT_EDGE,1+K2D,RIGHT_EDGE)) then
              myNeghLevel(15) = 1
           else if (notUpperKBoundary .and. k == blkLimits(HIGH,KAXIS) .and. i /= blkLimits(HIGH,IAXIS)) then
              myNeghLevel(15) = myNeghLevel(11)
              mynegh_del(15,:) = negh_del(11,:)
           else if (notUpperIBoundary .and. k /= blkLimits(HIGH,KAXIS) .and. i == blkLimits(HIGH,IAXIS)) then
              myNeghLevel(15) = myNeghLevel(3)
              mynegh_del(15,:) = negh_del(3,:)
           else if (.not. notUpperKBoundary) then
              myNeghLevel(15) = myNeghLevel(3)
           else if (.not. notUpperIBoundary) then
              myNeghLevel(15) = myNeghLevel(11)
           end if

           if (notLowerJBoundary .and. notLowerKBoundary .and. j == blkLimits(LOW,JAXIS) .and. k == blkLimits(LOW,KAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,LEFT_EDGE)) then
              myNeghLevel(16) = -1
           else if (notLowerJBoundary .and. notLowerKBoundary .and. j == blkLimits(LOW,JAXIS) .and. k == blkLimits(LOW,KAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,LEFT_EDGE)) then
              myNeghLevel(16) = 1
           else if (notLowerJBoundary .and. j == blkLimits(LOW,JAXIS) .and. k /= blkLimits(LOW,KAXIS)) then
              myNeghLevel(16) = myNeghLevel(4)
              mynegh_del(16,:) = negh_del(4,:)
           else if (notLowerKBoundary .and. j /= blkLimits(LOW,JAXIS) .and. k == blkLimits(LOW,KAXIS)) then
              myNeghLevel(16) = myNeghLevel(10)
              mynegh_del(16,:) = negh_del(10,:)
           else if (.not. notLowerJBoundary) then
              myNeghLevel(16) = myNeghLevel(10)
           else if (.not. notLowerKBoundary) then
              myNeghLevel(16) = myNeghLevel(4)
           end if

           if (notUpperJBoundary .and. notLowerKBoundary .and. j == blkLimits(HIGH,JAXIS) .and. k == blkLimits(LOW,KAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,LEFT_EDGE)) then
              myNeghLevel(17) = -1
           else if (notUpperJBoundary .and. notLowerKBoundary .and. j == blkLimits(HIGH,JAXIS) .and. k == blkLimits(LOW,KAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,LEFT_EDGE)) then
              myNeghLevel(17) = 1
           else if (notUpperJBoundary .and. j == blkLimits(HIGH,JAXIS) .and. k /= blkLimits(LOW,KAXIS)) then
              myNeghLevel(17) = myNeghLevel(5)
              mynegh_del(17,:) = negh_del(5,:)
           else if (notLowerKBoundary .and. j /= blkLimits(HIGH,JAXIS) .and. k == blkLimits(LOW,KAXIS)) then
              myNeghLevel(17) = myNeghLevel(10)
              mynegh_del(17,:) = negh_del(10,:)
           else if (.not. notUpperJBoundary) then
              myNeghLevel(17) = myNeghLevel(10)
           else if (.not. notLowerKBoundary) then
              myNeghLevel(17) = myNeghLevel(5)
           end if

           if (notLowerJBoundary .and. notUpperKBoundary .and. j == blkLimits(LOW,JAXIS) .and. k == blkLimits(HIGH,KAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,RIGHT_EDGE)) then
              myNeghLevel(18) = -1
           else if (notLowerJBoundary .and. notUpperKBoundary .and. j == blkLimits(LOW,JAXIS) .and. k == blkLimits(HIGH,KAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,LEFT_EDGE,RIGHT_EDGE)) then
              myNeghLevel(18) = 1
           else if (notLowerJBoundary .and. j == blkLimits(LOW,JAXIS) .and. k /= blkLimits(HIGH,KAXIS)) then
              myNeghLevel(18) = myNeghLevel(4)
              mynegh_del(18,:) = negh_del(4,:)
           else if (notUpperKBoundary .and. j /= blkLimits(LOW,JAXIS) .and. k == blkLimits(HIGH,KAXIS)) then
              myNeghLevel(18) = myNeghLevel(11)
              mynegh_del(18,:) = negh_del(11,:)
           else if (.not. notLowerJBoundary) then
              myNeghLevel(18) = myNeghLevel(11)
           else if (.not. notUpperKBoundary) then
              myNeghLevel(18) = myNeghLevel(4)
           end if

           if (notUpperJBoundary .and. notUpperKBoundary .and. j == blkLimits(HIGH,JAXIS) .and. k == blkLimits(HIGH,KAXIS) &
               .and. mylevel > gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,RIGHT_EDGE)) then
              myNeghLevel(19) = -1
           else if (notUpperJBoundary .and. notUpperKBoundary .and. j == blkLimits(HIGH,JAXIS) .and. k == blkLimits(HIGH,KAXIS) &
                    .and. mylevel < gr_hypreNeghLevels(lb,1+K1D,RIGHT_EDGE,RIGHT_EDGE)) then
              myNeghLevel(19) = 1
           else if (notUpperJBoundary .and. j == blkLimits(HIGH,JAXIS) .and. k /= blkLimits(HIGH,KAXIS)) then
              myNeghLevel(19) = myNeghLevel(5)
              mynegh_del(19,:) = negh_del(5,:)
           else if (notUpperKBoundary .and. j /= blkLimits(HIGH,JAXIS) .and. k == blkLimits(HIGH,KAXIS)) then
              myNeghLevel(19) = myNeghLevel(11)
              mynegh_del(19,:) = negh_del(11,:)
           else if (.not. notUpperJBoundary) then
              myNeghLevel(19) = myNeghLevel(11)
           else if (.not. notUpperKBoundary) then
              myNeghLevel(19) = myNeghLevel(5)
           end if
#endif
           !! Current cell dimensions
           dx = del(IAXIS)
           dy = del(JAXIS)
           dz = del(KAXIS)

           !! Get the slope limiter factors
           slimy = slfactors(ILO_FACE,1)
           slipy = slfactors(IHI_FACE,1)
           sljmx = slfactors(JLO_FACE,1)
           sljpx = slfactors(JHI_FACE,1)
#if NDIM == 3
           slimz = slfactors(ILO_FACE,2)
           slipz = slfactors(IHI_FACE,2)
           slkmx = slfactors(KLO_FACE,2)
           slkpx = slfactors(KHI_FACE,2)
           sljmz = slfactors(JLO_FACE,3)
           sljpz = slfactors(JHI_FACE,3)
           slkmy = slfactors(KLO_FACE,3)
           slkpy = slfactors(KHI_FACE,3)
#endif

           !! At F/C boundaries, values are stored using the hypre graph object
           !! Graph values must be assigned in order that graph entries were created
           !! So we assign face directions first, then diagonal directions (i.e., corners in 2D, edges in 3D)
           numGraph = 0

           !! i face quantities
           call zeroValues(ILO_FACE)
           call zeroValues(IHI_FACE)

           !! j face quantities
           call zeroValues(JLO_FACE)
           call zeroValues(JHI_FACE)

#if NDIM == 3
           !! k face quantities
           call zeroValues(KLO_FACE)
           call zeroValues(KHI_FACE)
#endif

 
           !! i-1,j,k
           if (notLowerIBoundary) then
              if ((notLowerJBoundary .and. myNeghLevel(4) <= 0) .or. (.not. notLowerJBoundary)) &
                 call myGetFaceValues(JLO_FACE)
              if ((notUpperJBoundary .and. myNeghLevel(5) <= 0) .or. (.not. notUpperJBoundary)) &
                 call myGetFaceValues(JHI_FACE)
#if NDIM == 3
              if ((notLowerKBoundary .and. myNeghLevel(10) <= 0) .or. (.not. notLowerKBoundary)) &
                 call myGetFaceValues(KLO_FACE)
              if ((notUpperKBoundary .and. myNeghLevel(11) <= 0) .or. (.not. notUpperKBoundary)) &
                 call myGetFaceValues(KHI_FACE)
#endif
              if (myNeghLevel(2) /= 0) then 
                 !! F/C BOUNDARY
                 numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(LEFT_EDGE,1+K2D,1+K3D) % numNegh    
                 do eachNegh = 1, numNegh                                                            
                    ii = nentries+eachNegh-1+numGraph
                    graph_value(1) = 0.0
                    if (myNeghLevel(2) > 0) then
                       !! we are on coarse cell, use fine cell area on fluxes
                       condimhx = xflux(eachNegh,i,j,k,1)
                       condimhy = xflux(eachNegh,i,j,k,2)
                       if (NDIM == 3) condimhz = xflux(eachNegh,i,j,k,3)
                       if (mod(eachNegh,2) /= 0) then
                          if (notLowerJBoundary .and. myNeghLevel(4) > 0) &    !! im negh <--> jm negh
                             condjmhx = yflux(eachNegh,i,j,k,1)                !! 1,3     <--> 1,3
                          graph_value(1) = graph_value(1) - theta*dt*(sljmx(3)*condjmhx/(0.75*dx) + (1./3.)*condimhy/(0.5*dy) &
                                                                      + (1./3.)*xflux(eachNegh+1,i,j,k,2)/(0.5*dy))  !! im negh 1,3 <--> im negh 2,4
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condimhy/mydel(JAXIS,2,6)
                       else
                          if (notUpperJBoundary .and. myNeghLevel(5) > 0) &    !! im negh <--> jp negh
                             condjphx = yflux(eachNegh-1,i,j+1,k,1)            !! 2,4     <--> 1,3
                          graph_value(1) = graph_value(1) + theta*dt*(sljpx(4)*condjphx/(0.75*dx) + (1./3.)*condimhy/(0.5*dy) &
                                                                      + (1./3.)*xflux(eachNegh-1,i,j,k,2)/(0.5*dy))  !! im negh 2,4 <--> im negh 1,3
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condimhy/mydel(JAXIS,8,2)
                       end if
#if NDIM == 3
                       if (eachNegh == 1 .or. eachNegh == 2) then              !! im  negh <--> km negh
                          if (notLowerKBoundary .and. myNeghLevel(10) > 0) &   !! 1,2      <--> 1,3
                             condkmhx = zflux(2*eachNegh-1,i,j,k,1)
                          graph_value(1) = graph_value(1) - theta*dt*(slkmx(4)*condkmhx/(0.75*dx) + (1./3.)*condimhz/(0.5*dz) &
                                                                      + (1./3.)*xflux(eachNegh+2,i,j,k,3)/(0.5*dz))  !! im negh 1,2 <--> im negh 3,4
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condimhz/mydel(KAXIS,2,12)
                       else
                          if (notUpperKBoundary .and. myNeghLevel(11) > 0) &   !! im negh <--> kp negh
                             condkphx = zflux(2*eachNegh-5,i,j,k+1,1)          !! 3,4     <--> 1,3
                          graph_value(1) = graph_value(1) + theta*dt*(slkpx(3)*condkphx/(0.75*dx) + (1./3.)*condimhz/(0.5*dz) &
                                                                      + (1./3.)*xflux(eachNegh-2,i,j,k,3)/(0.5*dz))  !! im negh 3,4 <--> im negh 1,2
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condimhz/mydel(KAXIS,13,2)
                       end if
#endif
                    else
                       !! we are on fine cell and looking at coarse block, use regular averaging.
                       call myGetFaceValues(ILO_FACE)
                       if (mod(j,2) /= 0) then
                          graph_value(1) = graph_value(1) + theta*dt*(0.5*condjphx - sljmx(3)*condjmhx)/(1.5*dx)
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condimhy/mydel(JAXIS,2,6)
                       else
                          graph_value(1) = graph_value(1) + theta*dt*(sljpx(4)*condjphx - 0.5*condjmhx)/(1.5*dx)
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condimhy/mydel(JAXIS,8,2)
                       end if
#if NDIM == 3
                       if (mod(k,2) /= 0) then
                          graph_value(1) = graph_value(1) + theta*dt*(0.5*condkphx - slkmx(4)*condkmhx)/(1.5*dx)
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condimhz/mydel(KAXIS,2,12)
                       else
                          graph_value(1) = graph_value(1) + theta*dt*(slkpx(3)*condkphx - 0.5*condkmhx)/(1.5*dx)
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condimhz/mydel(KAXIS,13,2)
                       end if
#endif
                    end if
                    graph_value(1) = graph_value(1) - theta*dt*condimhx/mydel(IAXIS,1,2)
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh                    
                 if (myNeghLevel(2) > 0) condimhx = sum(xflux(1:nFluxVars,i,j,k,1))
              else
                 !! STENCILED RELATIONSHIP
                 call myGetFaceValues(ILO_FACE)
                 if (notLowerJBoundary .and. myNeghLevel(4) > 0) then
                    condjmhx = yflux(1,i,j,k,1)
                    if (NDIM == 3) condjmhx = condjmhx + yflux(3,i,j,k,1)    !! jm negh 1 + 3
                 end if
                 if (notUpperJBoundary .and. myNeghLevel(5) > 0) then
                    condjphx = yflux(1,i,j+1,k,1)
                    if (NDIM == 3) condjphx = condjphx + yflux(3,i,j+1,k,1)  !! jp negh 1 + 3
                 end if
                 BoxVal(iter+1) = BoxVal(iter+1) - theta*dt*(condimhx + sljmx(3)*condjmhx - sljpx(4)*condjphx)/dx
                 if (notLowerJBoundary) then
                    BoxVal(iter+1) = BoxVal(iter+1) + theta*dt*slimy(3)*condimhy/mydel(JAXIS,2,6)
                    if (NDIM == 3 .and. myNeghLevel(6) > 0) BoxVal(iter+1) = BoxVal(iter+1) + &
                                                                             theta*dt*slimy(3)*condimhy/mydel(JAXIS,2,6)
                 end if
                 if (notUpperJBoundary) then
                    BoxVal(iter+1) = BoxVal(iter+1) - theta*dt*slimy(1)*condimhy/mydel(JAXIS,8,2) 
                    if (NDIM == 3 .and. myNeghLevel(8) > 0) BoxVal(iter+1) = BoxVal(iter+1) - &
                                                                             theta*dt*slimy(1)*condimhy/mydel(JAXIS,8,2) 
                 end if
#if NDIM == 3
                 if (notLowerKBoundary .and. myNeghLevel(10) > 0) &
                    condkmhx = zflux(1,i,j,k,1) + zflux(3,i,j,k,1)           !! km negh 1 + 3
                 if (notUpperKBoundary .and. myNeghLevel(11) > 0) &
                    condkphx = zflux(1,i,j,k+1,1) + zflux(3,i,j,k+1,1)       !! kp negh 1 + 3
                 BoxVal(iter+1) = BoxVal(iter+1) - theta*dt*(slkmx(4)*condkmhx - slkpx(3)*condkphx)/dx
                 if (notLowerKBoundary) then
                    BoxVal(iter+1) = BoxVal(iter+1) + theta*dt*slimz(4)*condimhz/mydel(KAXIS,2,12)
                    if (myNeghLevel(12) > 0) BoxVal(iter+1) = BoxVal(iter+1) + theta*dt*slimz(4)*condimhz/mydel(KAXIS,2,12)
                 end if
                 if (notUpperKBoundary) then
                    BoxVal(iter+1) = BoxVal(iter+1) - theta*dt*slimz(2)*condimhz/mydel(KAXIS,13,2)
                    if (myNeghLevel(13) > 0) BoxVal(iter+1) = BoxVal(iter+1) - theta*dt*slimz(2)*condimhz/mydel(KAXIS,13,2)
                 end if
#endif
              end if
           end if


           !! i+1,j,k
           if (notUpperIBoundary) then
              if ((notLowerJBoundary .and. myNeghLevel(4) <= 0) .or. (.not. notLowerJBoundary)) &
                 call myGetFaceValues(JLO_FACE)
              if ((notUpperJBoundary .and. myNeghLevel(5) <= 0) .or. (.not. notUpperJBoundary)) &
                 call myGetFaceValues(JHI_FACE)
#if NDIM == 3
              if ((notLowerKBoundary .and. myNeghLevel(10) <= 0) .or. (.not. notLowerKBoundary)) &
                 call myGetFaceValues(KLO_FACE)
              if ((notUpperKBoundary .and. myNeghLevel(11) <= 0) .or. (.not. notUpperKBoundary)) &
                 call myGetFaceValues(KHI_FACE)
#endif
              if (myNeghLevel(3) /= 0) then 
                 !! F/C BOUNDARY
                 numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(RIGHT_EDGE,1+K2D,1+K3D) % numNegh    
                 do eachNegh = 1, numNegh                                                            
                    ii = nentries+eachNegh-1+numGraph
                    graph_value(1) = 0.0
                    if (myNeghLevel(3) > 0) then
                       !! we are on coarse cell, use fine cell area on fluxes
                       condiphx = xflux(eachNegh,i+1,j,k,1)
                       condiphy = xflux(eachNegh,i+1,j,k,2)
                       if (NDIM == 3) condiphz = xflux(eachNegh,i+1,j,k,3)
                       if (mod(eachNegh,2) /= 0) then
                          if (notLowerJBoundary .and. myNeghLevel(4) > 0) &    !! ip negh <--> jm negh
                             condjmhx = yflux(eachNegh+1,i,j,k,1)              !! 1,3     <--> 2,4
                          graph_value(1) = graph_value(1) + theta*dt*(sljmx(1)*condjmhx/(0.75*dx) + (1./3.)*condiphy/(0.5*dy) & 
                                                                      + (1./3.)*xflux(eachNegh+1,i+1,j,k,2)/(0.5*dy))  !! ip negh 1,3 <--> ip negh 2,4
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condiphy/mydel(JAXIS,3,7)
                       else
                          if (notUpperJBoundary .and. myNeghLevel(5) > 0) &    !! ip negh <--> jp negh
                             condjphx = yflux(eachNegh,i,j+1,k,1)              !! 2,4     <--> 2,4
                          graph_value(1) = graph_value(1) - theta*dt*(sljpx(2)*condjphx/(0.75*dx) + (1./3.)*condiphy/(0.5*dy) &
                                                                      + (1./3.)*xflux(eachNegh-1,i+1,j,k,2)/(0.5*dy))  !! ip negh 2,4 <--> ip negh 1,3
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condiphy/mydel(JAXIS,9,3)
                       end if
#if NDIM == 3
                       if (eachNegh == 1 .or. eachNegh == 2) then
                          if (notLowerKBoundary .and. myNeghLevel(10) > 0) &    !! ip negh <--> km negh
                             condkmhx = zflux(2*eachNegh,i,j,k,1)               !! 1,2     <--> 2,4
                          graph_value(1) = graph_value(1) + theta*dt*(slkmx(2)*condkmhx/(0.75*dx) + (1./3.)*condiphz/(0.5*dz) &
                                                                      + (1./3.)*xflux(eachNegh+2,i+1,j,k,3)/(0.5*dz))  !! ip negh 1,2 <--> ip negh 3,4
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condiphz/mydel(KAXIS,3,14)
                       else
                          if (notUpperKBoundary .and. myNeghLevel(11) > 0) &    !! ip negh <--> kp negh
                             condkphx = zflux(2*eachNegh-4,i,j,k+1,1)           !! 3,4     <--> 2,4
                          graph_value(1) = graph_value(1) - theta*dt*(slkpx(1)*condkphx/(0.75*dx) + (1./3.)*condiphz/(0.5*dz) &
                                                                      + (1./3.)*xflux(eachNegh-2,i+1,j,k,3)/(0.5*dz))  !! ip negh 3,4 <--> ip negh 1,2
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condiphz/mydel(KAXIS,15,3)
                       end if
#endif
                    else
                       !! we are on fine cell and looking at coarse block, use regular averaging.
                       call myGetFaceValues(IHI_FACE)
                       if (mod(j,2) /= 0) then
                          graph_value(1) = graph_value(1) - theta*dt*(0.5*condjphx - sljmx(1)*condjmhx)/(1.5*dx)
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condiphy/mydel(JAXIS,3,7)
                       else
                          graph_value(1) = graph_value(1) - theta*dt*(sljpx(2)*condjphx - 0.5*condjmhx)/(1.5*dx)
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condiphy/mydel(JAXIS,9,3)
                       end if
#if NDIM == 3
                       if (mod(k,2) /= 0) then
                          graph_value(1) = graph_value(1) - theta*dt*(0.5*condkphx - slkmx(2)*condkmhx)/(1.5*dx)
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condiphz/mydel(KAXIS,3,14)
                       else
                          graph_value(1) = graph_value(1) - theta*dt*(slkpx(1)*condkphx - 0.5*condkmhx)/(1.5*dx)
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condiphz/mydel(KAXIS,15,3)
                       end if
#endif
                    end if
                    graph_value(1) = graph_value(1) - theta*dt*condiphx/mydel(IAXIS,3,1)
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh                    
                 if (myNeghLevel(3) > 0) condiphx = sum(xflux(1:nFluxVars,i+1,j,k,1))
              else
                 !! STENCILED RELATIONSHIP
                 call myGetFaceValues(IHI_FACE)
                 if (notLowerJBoundary .and. myNeghLevel(4) > 0) then
                    condjmhx = yflux(2,i,j,k,1)
                    if (NDIM == 3) condjmhx = condjmhx + yflux(4,i,j,k,1)    !! jm negh 2 + 4
                 end if
                 if (notUpperJBoundary .and. myNeghLevel(5) > 0) then
                    condjphx = yflux(2,i,j+1,k,1)
                    if (NDIM == 3) condjphx = condjphx + yflux(4,i,j+1,k,1)  !! jp negh 2 + 4
                 end if
                 BoxVal(iter+2) = BoxVal(iter+2) - theta*dt*(condiphx - sljmx(1)*condjmhx + sljpx(2)*condjphx)/dx 
                 if (notLowerJBoundary) then
                    BoxVal(iter+2) = BoxVal(iter+2) - theta*dt*slipy(4)*condiphy/mydel(JAXIS,3,7)
                    if (NDIM == 3 .and. myNeghLevel(7) > 0) BoxVal(iter+2) = BoxVal(iter+2) - &
                                                                             theta*dt*slipy(4)*condiphy/mydel(JAXIS,3,7)
                 end if
                 if (notUpperJBoundary) then
                    BoxVal(iter+2) = BoxVal(iter+2) + theta*dt*slipy(2)*condiphy/mydel(JAXIS,9,3)
                    if (NDIM == 3 .and. myNeghLevel(9) > 0) BoxVal(iter+2) = BoxVal(iter+2) + &
                                                                             theta*dt*slipy(2)*condiphy/mydel(JAXIS,9,3)
                 end if
#if NDIM == 3
                 if (notLowerKBoundary .and. myNeghLevel(10) > 0) &
                    condkmhx = zflux(2,i,j,k,1) + zflux(4,i,j,k,1)           !! km negh 2 + 4
                 if (notUpperKBoundary .and. myNeghLevel(11) > 0) &
                    condkphx = zflux(2,i,j,k+1,1) + zflux(4,i,j,k+1,1)       !! kp negh 2 + 4
                 BoxVal(iter+2) = BoxVal(iter+2) + theta*dt*(slkmx(2)*condkmhx - slkpx(1)*condkphx)/dx 
                 if (notLowerKBoundary) then
                    BoxVal(iter+2) = BoxVal(iter+2) - theta*dt*slipz(3)*condiphz/mydel(KAXIS,3,14)
                    if (myNeghLevel(14) > 0) BoxVal(iter+2) = BoxVal(iter+2) - theta*dt*slipz(3)*condiphz/mydel(KAXIS,3,14)
                 end if
                 if (notUpperKBoundary) then
                    BoxVal(iter+2) = BoxVal(iter+2) + theta*dt*slipz(1)*condiphz/mydel(KAXIS,15,3)
                    if (myNeghLevel(15) > 0) BoxVal(iter+2) = BoxVal(iter+2) + theta*dt*slipz(1)*condiphz/mydel(KAXIS,15,3)
                 end if
#endif
              end if
           end if


           !! i,j,k (altered isotropic i face terms)
           if (notLowerIBoundary) then
              BoxVal(iter) = BoxVal(iter) + theta*dt*(condimhx/mydel(IAXIS,1,2))
           end if
           if (notUpperIBoundary) then
              BoxVal(iter) = BoxVal(iter) + theta*dt*(condiphx/mydel(IAXIS,3,1))
           end if

           !! Make sure imh and iph values are defined on lower and upper i boundaries
           if (.not. notLowerIBoundary) then
              call myGetFaceValues(ILO_FACE)
           end if
           if (.not. notUpperIBoundary) then
              call myGetFaceValues(IHI_FACE)
           end if

           !! i,j,k (anisotropic transverse terms, ij-plane)
           if (notLowerIBoundary) then
              if (myNeghLevel(4) > 0) then
                 condjmhx = yflux(1,i,j,k,1)
                 if (NDIM == 3) condjmhx = condjmhx + yflux(3,i,j,k,1)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmx(3)*condjmhx - sljpx(4)*condjphx)/mydel(IAXIS,1,2)
                 if (NDIM == 3 .and. myNeghLevel(2) > 0) BoxVal(iter) = BoxVal(iter) - &
                                                                        theta*dt*sljpx(4)*condjphx/mydel(IAXIS,1,2)
              else if (myNeghLevel(5) > 0) then
                 condjphx = yflux(1,i,j+1,k,1)
                 if (NDIM == 3) condjphx = condjphx + yflux(3,i,j+1,k,1)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmx(3)*condjmhx - sljpx(4)*condjphx)/mydel(IAXIS,1,2)
                 if (NDIM == 3 .and. myNeghLevel(2) > 0) BoxVal(iter) = BoxVal(iter) + &
                                                                        theta*dt*sljmx(3)*condjmhx/mydel(IAXIS,1,2)
              else
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmx(3)*condjmhx - sljpx(4)*condjphx)/mydel(IAXIS,1,2)
                 if (NDIM == 3 .and. myNeghLevel(2) > 0) &
                    BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmx(3)*condjmhx - sljpx(4)*condjphx)/mydel(IAXIS,1,2)
              end if
           end if
           if (notUpperIBoundary) then
              if (myNeghLevel(4) > 0) then
                 condjmhx = yflux(2,i,j,k,1)
                 if (NDIM == 3) condjmhx = condjmhx + yflux(4,i,j,k,1)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmx(1)*condjmhx - sljpx(2)*condjphx)/mydel(IAXIS,3,1)
                 if (NDIM == 3 .and. myNeghLevel(3) > 0) BoxVal(iter) = BoxVal(iter) + &
                                                                        theta*dt*sljpx(2)*condjphx/mydel(IAXIS,3,1)
              else if (myNeghLevel(5) > 0) then
                 condjphx = yflux(2,i,j+1,k,1)
                 if (NDIM == 3) condjphx = condjphx + yflux(4,i,j+1,k,1)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmx(1)*condjmhx - sljpx(2)*condjphx)/mydel(IAXIS,3,1)
                 if (NDIM == 3 .and. myNeghLevel(3) > 0) BoxVal(iter) = BoxVal(iter) - &
                                                                        theta*dt*sljmx(1)*condjmhx/mydel(IAXIS,3,1)
              else
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmx(1)*condjmhx - sljpx(2)*condjphx)/mydel(IAXIS,3,1)
                 if (NDIM == 3 .and. myNeghLevel(3) > 0) &
                    BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmx(1)*condjmhx - sljpx(2)*condjphx)/mydel(IAXIS,3,1)
              end if
           end if
           if (notLowerJBoundary) then
              if (myNeghLevel(2) > 0) then
                 condimhy = xflux(1,i,j,k,2)
                 if (NDIM == 3) condimhy = condimhy + xflux(3,i,j,k,2)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slimy(4)*condimhy - slipy(3)*condiphy)/mydel(JAXIS,1,4)
                 if (NDIM == 3 .and. myNeghLevel(4) > 0) BoxVal(iter) = BoxVal(iter) - &
                                                                        theta*dt*slipy(3)*condiphy/mydel(JAXIS,1,4)
              else if (myNeghLevel(3) > 0) then
                 condiphy = xflux(1,i+1,j,k,2)
                 if (NDIM == 3) condiphy = condiphy + xflux(3,i+1,j,k,2)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slimy(4)*condimhy - slipy(3)*condiphy)/mydel(JAXIS,1,4)
                 if (NDIM == 3 .and. myNeghLevel(4) > 0) BoxVal(iter) = BoxVal(iter) + &
                                                                        theta*dt*slimy(4)*condimhy/mydel(JAXIS,1,4)
              else
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slimy(4)*condimhy - slipy(3)*condiphy)/mydel(JAXIS,1,4)
                 if (NDIM == 3 .and. myNeghLevel(4) > 0) &
                    BoxVal(iter) = BoxVal(iter) + theta*dt*(slimy(4)*condimhy - slipy(3)*condiphy)/mydel(JAXIS,1,4)
              end if
           end if
           if (notUpperJBoundary) then
              if (myNeghLevel(2) > 0) then
                 condimhy = xflux(2,i,j,k,2)
                 if (NDIM == 3) condimhy = condimhy + xflux(4,i,j,k,2)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slimy(2)*condimhy - slipy(1)*condiphy)/mydel(JAXIS,5,1)
                 if (NDIM == 3 .and. myNeghLevel(5) > 0) BoxVal(iter) = BoxVal(iter) + &
                                                                        theta*dt*slipy(1)*condiphy/mydel(JAXIS,5,1)
              else if (myNeghLevel(3) > 0) then
                 condiphy = xflux(2,i+1,j,k,2)
                 if (NDIM == 3) condiphy = condiphy + xflux(4,i+1,j,k,2)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slimy(2)*condimhy - slipy(1)*condiphy)/mydel(JAXIS,5,1)
                 if (NDIM == 3 .and. myNeghLevel(5) > 0) BoxVal(iter) = BoxVal(iter) - &
                                                                        theta*dt*slimy(2)*condimhy/mydel(JAXIS,5,1)
              else
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slimy(2)*condimhy - slipy(1)*condiphy)/mydel(JAXIS,5,1)
                 if (NDIM == 3 .and. myNeghLevel(5) > 0) &
                    BoxVal(iter) = BoxVal(iter) - theta*dt*(slimy(2)*condimhy - slipy(1)*condiphy)/mydel(JAXIS,5,1)
              end if
           end if

#if NDIM == 3
           !! i,j,k (anisotropic transverse terms, ki-plane)
           if (notLowerKBoundary) then
              if (myNeghLevel(2) > 0) then
                 condimhz = xflux(1,i,j,k,3) + xflux(2,i,j,k,3)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slimz(3)*condimhz - slipz(4)*condiphz)/mydel(KAXIS,1,10)
                 if (myNeghLevel(10) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*slipz(4)*condiphz/mydel(KAXIS,1,10)
              else if (myNeghLevel(3) > 0) then
                 condiphz = xflux(1,i+1,j,k,3) + xflux(2,i+1,j,k,3)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slimz(3)*condimhz - slipz(4)*condiphz)/mydel(KAXIS,1,10)
                 if (myNeghLevel(10) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*slimz(3)*condimhz/mydel(KAXIS,1,10)
              else
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slimz(3)*condimhz - slipz(4)*condiphz)/mydel(KAXIS,1,10)
                 if (myNeghLevel(10) > 0) &
                    BoxVal(iter) = BoxVal(iter) + theta*dt*(slimz(3)*condimhz - slipz(4)*condiphz)/mydel(KAXIS,1,10)
              end if
           end if
           if (notUpperKBoundary) then
              if (myNeghLevel(2) > 0) then
                 condimhz = xflux(3,i,j,k,3) + xflux(4,i,j,k,3)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slimz(1)*condimhz - slipz(2)*condiphz)/mydel(KAXIS,11,1)
                 if (myNeghLevel(11) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*slipz(2)*condiphz/mydel(KAXIS,11,1)
              else if (myNeghLevel(3) > 0) then
                 condiphz = xflux(3,i+1,j,k,3) + xflux(4,i+1,j,k,3)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slimz(1)*condimhz - slipz(2)*condiphz)/mydel(KAXIS,11,1)
                 if (myNeghLevel(11) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*slimz(1)*condimhz/mydel(KAXIS,11,1)
              else
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slimz(1)*condimhz - slipz(2)*condiphz)/mydel(KAXIS,11,1)
                 if (myNeghLevel(11) > 0) &
                    BoxVal(iter) = BoxVal(iter) - theta*dt*(slimz(1)*condimhz - slipz(2)*condiphz)/mydel(KAXIS,11,1)
              end if
           end if
           if (notLowerIBoundary) then
              if (myNeghLevel(10) > 0) then
                 condkmhx = zflux(1,i,j,k,1) + zflux(2,i,j,k,1)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmx(4)*condkmhx - slkpx(3)*condkphx)/mydel(IAXIS,1,2)
                 if (myNeghLevel(2) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*slkpx(3)*condkphx/mydel(IAXIS,1,2)
              else if (myNeghLevel(11) > 0) then
                 condkphx = zflux(1,i,j,k+1,1) + zflux(2,i,j,k+1,1)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmx(4)*condkmhx - slkpx(3)*condkphx)/mydel(IAXIS,1,2)
                 if (myNeghLevel(2) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*slkmx(4)*condkmhx/mydel(IAXIS,1,2)
              else
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmx(4)*condkmhx - slkpx(3)*condkphx)/mydel(IAXIS,1,2)
                 if (myNeghLevel(2) > 0) &
                    BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmx(4)*condkmhx - slkpx(3)*condkphx)/mydel(IAXIS,1,2)
              end if
           end if
           if (notUpperIBoundary) then
              if (myNeghLevel(10) > 0) then
                 condkmhx = zflux(3,i,j,k,1) + zflux(4,i,j,k,1)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmx(2)*condkmhx - slkpx(1)*condkphx)/mydel(IAXIS,3,1)
                 if (myNeghLevel(3) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*slkpx(1)*condkphx/mydel(IAXIS,3,1)
              else if (myNeghLevel(11) > 0) then
                 condkphx = zflux(3,i,j,k+1,1) + zflux(4,i,j,k+1,1)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmx(2)*condkmhx - slkpx(1)*condkphx)/mydel(IAXIS,3,1)
                 if (myNeghLevel(3) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*slkmx(2)*condkmhx/mydel(IAXIS,3,1)
              else
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmx(2)*condkmhx - slkpx(1)*condkphx)/mydel(IAXIS,3,1)
                 if (myNeghLevel(3) > 0) &
                    BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmx(2)*condkmhx - slkpx(1)*condkphx)/mydel(IAXIS,3,1)
              end if
           end if
#endif

           call zeroValues(ILO_FACE)
           call zeroValues(IHI_FACE)
           call zeroValues(JLO_FACE)
           call zeroValues(JHI_FACE)
#if NDIM == 3
           call zeroValues(KLO_FACE)
           call zeroValues(KHI_FACE)
#endif

           !! i,j-1,k
           if (notLowerJBoundary) then
              if ((notLowerIBoundary .and. myNeghLevel(2) <= 0) .or. (.not. notLowerIBoundary)) &
                 call myGetFaceValues(ILO_FACE)
              if ((notUpperIBoundary .and. myNeghLevel(3) <= 0) .or. (.not. notUpperIBoundary)) &
                 call myGetFaceValues(IHI_FACE)
#if NDIM == 3
              if ((notLowerKBoundary .and. myNeghLevel(10) <= 0) .or. (.not. notLowerKBoundary)) &
                 call myGetFaceValues(KLO_FACE)
              if ((notUpperKBoundary .and. myNeghLevel(11) <= 0) .or. (.not. notUpperKBoundary)) &
                 call myGetFaceValues(KHI_FACE)
#endif
              if (myNeghLevel(4) /= 0) then 
                 !! F/C BOUNDARY
                 numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(1+K1D,LEFT_EDGE,1+K3D) % numNegh    
                 do eachNegh = 1, numNegh                                                            
                    ii = nentries+eachNegh-1+numGraph
                    graph_value(1) = 0.0
                    if (myNeghLevel(4) > 0) then
                       !! we are on coarse cell, use fine cell area on fluxes
                       condjmhy = yflux(eachNegh,i,j,k,2)
                       condjmhx = yflux(eachNegh,i,j,k,1)
                       if (NDIM == 3) condjmhz = yflux(eachNegh,i,j,k,3)
                       if (mod(eachNegh,2) /= 0) then
                          if (notLowerIBoundary .and. myNeghLevel(2) > 0) &    !! jm negh <--> im negh
                             condimhy = xflux(eachNegh,i,j,k,2)                !! 1,3     <--> 1,3
                          graph_value(1) = graph_value(1) - theta*dt*(slimy(4)*condimhy/(0.75*dy) + (1./3.)*condjmhx/(0.5*dx) &
                                                                      + (1./3.)*yflux(eachNegh+1,i,j,k,1)/(0.5*dx))  !! jm negh 1,3 <--> jm negh 2,4
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjmhx/mydel(IAXIS,4,6)
                       else
                          if (notUpperIBoundary .and. myNeghLevel(3) > 0) &    !! jm negh <--> ip negh
                             condiphy = xflux(eachNegh-1,i+1,j,k,2)            !! 2,4     <--> 1,3
                          graph_value(1) = graph_value(1) + theta*dt*(slipy(3)*condiphy/(0.75*dy) + (1./3.)*condjmhx/(0.5*dx) &
                                                                      + (1./3.)*yflux(eachNegh-1,i,j,k,1)/(0.5*dx))  !! jm negh 2,4 <--> jm negh 1,3
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjmhx/mydel(IAXIS,7,4)
                       end if
#if NDIM == 3
                       if (eachNegh == 1 .or. eachNegh == 2) then
                          if (notLowerKBoundary .and. myNeghLevel(10) > 0) &    !! jm negh <--> km negh
                             condkmhy = zflux(eachNegh,i,j,k,2)                 !! 1,2     <--> 1,2
                          graph_value(1) = graph_value(1) - theta*dt*(slkmy(3)*condkmhy/(0.75*dy) + (1./3.)*condjmhz/(0.5*dz) &
                                                                    + (1./3.)*yflux(eachNegh+2,i,j,k,3)/(0.5*dz))  !! jm negh 1,2 <--> jm negh 3,4
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjmhz/mydel(KAXIS,4,16)
                       else
                          if (notUpperKBoundary .and. myNeghLevel(11) > 0) &    !! jm negh <--> kp negh
                             condkphy = zflux(eachNegh-2,i,j,k+1,2)             !! 3,4     <--> 1,2
                          graph_value(1) = graph_value(1) + theta*dt*(slkpy(4)*condkphy/(0.75*dy) + (1./3.)*condjmhz/(0.5*dz) &
                                                                      + (1./3.)*yflux(eachNegh-2,i,j,k,3)/(0.5*dz))  !! jm negh 3,4 <--> jm negh 1,2
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjmhz/mydel(KAXIS,18,4)
                       end if
#endif
                    else
                       !! we are on fine cell and looking at coarse block, use regular averaging.
                       call myGetFaceValues(JLO_FACE)
                       if (mod(i,2) /= 0) then
                          graph_value(1) = graph_value(1) + theta*dt*(0.5*condiphy - slimy(4)*condimhy)/(1.5*dy)
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjmhx/mydel(IAXIS,4,6)
                       else
                          graph_value(1) = graph_value(1) + theta*dt*(slipy(3)*condiphy - 0.5*condimhy)/(1.5*dy)
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjmhx/mydel(IAXIS,7,4)
                       end if
#if NDIM == 3
                       if (mod(k,2) /= 0) then
                          graph_value(1) = graph_value(1) + theta*dt*(0.5*condkphy - slkmy(3)*condkmhy)/(1.5*dy)
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjmhz/mydel(KAXIS,4,16)
                       else
                          graph_value(1) = graph_value(1) + theta*dt*(slkpy(4)*condkphy - 0.5*condkmhy)/(1.5*dy)
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjmhz/mydel(KAXIS,18,4)
                       end if
#endif
                    end if
                    graph_value(1) = graph_value(1) - theta*dt*condjmhy/mydel(JAXIS,1,4)
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh                    
                 if (myNeghLevel(4) > 0) condjmhy = sum(yflux(1:nFluxVars,i,j,k,2))
              else
                 !! STENCILED RELATIONSHIP
                 call myGetFaceValues(JLO_FACE)
                 if (notLowerIBoundary .and. myNeghLevel(2) > 0) then
                    condimhy = xflux(1,i,j,k,2)
                    if (NDIM == 3) condimhy = condimhy + xflux(3,i,j,k,2)    !! im negh 1 + 3
                 end if
                 if (notUpperIBoundary .and. myNeghLevel(3) > 0) then
                    condiphy = xflux(1,i+1,j,k,2)
                    if (NDIM == 3) condiphy = condiphy + xflux(3,i+1,j,k,2)  !! ip negh 1 + 3
                 end if
                 BoxVal(iter+3) = BoxVal(iter+3) - theta*dt*(condjmhy + slimy(4)*condimhy - slipy(3)*condiphy)/dy
                 if (notLowerIBoundary) then
                    BoxVal(iter+3) = BoxVal(iter+3) + theta*dt*sljmx(4)*condjmhx/mydel(IAXIS,4,6)
                    if (NDIM == 3 .and. myNeghLevel(6) > 0) BoxVal(iter+3) = BoxVal(iter+3) + &
                                                                             theta*dt*sljmx(4)*condjmhx/mydel(IAXIS,4,6)
                 end if
                 if (notUpperIBoundary) then
                    BoxVal(iter+3) = BoxVal(iter+3) - theta*dt*sljmx(2)*condjmhx/mydel(IAXIS,7,4)
                    if (NDIM == 3 .and. myNeghLevel(7) > 0) BoxVal(iter+3) = BoxVal(iter+3) - &
                                                                             theta*dt*sljmx(2)*condjmhx/mydel(IAXIS,7,4)
                 end if
#if NDIM == 3
                 if (notLowerKBoundary .and. myNeghLevel(10) > 0) &
                    condkmhy = zflux(1,i,j,k,2) + zflux(2,i,j,k,2)           !! km negh 1 + 2
                 if (notUpperKBoundary .and. myNeghLevel(11) > 0) &
                    condkphy = zflux(1,i,j,k+1,2) + zflux(2,i,j,k+1,2)       !! kp negh 1 + 2
                 BoxVal(iter+3) = BoxVal(iter+3) - theta*dt*(slkmy(3)*condkmhy - slkpy(4)*condkphy)/dy
                 if (notLowerKBoundary) then
                    BoxVal(iter+3) = BoxVal(iter+3) + theta*dt*sljmz(3)*condjmhz/mydel(KAXIS,4,16)
                    if (myNeghLevel(16) > 0) BoxVal(iter+3) = BoxVal(iter+3) + theta*dt*sljmz(3)*condjmhz/mydel(KAXIS,4,16)
                 end if
                 if (notUpperKBoundary) then
                    BoxVal(iter+3) = BoxVal(iter+3) - theta*dt*sljmz(1)*condjmhz/mydel(KAXIS,18,4)
                    if (myNeghLevel(18) > 0) BoxVal(iter+3) = BoxVal(iter+3) - theta*dt*sljmz(1)*condjmhz/mydel(KAXIS,18,4)
                 end if
#endif
              end if
           end if


           !! i,j+1,k
           if (notUpperJBoundary) then
              if ((notLowerIBoundary .and. myNeghLevel(2) <= 0) .or. (.not. notLowerIBoundary)) &
                 call myGetFaceValues(ILO_FACE)
              if ((notUpperIBoundary .and. myNeghLevel(3) <= 0) .or. (.not. notUpperIBoundary)) &
                 call myGetFaceValues(IHI_FACE)
#if NDIM == 3
              if ((notLowerKBoundary .and. myNeghLevel(10) <= 0) .or. (.not. notLowerKBoundary)) &
                 call myGetFaceValues(KLO_FACE)
              if ((notUpperKBoundary .and. myNeghLevel(11) <= 0) .or. (.not. notUpperKBoundary)) &
                 call myGetFaceValues(KHI_FACE)
#endif
              if (myNeghLevel(5) /= 0) then 
                 !! F/C BOUNDARY
                 numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(1+K1D,RIGHT_EDGE,1+K3D) % numNegh    
                 do eachNegh = 1, numNegh                                                            
                    ii = nentries+eachNegh-1+numGraph
                    graph_value(1) = 0.0
                    if (myNeghLevel(5) > 0) then
                       !! we are on coarse cell, use fine cell area on fluxes
                       condjphy = yflux(eachNegh,i,j+1,k,2)
                       condjphx = yflux(eachNegh,i,j+1,k,1)
                       if (NDIM == 3) condjphz = yflux(eachNegh,i,j+1,k,3)
                       if (mod(eachNegh,2) /= 0) then
                          if (notLowerIBoundary .and. myNeghLevel(2) > 0) &    !! jp negh <--> im negh
                             condimhy = xflux(eachNegh+1,i,j,k,2)              !! 1,3     <--> 2,4
                          graph_value(1) = graph_value(1) + theta*dt*(slimy(2)*condimhy/(0.75*dy) + (1./3.)*condjphx/(0.5*dx) &
                                                                      + (1./3.)*yflux(eachNegh+1,i,j+1,k,1)/(0.5*dx))  !! jp negh 1,3 <--> jp negh 2,4
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjphx/mydel(IAXIS,5,8)
                       else
                          if (notUpperIBoundary .and. myNeghLevel(3) > 0) &    !! jp negh <--> ip negh
                             condiphy = xflux(eachNegh,i+1,j,k,2)              !! 2,4     <--> 2,4
                          graph_value(1) = graph_value(1) - theta*dt*(slipy(1)*condiphy/(0.75*dy) + (1./3.)*condjphx/(0.5*dx) &
                                                                      + (1./3.)*yflux(eachNegh-1,i,j+1,k,1)/(0.5*dx))  !! jp negh 2,4 <--> jp negh 1,3
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjphx/mydel(IAXIS,9,5)
                       end if
#if NDIM == 3
                       if (eachNegh == 1 .or. eachNegh == 2) then
                          if (notLowerKBoundary .and. myNeghLevel(10) > 0) &    !! jp negh <--> km negh
                             condkmhy = zflux(eachNegh+1,i,j,k,2)               !! 1,2     <--> 3,4
                          graph_value(1) = graph_value(1) + theta*dt*(slkmy(1)*condkmhy/(0.75*dy) + (1./3.)*condjphz/(0.5*dz) &
                                                                      + (1./3.)*yflux(eachNegh+2,i,j+1,k,3)/(0.5*dz))  !! jp negh 1,2 <--> jp negh 3,4
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjphz/mydel(KAXIS,5,17)
                       else
                          if (notUpperKBoundary .and. myNeghLevel(11) > 0) &    !! jp negh <--> kp negh
                             condkphy = zflux(eachNegh,i,j,k+1,2)               !! 3,4     <--> 3,4
                          graph_value(1) = graph_value(1) - theta*dt*(slkpy(2)*condkphy/(0.75*dy) + (1./3.)*condjphz/(0.5*dz) &
                                                                      + (1./3.)*yflux(eachNegh-2,i,j+1,k,3)/(0.5*dz))  !! jp negh 3,4 <--> jp negh 1,2
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjphz/mydel(KAXIS,19,5)
                       end if
#endif
                    else
                       !! we are on fine cell and looking at coarse block, use regular averaging.
                       call myGetFaceValues(JHI_FACE)
                       if (mod(i,2) /= 0) then
                          graph_value(1) = graph_value(1) - theta*dt*(0.5*condiphy - slimy(2)*condimhy)/(1.5*dy)
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjphx/mydel(IAXIS,5,8)
                       else
                          graph_value(1) = graph_value(1) - theta*dt*(slipy(1)*condiphy - 0.5*condimhy)/(1.5*dy)
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjphx/mydel(IAXIS,9,5)
                       end if
#if NDIM == 3
                       if (mod(k,2) /= 0) then
                          graph_value(1) = graph_value(1) - theta*dt*(0.5*condkphy - slkmy(1)*condkmhy)/(1.5*dy)
                          if (notLowerKBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condjphz/mydel(KAXIS,5,17)
                       else
                          graph_value(1) = graph_value(1) - theta*dt*(slkpy(2)*condkphy - 0.5*condkmhy)/(1.5*dy)
                          if (notUpperKBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condjphz/mydel(KAXIS,19,5)
                       end if
#endif
                    end if
                    graph_value(1) = graph_value(1) - theta*dt*condjphy/mydel(JAXIS,5,1)
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh                    
                 if (myNeghLevel(5) > 0) condjphy = sum(yflux(1:nFluxVars,i,j+1,k,2))
              else
                 !! STENCILED RELATIONSHIP
                 call myGetFaceValues(JHI_FACE)
                 if (notLowerIBoundary .and. myNeghLevel(2) > 0) then
                    condimhy = xflux(2,i,j,k,2)
                    if (NDIM == 3) condimhy = condimhy + xflux(4,i,j,k,2)    !! im negh 2 + 4
                 end if
                 if (notUpperIBoundary .and. myNeghLevel(3) > 0) then
                    condiphy = xflux(2,i+1,j,k,2)
                    if (NDIM == 3) condiphy = condiphy + xflux(4,i+1,j,k,2)  !! ip negh 2 + 4
                 end if
                 BoxVal(iter+4) = BoxVal(iter+4) - theta*dt*(condjphy - slimy(2)*condimhy + slipy(1)*condiphy)/dy 
                 if (notLowerIBoundary) then
                    BoxVal(iter+4) = BoxVal(iter+4) - theta*dt*sljpx(3)*condjphx/mydel(IAXIS,5,8)
                    if (NDIM == 3 .and. myNeghLevel(8) > 0) BoxVal(iter+4) = BoxVal(iter+4) - &
                                                                             theta*dt*sljpx(3)*condjphx/mydel(IAXIS,5,8)
                 end if
                 if (notUpperIBoundary) then
                    BoxVal(iter+4) = BoxVal(iter+4) + theta*dt*sljpx(1)*condjphx/mydel(IAXIS,9,5)
                    if (NDIM == 3 .and. myNeghLevel(9) > 0) BoxVal(iter+4) = BoxVal(iter+4) + &
                                                                             theta*dt*sljpx(1)*condjphx/mydel(IAXIS,9,5)
                 end if
#if NDIM == 3
                 if (notLowerKBoundary .and. myNeghLevel(10) > 0) &
                    condkmhy = zflux(3,i,j,k,2) + zflux(4,i,j,k,2)           !! km negh 3 + 4
                 if (notUpperKBoundary .and. myNeghLevel(11) > 0) &
                    condkphy = zflux(3,i,j,k+1,2) + zflux(4,i,j,k+1,2)       !! kp negh 3 + 4
                 BoxVal(iter+4) = BoxVal(iter+4) + theta*dt*(slkmy(1)*condkmhy - slkpy(2)*condkphy)/dy
                 if (notLowerKBoundary) then
                    BoxVal(iter+4) = BoxVal(iter+4) - theta*dt*sljpz(4)*condjphz/mydel(KAXIS,5,17)
                    if (myNeghLevel(17) > 0) BoxVal(iter+4) = BoxVal(iter+4) - theta*dt*sljpz(4)*condjphz/mydel(KAXIS,5,17)
                 end if
                 if (notUpperKBoundary) then
                    BoxVal(iter+4) = BoxVal(iter+4) + theta*dt*sljpz(2)*condjphz/mydel(KAXIS,19,5)
                    if (myNeghLevel(19) > 0) BoxVal(iter+4) = BoxVal(iter+4) + theta*dt*sljpz(2)*condjphz/mydel(KAXIS,19,5)
                 end if
#endif
              end if
           end if


           !! i,j,k (altered isotropic j face terms)
           if (notLowerJBoundary) then
              BoxVal(iter) = BoxVal(iter) + theta*dt*(condjmhy/mydel(JAXIS,1,4))
           end if
           if (notUpperJBoundary) then
              BoxVal(iter) = BoxVal(iter) + theta*dt*(condjphy/mydel(JAXIS,5,1))
           end if


#if NDIM == 3
           call zeroValues(ILO_FACE)
           call zeroValues(IHI_FACE)
           call zeroValues(JLO_FACE)
           call zeroValues(JHI_FACE)
           call zeroValues(KLO_FACE)
           call zeroValues(KHI_FACE)

           !! i,j,k-1
           if (notLowerKBoundary) then
              if ((notLowerIBoundary .and. myNeghLevel(2) <= 0) .or. (.not. notLowerIBoundary)) &
                 call myGetFaceValues(ILO_FACE)
              if ((notUpperIBoundary .and. myNeghLevel(3) <= 0) .or. (.not. notUpperIBoundary)) &
                 call myGetFaceValues(IHI_FACE)
              if ((notLowerJBoundary .and. myNeghLevel(4) <= 0) .or. (.not. notLowerJBoundary)) &
                 call myGetFaceValues(JLO_FACE)
              if ((notUpperJBoundary .and. myNeghLevel(5) <= 0) .or. (.not. notUpperJBoundary)) &
                 call myGetFaceValues(JHI_FACE)
              if (myNeghLevel(10) /= 0) then 
                 !! F/C BOUNDARY
                 numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(1+K1D,1+K2D,LEFT_EDGE) % numNegh 
                 do eachNegh = 1, numNegh                                                            
                    ii = nentries+eachNegh-1+numGraph
                    graph_value(1) = 0.0
                    if (myNeghLevel(10) > 0) then
                       !! we are on coarse cell, use fine cell area on fluxes
                       condkmhx = zflux(eachNegh,i,j,k,1)
                       condkmhy = zflux(eachNegh,i,j,k,2)
                       condkmhz = zflux(eachNegh,i,j,k,3)
                       if (mod(eachNegh,2) /= 0) then
                          if (notLowerIBoundary .and. myNeghLevel(2) > 0) &    !! km negh <--> im negh
                             condimhz = xflux((eachNegh+1)/2,i,j,k,3)          !! 1,3     <--> 1,2
                          graph_value(1) = graph_value(1) - theta*dt*(slimz(3)*condimhz/(0.75*dz) + (1./3.)*condkmhx/(0.5*dx) &
                                                                      + (1./3.)*zflux(eachNegh+1,i,j,k,1)/(0.5*dx))  !! km negh 1,3 <--> km negh 2,4
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkmhx/mydel(IAXIS,10,12)
                       else
                          if (notUpperIBoundary .and. myNeghLevel(3) > 0) &    !! km negh <--> ip negh
                             condiphz = xflux(eachNegh/2,i+1,j,k,3)            !! 2,4     <--> 1,2
                          graph_value(1) = graph_value(1) + theta*dt*(slipz(4)*condiphz/(0.75*dz) + (1./3.)*condkmhx/(0.5*dx) &
                                                                      + (1./3.)*zflux(eachNegh-1,i,j,k,1)/(0.5*dx))  !! km negh 2,4 <--> km negh 1,3
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkmhx/mydel(IAXIS,14,10)
                       end if
                       if (eachNegh == 1 .or. eachNegh == 2) then
                          if (notLowerJBoundary .and. myNeghLevel(4) > 0) &    !! km negh <--> jm negh
                             condjmhz = yflux(eachNegh,i,j,k,3)                !! 1,2     <--> 1,2
                          graph_value(1) = graph_value(1) - theta*dt*(sljmz(4)*condjmhz/(0.75*dz) + (1./3.)*condkmhy/(0.5*dy) &
                                                                      + (1./3.)*zflux(eachNegh+2,i,j,k,2)/(0.5*dy))  !! km negh 1,2 <--> km negh 3,4
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkmhy/mydel(JAXIS,10,16)
                       else
                          if (notUpperJBoundary .and. myNeghLevel(5) > 0) &    !! km negh <--> jp negh
                             condjphz = yflux(eachNegh-2,i,j+1,k,3)            !! 3,4     <--> 1,2
                          graph_value(1) = graph_value(1) + theta*dt*(sljpz(3)*condjphz/(0.75*dz) + (1./3.)*condkmhy/(0.5*dy) &
                                                                      + (1./3.)*zflux(eachNegh-2,i,j,k,2)/(0.5*dy))  !! km negh 3,4 <--> km negh 1,2
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkmhy/mydel(JAXIS,17,10)
                       end if
                    else
                       !! we are on fine cell and looking at coarse block, use regular averaging.
                       call myGetFaceValues(KLO_FACE)
                       if (mod(i,2) /= 0) then
                          graph_value(1) = graph_value(1) + theta*dt*(0.5*condiphz - slimz(3)*condimhz)/(1.5*dz)
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkmhx/mydel(IAXIS,10,12)
                       else
                          graph_value(1) = graph_value(1) + theta*dt*(slipz(4)*condiphz - 0.5*condimhz)/(1.5*dz)
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkmhx/mydel(IAXIS,14,10)
                       end if
                       if (mod(j,2) /= 0) then
                          graph_value(1) = graph_value(1) + theta*dt*(0.5*condjphz - sljmz(4)*condjmhz)/(1.5*dz)
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkmhy/mydel(JAXIS,10,16)
                       else
                          graph_value(1) = graph_value(1) + theta*dt*(sljpz(3)*condjphz - 0.5*condjmhz)/(1.5*dz)
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkmhy/mydel(JAXIS,17,10)
                       end if
                    end if
                    graph_value(1) = graph_value(1) - theta*dt*condkmhz/mydel(KAXIS,1,10)
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh                    
                 if (myNeghLevel(10) > 0) condkmhz = sum(zflux(1:nFluxVars,i,j,k,3))
              else
                 !! STENCILED RELATIONSHIP
                 call myGetFaceValues(KLO_FACE)
                 if (notLowerIBoundary .and. myNeghLevel(2) > 0) &
                    condimhz = xflux(1,i,j,k,3) + xflux(2,i,j,k,3)      !! im negh 1 + 2
                 if (notUpperIBoundary .and. myNeghLevel(3) > 0) &
                    condiphz = xflux(1,i+1,j,k,3) + xflux(2,i+1,j,k,3)  !! ip negh 1 + 2
                 if (notLowerJBoundary .and. myNeghLevel(4) > 0) &
                    condjmhz = yflux(1,i,j,k,3) + yflux(2,i,j,k,3)      !! jm negh 1 + 2
                 if (notUpperJBoundary .and. myNeghLevel(5) > 0) &
                    condjphz = yflux(1,i,j+1,k,3) + yflux(2,i,j+1,k,3)  !! jp negh 1 + 2
                 BoxVal(iter+9) = BoxVal(iter+9) - theta*dt*(condkmhz + slimz(3)*condimhz - slipz(4)*condiphz &
                                                                      + sljmz(4)*condjmhz - sljpz(3)*condjphz)/dz
                 if (notLowerIBoundary) then
                    BoxVal(iter+9) = BoxVal(iter+9) + theta*dt*slkmx(3)*condkmhx/mydel(IAXIS,10,12)
                    if (myNeghLevel(12) > 0) BoxVal(iter+9) = BoxVal(iter+9) + theta*dt*slkmx(3)*condkmhx/mydel(IAXIS,10,12)
                 end if
                 if (notUpperIBoundary) then 
                    BoxVal(iter+9) = BoxVal(iter+9) - theta*dt*slkmx(1)*condkmhx/mydel(IAXIS,14,10)
                    if (myNeghLevel(14) > 0) BoxVal(iter+9) = BoxVal(iter+9) - theta*dt*slkmx(1)*condkmhx/mydel(IAXIS,14,10)
                 end if
                 if (notLowerJBoundary) then
                    BoxVal(iter+9) = BoxVal(iter+9) + theta*dt*slkmy(4)*condkmhy/mydel(JAXIS,10,16)
                    if (myNeghLevel(16) > 0) BoxVal(iter+9) = BoxVal(iter+9) + theta*dt*slkmy(4)*condkmhy/mydel(JAXIS,10,16)
                 end if
                 if (notUpperJBoundary) then
                    BoxVal(iter+9) = BoxVal(iter+9) - theta*dt*slkmy(2)*condkmhy/mydel(JAXIS,17,10)
                    if (myNeghLevel(17) > 0) BoxVal(iter+9) = BoxVal(iter+9) - theta*dt*slkmy(2)*condkmhy/mydel(JAXIS,17,10)
                 end if
              end if
           end if


           !! i,j,k+1
           if (notUpperKBoundary) then
              if ((notLowerIBoundary .and. myNeghLevel(2) <= 0) .or. (.not. notLowerIBoundary)) &
                 call myGetFaceValues(ILO_FACE)
              if ((notUpperIBoundary .and. myNeghLevel(3) <= 0) .or. (.not. notUpperIBoundary)) &
                 call myGetFaceValues(IHI_FACE)
              if ((notLowerJBoundary .and. myNeghLevel(4) <= 0) .or. (.not. notLowerJBoundary)) &
                 call myGetFaceValues(JLO_FACE)
              if ((notUpperJBoundary .and. myNeghLevel(5) <= 0) .or. (.not. notUpperJBoundary)) &
                 call myGetFaceValues(JHI_FACE)
              if (myNeghLevel(11) /= 0) then 
                 !! F/C BOUNDARY
                 numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(1+K1D,1+K2D,RIGHT_EDGE) % numNegh 
                 do eachNegh = 1, numNegh                                                            
                    ii = nentries+eachNegh-1+numGraph
                    graph_value(1) = 0.0
                    if (myNeghLevel(11) > 0) then
                       !! we are on coarse cell, use fine cell area on fluxes
                       condkphx = zflux(eachNegh,i,j,k+1,1)
                       condkphy = zflux(eachNegh,i,j,k+1,2)
                       condkphz = zflux(eachNegh,i,j,k+1,3)
                       if (mod(eachNegh,2) /= 0) then
                          if (notLowerIBoundary .and. myNeghLevel(2) > 0) &    !! kp negh <--> im negh
                             condimhz = xflux((eachNegh+5)/2,i,j,k,3)          !! 1,3     <--> 3,4
                          graph_value(1) = graph_value(1) + theta*dt*(slimz(1)*condimhz/(0.75*dz) + (1./3.)*condkphx/(0.5*dx) &
                                                                      + (1./3.)*zflux(eachNegh+1,i,j,k+1,1)/(0.5*dx))  !! kp negh 1,3 <--> kp negh 2,4
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkphx/mydel(IAXIS,11,13)
                       else
                          if (notUpperIBoundary .and. myNeghLevel(3) > 0) &    !! kp negh <--> ip negh
                             condiphz = xflux(eachNegh/2+2,i+1,j,k,3)          !! 2,4     <--> 3,4
                          graph_value(1) = graph_value(1) - theta*dt*(slipz(2)*condiphz/(0.75*dz) + (1./3.)*condkphx/(0.5*dx) &
                                                                      + (1./3.)*zflux(eachNegh-1,i,j,k+1,1)/(0.5*dx))  !! kp negh 2,4 <--> kp negh 1,3
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkphx/mydel(IAXIS,15,11)
                       end if
                       if (eachNegh == 1 .or. eachNegh == 2) then
                          if (notLowerJBoundary .and. myNeghLevel(4) > 0) &    !! kp negh <--> jm negh
                             condjmhz = yflux(eachNegh+2,i,j,k,3)              !! 1,2     <--> 3,4
                          graph_value(1) = graph_value(1) + theta*dt*(sljmz(2)*condjmhz/(0.75*dz) + (1./3.)*condkphy/(0.5*dy) &
                                                                      + (1./3.)*zflux(eachNegh+2,i,j,k+1,2)/(0.5*dy))  !! kp negh 1,2 <--> kp negh 3,4
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkphy/mydel(JAXIS,11,18)
                       else
                          if (notUpperJBoundary .and. myNeghLevel(5) > 0) &    !! kp negh <--> jp negh
                             condjphz = yflux(eachNegh,i,j+1,k,3)              !! 3,4     <--> 3,4
                          graph_value(1) = graph_value(1) - theta*dt*(sljpz(1)*condjphz/(0.75*dz) + (1./3.)*condkphy/(0.5*dy) &
                                                                      + (1./3.)*zflux(eachNegh-2,i,j,k+1,2)/(0.5*dy))  !! kp negh 3,4 <--> kp negh 1,2
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkphy/mydel(JAXIS,19,11)
                       end if
                    else
                       !! we are on fine cell and looking at coarse block, use regular averaging.
                       call myGetFaceValues(KHI_FACE)
                       if (mod(i,2) /= 0) then
                          graph_value(1) = graph_value(1) - theta*dt*(0.5*condiphz - slimz(1)*condimhz)/(1.5*dz)
                          if (notLowerIBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkphx/mydel(IAXIS,11,13)
                       else
                          graph_value(1) = graph_value(1) - theta*dt*(slipz(2)*condiphz - 0.5*condimhz)/(1.5*dz)
                          if (notUpperIBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkphx/mydel(IAXIS,15,11)
                       end if
                       if (mod(j,2) /= 0) then
                          graph_value(1) = graph_value(1) - theta*dt*(0.5*condjphz - sljmz(2)*condjmhz)/(1.5*dz)
                          if (notLowerJBoundary) graph_value(1) = graph_value(1) - theta*dt*(1./3.)*condkphy/mydel(JAXIS,11,18)
                       else
                          graph_value(1) = graph_value(1) - theta*dt*(sljpz(1)*condjphz - 0.5*condjmhz)/(1.5*dz)
                          if (notUpperJBoundary) graph_value(1) = graph_value(1) + theta*dt*(1./3.)*condkphy/mydel(JAXIS,19,11)
                       end if
                    end if
                    graph_value(1) = graph_value(1) - theta*dt*condkphz/mydel(KAXIS,11,1)
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh                    
                 if (myNeghLevel(11) > 0) condkphz = sum(zflux(1:nFluxVars,i,j,k+1,3))
              else
                 !! STENCILED RELATIONSHIP
                 call myGetFaceValues(KHI_FACE)
                 if (notLowerIBoundary .and. myNeghLevel(2) > 0) &
                    condimhz = xflux(3,i,j,k,3) + xflux(4,i,j,k,3)      !! im negh 3 + 4
                 if (notUpperIBoundary .and. myNeghLevel(3) > 0) &
                    condiphz = xflux(3,i+1,j,k,3) + xflux(4,i+1,j,k,3)  !! ip negh 3 + 4
                 if (notLowerJBoundary .and. myNeghLevel(4) > 0) &
                    condjmhz = yflux(3,i,j,k,3) + yflux(4,i,j,k,3)      !! jm negh 3 + 4
                 if (notUpperJBoundary .and. myNeghLevel(5) > 0) &
                    condjphz = yflux(3,i,j+1,k,3) + yflux(4,i,j+1,k,3)  !! jp negh 3 + 4
                 BoxVal(iter+10) = BoxVal(iter+10) - theta*dt*(condkphz - slimz(1)*condimhz + slipz(2)*condiphz &
                                                                        - sljmz(2)*condjmhz + sljpz(1)*condjphz)/dz
                 if (notLowerIBoundary) then
                    BoxVal(iter+10) = BoxVal(iter+10) - theta*dt*slkpx(4)*condkphx/mydel(IAXIS,11,13)
                    if (myNeghLevel(13) > 0) BoxVal(iter+10) = BoxVal(iter+10) - theta*dt*slkpx(4)*condkphx/mydel(IAXIS,11,13)
                 end if
                 if (notUpperIBoundary) then
                    BoxVal(iter+10) = BoxVal(iter+10) + theta*dt*slkpx(2)*condkphx/mydel(IAXIS,15,11)
                    if (myNeghLevel(15) > 0) BoxVal(iter+10) = BoxVal(iter+10) + theta*dt*slkpx(2)*condkphx/mydel(IAXIS,15,11)
                 end if
                 if (notLowerJBoundary) then
                    BoxVal(iter+10) = BoxVal(iter+10) - theta*dt*slkpy(3)*condkphy/mydel(JAXIS,11,18)
                    if (myNeghLevel(18) > 0) BoxVal(iter+10) = BoxVal(iter+10) - theta*dt*slkpy(3)*condkphy/mydel(JAXIS,11,18)
                 end if
                 if (notUpperJBoundary) then
                    BoxVal(iter+10) = BoxVal(iter+10) + theta*dt*slkpy(1)*condkphy/mydel(JAXIS,19,11)
                    if (myNeghLevel(19) > 0) BoxVal(iter+10) = BoxVal(iter+10) + theta*dt*slkpy(1)*condkphy/mydel(JAXIS,19,11)
                 end if
              end if
           end if


           !! i,j,k (altered isotropic k face terms)
           if (notLowerKBoundary) then
              BoxVal(iter) = BoxVal(iter) + theta*dt*(condkmhz/mydel(KAXIS,1,10))
           end if
           if (notUpperKBoundary) then
              BoxVal(iter) = BoxVal(iter) + theta*dt*(condkphz/mydel(KAXIS,11,1))
           end if

           !! Make sure kmh and kph values are defined on lower and upper k boundaries
           if (.not. notLowerKBoundary) then
              call myGetFaceValues(KLO_FACE)
           end if
           if (.not. notUpperKBoundary) then
              call myGetFaceValues(KHI_FACE)
           end if

           !! i,j,k (anisotropic transverse terms, jk-plane)
           if (notLowerJBoundary) then
              if (myNeghLevel(10) > 0) then
                 condkmhy = zflux(1,i,j,k,2) + zflux(2,i,j,k,2)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmy(3)*condkmhy - slkpy(4)*condkphy)/mydel(JAXIS,1,4)
                 if (myNeghLevel(4) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*slkpy(4)*condkphy/mydel(JAXIS,1,4)
              else if (myNeghLevel(11) > 0) then
                 condkphy = zflux(1,i,j,k+1,2) + zflux(2,i,j,k+1,2)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmy(3)*condkmhy - slkpy(4)*condkphy)/mydel(JAXIS,1,4)
                 if (myNeghLevel(4) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*slkmy(3)*condkmhy/mydel(JAXIS,1,4)
              else
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmy(3)*condkmhy - slkpy(4)*condkphy)/mydel(JAXIS,1,4)
                 if (myNeghLevel(4) > 0) &
                    BoxVal(iter) = BoxVal(iter) + theta*dt*(slkmy(3)*condkmhy - slkpy(4)*condkphy)/mydel(JAXIS,1,4)
              end if
           end if
           if (notUpperJBoundary) then
              if (myNeghLevel(10) > 0) then
                 condkmhy = zflux(3,i,j,k,2) + zflux(4,i,j,k,2)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmy(1)*condkmhy - slkpy(2)*condkphy)/mydel(JAXIS,5,1)
                 if (myNeghLevel(5) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*slkpy(2)*condkphy/mydel(JAXIS,5,1)
              else if (myNeghLevel(11) > 0) then
                 condkphy = zflux(3,i,j,k+1,2) + zflux(4,i,j,k+1,2)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmy(1)*condkmhy - slkpy(2)*condkphy)/mydel(JAXIS,5,1)
                 if (myNeghLevel(5) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*slkmy(1)*condkmhy/mydel(JAXIS,5,1)
              else
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmy(1)*condkmhy - slkpy(2)*condkphy)/mydel(JAXIS,5,1)
                 if (myNeghLevel(5) > 0) &
                    BoxVal(iter) = BoxVal(iter) - theta*dt*(slkmy(1)*condkmhy - slkpy(2)*condkphy)/mydel(JAXIS,5,1)
              end if
           end if
           if (notLowerKBoundary) then
              if (myNeghLevel(4) > 0) then
                 condjmhz = yflux(1,i,j,k,3) + yflux(2,i,j,k,3)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmz(4)*condjmhz - sljpz(3)*condjphz)/mydel(KAXIS,1,10)
                 if (myNeghLevel(10) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*sljpz(3)*condjphz/mydel(KAXIS,1,10)
              else if (myNeghLevel(5) > 0) then
                 condjphz = yflux(1,i,j+1,k,3) + yflux(2,i,j+1,k,3)
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmz(4)*condjmhz - sljpz(3)*condjphz)/mydel(KAXIS,1,10)
                 if (myNeghLevel(10) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*sljmz(4)*condjmhz/mydel(KAXIS,1,10)
              else
                 BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmz(4)*condjmhz - sljpz(3)*condjphz)/mydel(KAXIS,1,10)
                 if (myNeghLevel(10) > 0) &
                    BoxVal(iter) = BoxVal(iter) + theta*dt*(sljmz(4)*condjmhz - sljpz(3)*condjphz)/mydel(KAXIS,1,10)
              end if
           end if
           if (notUpperKBoundary) then
              if (myNeghLevel(4) > 0) then
                 condjmhz = yflux(3,i,j,k,3) + yflux(4,i,j,k,3)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmz(2)*condjmhz - sljpz(1)*condjphz)/mydel(KAXIS,11,1)
                 if (myNeghLevel(11) > 0) BoxVal(iter) = BoxVal(iter) + theta*dt*sljpz(1)*condjphz/mydel(KAXIS,11,1)
              else if (myNeghLevel(5) > 0) then
                 condjphz = yflux(3,i,j+1,k,3) + yflux(4,i,j+1,k,3)
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmz(2)*condjmhz - sljpz(1)*condjphz)/mydel(KAXIS,11,1)
                 if (myNeghLevel(11) > 0) BoxVal(iter) = BoxVal(iter) - theta*dt*sljmz(2)*condjmhz/mydel(KAXIS,11,1)
              else
                 BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmz(2)*condjmhz - sljpz(1)*condjphz)/mydel(KAXIS,11,1)
                 if (myNeghLevel(11) > 0) &
                    BoxVal(iter) = BoxVal(iter) - theta*dt*(sljmz(2)*condjmhz - sljpz(1)*condjphz)/mydel(KAXIS,11,1)
              end if
           end if
#endif

           !! Now do all the corners in the order that graph entries were created (ij-plane first, then ki, then jk)
           !! At F/C boundaries, numNegh is either 1 (2D) or 2 (3D)
           call zeroValues(ILO_FACE)
           call zeroValues(IHI_FACE)
           call zeroValues(JLO_FACE)
           call zeroValues(JHI_FACE)

           !! Make sure we have correct imh, iph, jmh, jph values
           if ((notLowerIBoundary .and. myNeghLevel(2) <= 0) .or. (.not. notLowerIBoundary)) call myGetFaceValues(ILO_FACE)
           if ((notUpperIBoundary .and. myNeghLevel(3) <= 0) .or. (.not. notUpperIBoundary)) call myGetFaceValues(IHI_FACE)
           if ((notLowerJBoundary .and. myNeghLevel(4) <= 0) .or. (.not. notLowerJBoundary)) call myGetFaceValues(JLO_FACE)
           if ((notUpperJBoundary .and. myNeghLevel(5) <= 0) .or. (.not. notUpperJBoundary)) call myGetFaceValues(JHI_FACE)

           !! i-1,j-1,k
           if (notLowerIBoundary .and. notLowerJBoundary) then
              numNegh = 0
              if (myNeghLevel(6) > 0) numNegh = NDIM-1
              if (myNeghLevel(6) < 0 .and. mod(i,2) /= 0 .and. mod(j,2) /= 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(6) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(2) > 0) condimhy = xflux(1,i,j,k,2)
                          if (myNeghLevel(4) > 0) condjmhx = yflux(1,i,j,k,1)
                       else
                          if (myNeghLevel(2) > 0) condimhy = xflux(3,i,j,k,2)
                          if (myNeghLevel(4) > 0) condjmhx = yflux(3,i,j,k,1)
                       end if
                    end if
                    graph_value(1) = theta*dt*(-slimy(3)*condimhy/mydel(JAXIS,2,6) - sljmx(4)*condjmhx/mydel(IAXIS,4,6))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(6) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(2) > 0) condimhy = xflux(1,i,j,k,2)
                 if (myNeghLevel(4) > 0) condjmhx = yflux(1,i,j,k,1)
                 if (NDIM == 3) then
                    if (myNeghLevel(2) > 0) condimhy = condimhy + xflux(3,i,j,k,2)
                    if (myNeghLevel(4) > 0) condjmhx = condjmhx + yflux(3,i,j,k,1)
                 end if
                 BoxVal(iter+5) = theta*dt*(-slimy(3)*condimhy/mydel(JAXIS,2,6) - sljmx(4)*condjmhx/mydel(IAXIS,4,6))
              end if
           end if


           !! i+1,j-1,k
           if (notUpperIBoundary .and. notLowerJBoundary) then
              numNegh = 0
              if (myNeghLevel(7) > 0) numNegh = NDIM-1
              if (myNeghLevel(7) < 0 .and. mod(i,2) == 0 .and. mod(j,2) /= 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph
                    if (myNeghLevel(7) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(3)>0) condiphy = xflux(1,i+1,j,k,2)
                          if (myNeghLevel(4)>0) condjmhx = yflux(2,i,j,k,1)
                       else
                          if (myNeghLevel(3)>0) condiphy = xflux(3,i+1,j,k,2)
                          if (myNeghLevel(4)>0) condjmhx = yflux(4,i,j,k,1)
                       end if
                    end if
                    graph_value(1) = theta*dt*(slipy(4)*condiphy/mydel(JAXIS,3,7) + sljmx(2)*condjmhx/mydel(IAXIS,7,4))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(7) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(3)>0) condiphy = xflux(1,i+1,j,k,2)
                 if (myNeghLevel(4)>0) condjmhx = yflux(2,i,j,k,1)
                 if (NDIM == 3) then
                    if (myNeghLevel(3)>0) condiphy = condiphy + xflux(3,i+1,j,k,2)
                    if (myNeghLevel(4)>0) condjmhx = condjmhx + yflux(4,i,j,k,1)
                 end if
                 BoxVal(iter+6) = theta*dt*(slipy(4)*condiphy/mydel(JAXIS,3,7) + sljmx(2)*condjmhx/mydel(IAXIS,7,4))
              end if
           end if


           !! i-1,j+1,k
           if (notLowerIBoundary .and. notUpperJBoundary) then
              numNegh = 0
              if (myNeghLevel(8) > 0) numNegh = NDIM-1
              if (myNeghLevel(8) < 0 .and. mod(i,2) /= 0 .and. mod(j,2) == 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(8) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(2)>0) condimhy = xflux(2,i,j,k,2)
                          if (myNeghLevel(5)>0) condjphx = yflux(1,i,j+1,k,1)
                       else
                          if (myNeghLevel(2)>0) condimhy = xflux(4,i,j,k,2)
                          if (myNeghLevel(5)>0) condjphx = yflux(3,i,j+1,k,1)
                       end if
                    end if
                    graph_value(1) = theta*dt*(slimy(1)*condimhy/mydel(JAXIS,8,2) + sljpx(3)*condjphx/mydel(IAXIS,5,8))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(8) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(2)>0) condimhy = xflux(2,i,j,k,2)
                 if (myNeghLevel(5)>0) condjphx = yflux(1,i,j+1,k,1)
                 if (NDIM == 3) then
                    if (myNeghLevel(2)>0) condimhy = condimhy + xflux(4,i,j,k,2)
                    if (myNeghLevel(5)>0) condjphx = condjphx + yflux(3,i,j+1,k,1)
                 end if
                 BoxVal(iter+7) = theta*dt*(slimy(1)*condimhy/mydel(JAXIS,8,2) + sljpx(3)*condjphx/mydel(IAXIS,5,8))
              end if
           end if


           !! i+1,j+1,k
           if (notUpperIBoundary .and. notUpperJBoundary) then
              numNegh = 0
              if (myNeghLevel(9) > 0) numNegh = NDIM-1
              if (myNeghLevel(9) < 0 .and. mod(i,2) == 0 .and. mod(j,2) == 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(9) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(3)>0) condiphy = xflux(2,i+1,j,k,2)
                          if (myNeghLevel(5)>0) condjphx = yflux(2,i,j+1,k,1)
                       else
                          if (myNeghLevel(3)>0) condiphy = xflux(4,i+1,j,k,2)
                          if (myNeghLevel(5)>0) condjphx = yflux(4,i,j+1,k,1)
                       end if
                    end if
                    graph_value(1) = theta*dt*(-slipy(2)*condiphy/mydel(JAXIS,9,3) - sljpx(1)*condjphx/mydel(IAXIS,9,5))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(9) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(3)>0) condiphy = xflux(2,i+1,j,k,2)
                 if (myNeghLevel(5)>0) condjphx = yflux(2,i,j+1,k,1)
                 if (NDIM == 3) then
                    if (myNeghLevel(3)>0) condiphy = condiphy + xflux(4,i+1,j,k,2)
                    if (myNeghLevel(5)>0) condjphx = condjphx + yflux(4,i,j+1,k,1)
                 end if
                 BoxVal(iter+8) = theta*dt*(-slipy(2)*condiphy/mydel(JAXIS,9,3) - sljpx(1)*condjphx/mydel(IAXIS,9,5))
              end if
           end if


#if NDIM == 3
           call zeroValues(ILO_FACE)
           call zeroValues(IHI_FACE)
           call zeroValues(KLO_FACE)
           call zeroValues(KHI_FACE)
           !! Make sure we have correct kmh, kph values
           if ((notLowerIBoundary .and. myNeghLevel(2) <= 0) .or. (.not. notLowerIBoundary)) call myGetFaceValues(ILO_FACE)
           if ((notUpperIBoundary .and. myNeghLevel(3) <= 0) .or. (.not. notUpperIBoundary)) call myGetFaceValues(IHI_FACE)
           if ((notLowerKBoundary .and. myNeghLevel(10) <= 0) .or. (.not. notLowerKBoundary)) call myGetFaceValues(KLO_FACE)
           if ((notUpperKBoundary .and. myNeghLevel(11) <= 0) .or. (.not. notUpperKBoundary)) call myGetFaceValues(KHI_FACE)

           !! i-1,j,k-1
           if (notLowerKBoundary .and. notLowerIBoundary) then
              numNegh = 0
              if (myNeghLevel(12) > 0) numNegh = 2
              if (myNeghLevel(12) < 0 .and. mod(k,2) /= 0 .and. mod(i,2) /= 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(12) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(10)>0) condkmhx = zflux(1,i,j,k,1)
                          if (myNeghLevel(2)>0) condimhz = xflux(1,i,j,k,3)
                       else
                          if (myNeghLevel(10)>0) condkmhx = zflux(3,i,j,k,1)
                          if (myNeghLevel(2)>0) condimhz = xflux(2,i,j,k,3)
                       end if
                    end if
                    graph_value(1) = theta*dt*(-slkmx(3)*condkmhx/mydel(IAXIS,10,12) - slimz(4)*condimhz/mydel(KAXIS,2,12))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(12) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(10)>0) condkmhx = zflux(1,i,j,k,1) + zflux(3,i,j,k,1)
                 if (myNeghLevel(2)>0) condimhz = xflux(1,i,j,k,3) + xflux(2,i,j,k,3)
                 BoxVal(iter+11) = theta*dt*(-slkmx(3)*condkmhx/mydel(IAXIS,10,12) - slimz(4)*condimhz/mydel(KAXIS,2,12))
              end if
           end if


           !! i-1,j,k+1
           if (notUpperKBoundary .and. notLowerIBoundary) then
              numNegh = 0
              if (myNeghLevel(13) > 0) numNegh = 2
              if (myNeghLevel(13) < 0 .and. mod(k,2) == 0 .and. mod(i,2) /= 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph
                    if (myNeghLevel(13) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(11)>0) condkphx = zflux(1,i,j,k+1,1)
                          if (myNeghLevel(2)>0) condimhz = xflux(3,i,j,k,3)
                       else
                          if (myNeghLevel(11)>0) condkphx = zflux(3,i,j,k+1,1)
                          if (myNeghLevel(2)>0) condimhz = xflux(4,i,j,k,3)
                       end if
                    end if
                    graph_value(1) = theta*dt*(slkpx(4)*condkphx/mydel(IAXIS,11,13) + slimz(2)*condimhz/mydel(KAXIS,13,2))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(13) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(11)>0) condkphx = zflux(1,i,j,k+1,1) + zflux(3,i,j,k+1,1)
                 if (myNeghLevel(2)>0) condimhz = xflux(3,i,j,k,3) + xflux(4,i,j,k,3)
                 BoxVal(iter+12) = theta*dt*(slkpx(4)*condkphx/mydel(IAXIS,11,13) + slimz(2)*condimhz/mydel(KAXIS,13,2))
              end if
           end if


           !! i+1,j,k-1
           if (notLowerKBoundary .and. notUpperIBoundary) then
              numNegh = 0
              if (myNeghLevel(14) > 0) numNegh = 2
              if (myNeghLevel(14) < 0 .and. mod(k,2) /= 0 .and. mod(i,2) == 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(14) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(10)>0) condkmhx = zflux(2,i,j,k,1)
                          if (myNeghLevel(3)>0) condiphz = xflux(1,i+1,j,k,3)
                       else
                          if (myNeghLevel(10)>0) condkmhx = zflux(4,i,j,k,1)
                          if (myNeghLevel(3)>0) condiphz = xflux(2,i+1,j,k,3)
                       end if
                    end if
                    graph_value(1) = theta*dt*(slkmx(1)*condkmhx/mydel(IAXIS,14,10) + slipz(3)*condiphz/mydel(KAXIS,3,14))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(14) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(10)>0) condkmhx = zflux(2,i,j,k,1) + zflux(4,i,j,k,1)
                 if (myNeghLevel(3)>0) condiphz = xflux(1,i+1,j,k,3) + xflux(2,i+1,j,k,3)
                 BoxVal(iter+13) = theta*dt*(slkmx(1)*condkmhx/mydel(IAXIS,14,10) + slipz(3)*condiphz/mydel(KAXIS,3,14))
              end if
           end if


           !! i+1,j,k+1
           if (notUpperKBoundary .and. notUpperIBoundary) then
              numNegh = 0
              if (myNeghLevel(15) > 0) numNegh = 2
              if (myNeghLevel(15) < 0 .and. mod(k,2) == 0 .and. mod(i,2) == 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(15) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(11)>0) condkphx = zflux(2,i,j,k+1,1)
                          if (myNeghLevel(3)>0) condiphz = xflux(3,i+1,j,k,3)
                       else
                          if (myNeghLevel(11)>0) condkphx = zflux(4,i,j,k+1,1)
                          if (myNeghLevel(3)>0) condiphz = xflux(4,i+1,j,k,3)
                       end if
                    end if
                    graph_value(1) = theta*dt*(-slkpx(2)*condkphx/mydel(IAXIS,15,11) - slipz(1)*condiphz/mydel(KAXIS,15,3))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(15) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(11)>0) condkphx = zflux(2,i,j,k+1,1) + zflux(4,i,J,k+1,1)
                 if (myNeghLevel(3)>0) condiphz = xflux(3,i+1,j,k,3) + xflux(4,i+1,j,k,3)
                 BoxVal(iter+14) = theta*dt*(-slkpx(2)*condkphx/mydel(IAXIS,15,11) - slipz(1)*condiphz/mydel(KAXIS,15,3))
              end if
           end if


           call zeroValues(JLO_FACE)
           call zeroValues(JHI_FACE)
           call zeroValues(KLO_FACE)
           call zeroValues(KHI_FACE)
           if ((notLowerJBoundary .and. myNeghLevel(4) <= 0) .or. (.not. notLowerJBoundary)) call myGetFaceValues(JLO_FACE)
           if ((notUpperJBoundary .and. myNeghLevel(5) <= 0) .or. (.not. notUpperJBoundary)) call myGetFaceValues(JHI_FACE)
           if ((notLowerKBoundary .and. myNeghLevel(10) <= 0) .or. (.not. notLowerKBoundary)) call myGetFaceValues(KLO_FACE)
           if ((notUpperKBoundary .and. myNeghLevel(11) <= 0) .or. (.not. notUpperKBoundary)) call myGetFaceValues(KHI_FACE)


           !! i,j-1,k-1
           if (notLowerJBoundary .and. notLowerKBoundary) then
              numNegh = 0
              if (myNeghLevel(16) > 0) numNegh = 2
              if (myNeghLevel(16) < 0 .and. mod(j,2) /= 0 .and. mod(k,2) /= 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(16) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(4) > 0) condjmhz = yflux(1,i,j,k,3)
                          if (myNeghLevel(10) > 0) condkmhy = zflux(1,i,j,k,2)
                       else
                          if (myNeghLevel(4) > 0) condjmhz = yflux(2,i,j,k,3)
                          if (myNeghLevel(10) > 0) condkmhy = zflux(2,i,j,k,2)
                       end if
                    end if
                    graph_value(1) = theta*dt*(-sljmz(3)*condjmhz/mydel(KAXIS,4,16) - slkmy(4)*condkmhy/mydel(JAXIS,10,16))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(16) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(4) > 0) condjmhz = yflux(1,i,j,k,3) + yflux(2,i,j,k,3)
                 if (myNeghLevel(10) > 0) condkmhy = zflux(1,i,j,k,2) + zflux(2,i,j,k,2)
                 BoxVal(iter+15) = theta*dt*(-sljmz(3)*condjmhz/mydel(KAXIS,4,16) - slkmy(4)*condkmhy/mydel(JAXIS,10,16))
              end if
           end if


           !! i,j+1,k-1
           if (notUpperJBoundary .and. notLowerKBoundary) then
              numNegh = 0
              if (myNeghLevel(17) > 0) numNegh = 2
              if (myNeghLevel(17) < 0 .and. mod(j,2) == 0 .and. mod(k,2) /= 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph
                    if (myNeghLevel(17) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(5)>0) condjphz = yflux(1,i,j+1,k,3)
                          if (myNeghLevel(10)>0) condkmhy = zflux(3,i,j,k,2)
                       else
                          if (myNeghLevel(5)>0) condjphz = yflux(2,i,j+1,k,3)
                          if (myNeghLevel(10)>0) condkmhy = zflux(4,i,j,k,2)
                       end if
                    end if
                    graph_value(1) = theta*dt*(sljpz(4)*condjphz/mydel(KAXIS,5,17) + slkmy(2)*condkmhy/mydel(JAXIS,17,10))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(17) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(5)>0) condjphz = yflux(1,i,j+1,k,3) + yflux(2,i,j+1,k,3)
                 if (myNeghLevel(10)>0) condkmhy = zflux(3,i,j,k,2) + zflux(4,i,j,k,2)
                 BoxVal(iter+16) = theta*dt*(sljpz(4)*condjphz/mydel(KAXIS,5,17) + slkmy(2)*condkmhy/mydel(JAXIS,17,10))
              end if
           end if


           !! i,j-1,k+1
           if (notLowerJBoundary .and. notUpperKBoundary) then
              numNegh = 0
              if (myNeghLevel(18) > 0) numNegh = 2
              if (myNeghLevel(18) < 0 .and. mod(j,2) /= 0 .and. mod(k,2) == 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(18) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(4)>0) condjmhz = yflux(3,i,j,k,3)
                          if (myNeghLevel(11)>0) condkphy = zflux(1,i,j,k+1,2)
                       else
                          if (myNeghLevel(4)>0) condjmhz = yflux(4,i,j,k,3)
                          if (myNeghLevel(11)>0) condkphy = zflux(2,i,j,k+1,2)
                       end if
                    end if
                    graph_value(1) = theta*dt*(sljmz(1)*condjmhz/mydel(KAXIS,18,4) + slkpy(3)*condkphy/mydel(JAXIS,11,18))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(18) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(4)>0) condjmhz = yflux(3,i,j,k,3) + yflux(4,i,j,k,3)
                 if (myNeghLevel(11)>0) condkphy = zflux(1,i,j,k+1,2) + zflux(2,i,j,k+1,2)
                 BoxVal(iter+17) = theta*dt*(sljmz(1)*condjmhz/mydel(KAXIS,18,4) + slkpy(3)*condkphy/mydel(JAXIS,11,18))
              end if
           end if


           !! i,j+1,k+1
           if (notUpperJBoundary .and. notUpperKBoundary) then
              numNegh = 0
              if (myNeghLevel(19) > 0) numNegh = 2
              if (myNeghLevel(19) < 0 .and. mod(j,2) == 0 .and. mod(k,2) == 0) numNegh = 1
              if (numNegh > 0) then
                 !! F/C BOUNDARY
                 do eachNegh = 1, numNegh
                    ii = nentries+eachNegh-1+numGraph 
                    if (myNeghLevel(19) > 0) then
                       !! we are on coarse cell, looking at fine cell, need specific neighbor values
                       if (eachNegh == 1) then
                          if (myNeghLevel(5)>0) condjphz = yflux(3,i,j+1,k,3)
                          if (myNeghLevel(11)>0) condkphy = zflux(3,i,j,k+1,2)
                       else
                          if (myNeghLevel(5)>0) condjphz = yflux(4,i,j+1,k,3)
                          if (myNeghLevel(11)>0) condkphy = zflux(4,i,j,k+1,2)
                       end if
                    end if
                    graph_value(1) = theta*dt*(-sljpz(2)*condjphz/mydel(KAXIS,19,5) - slkpy(1)*condkphy/mydel(JAXIS,19,11))
                    call HYPRE_SStructMatrixSetValues(gr_hypreMatA, mypart, pos(1:NDIM), var, 1, ii, graph_value, ierr)
                 end do
                 numGraph = numGraph + numNegh
              else if (myNeghLevel(19) == 0) then
                 !! STENCILED RELATIONSHIP
                 if (myNeghLevel(5)>0) condjphz = yflux(3,i,j+1,k,3) + yflux(4,i,J+1,k,3)
                 if (myNeghLevel(11)>0) condkphy = zflux(3,i,j,k+1,2) + zflux(4,i,j,k+1,2)
                 BoxVal(iter+18) = theta*dt*(-sljpz(2)*condjphz/mydel(KAXIS,19,5) - slkpy(1)*condkphy/mydel(JAXIS,19,11))
              end if
           end if
#endif

           iter = iter + nentries

        end do
     end do
  end do

  call HYPRE_SStructMatrixSetBoxValues(gr_hypreMatA, mypart, gr_hypreLower(lb,1:NDIM), &
       gr_hypreUpper(lb,1:NDIM), var, nentries, stencil_indices(1:nentries), BoxVal(:), ierr)

#ifdef FLASH_HYPRE_CUDA
  stat = device_free(p_values) !B.Liu
#else
  deallocate(BoxVal)
#endif
  return


contains
  !! Sets face values to zero
  subroutine zeroValues(direction)
#include "Flash_mpi_implicitNone.fh"
    integer, intent(IN) :: direction

    select case (direction)
    case (ILO_FACE)
       condimhx = 0.   ; condimhy = 0.   ; condimhz = 0.
       isocondimh = 0. ; anicondimh = 0. ; crosscondimh = 0.
       Bximh = 0. ; Byimh = 0. ; Bzimh = 0.
    case (IHI_FACE)
       condiphx = 0.   ; condiphy = 0.   ; condiphz = 0.
       isocondiph = 0. ; anicondiph = 0. ; crosscondiph = 0.
       Bxiph = 0. ; Byiph = 0. ; Bziph = 0.
    case (JLO_FACE)
       condjmhx = 0.   ; condjmhy = 0.   ; condjmhz = 0.
       isocondjmh = 0. ; anicondjmh = 0. ; crosscondjmh = 0.
       Bxjmh = 0. ; Byjmh = 0. ; Bzjmh = 0.
    case (JHI_FACE)
       condjphx = 0.   ; condjphy = 0.   ; condjphz = 0.
       isocondjph = 0. ; anicondjph = 0. ; crosscondjph = 0.
       Bxjph = 0. ; Byjph = 0. ; Bzjph = 0.
    case (KLO_FACE)
       condkmhx = 0.   ; condkmhy = 0.   ; condkmhz = 0.
       isocondkmh = 0. ; anicondkmh = 0. ; crosscondkmh = 0.
       Bxkmh = 0. ; Bykmh = 0. ; Bzkmh = 0.
    case (KHI_FACE)
       condkphx = 0.   ; condkphy = 0.   ; condkphz = 0.
       isocondkph = 0. ; anicondkph = 0. ; crosscondkph = 0.
       Bxkph = 0. ; Bykph = 0. ; Bzkph = 0.
    end select

    modB = 0.

  end subroutine zeroValues


  !! Gets face values when we are at a fine cell looking at a coarse cell,
  !! or when we are using the stenciled relationship.
  subroutine myGetFaceValues(direction)
#include "Flash_mpi_implicitNone.fh"
    integer, intent(IN) :: direction

    select case (direction)
    case (ILO_FACE)
       isocondimh = 0.5*(solnVec(cvarPERPCOND,i-1,j,k) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(i,j,k,IAXIS)
       anicondimh = 0.5*(solnVec(cvarPARCOND,i-1,j,k) + solnVec(cvarPARCOND,i,j,k))*faceAreas(i,j,k,IAXIS) - isocondimh
       if (doCrossTerms) &
          crosscondimh = gfact*0.5*(solnVec(cvarCROSSCOND,i-1,j,k) + solnVec(cvarCROSSCOND,i,j,k))*faceAreas(i,j,k,IAXIS)
       Bximh = 0.5*(solnVec(cvarMAGX,i-1,j,k) + solnVec(cvarMAGX,i,j,k))
       Byimh = 0.5*(solnVec(cvarMAGY,i-1,j,k) + solnVec(cvarMAGY,i,j,k))
       Bzimh = 0.5*(solnVec(cvarMAGZ,i-1,j,k) + solnVec(cvarMAGZ,i,j,k))
       modB = sqrt(Bximh**2+Byimh**2+Bzimh**2+TINY)
       Bximh = Bximh/modB
       Byimh = Byimh/modB
       Bzimh = Bzimh/modB
       condimhx = anicondimh*Bximh**2 + isocondimh
       condimhy = anicondimh*Bximh*Byimh
       if (doCrossTerms) &
          condimhy = condimhy - crosscondimh*Bzimh
#if NDIM == 3
       condimhz = anicondimh*Bximh*Bzimh
       if (doCrossTerms) &
          condimhz = condimhz + crosscondimh*Byimh
#endif
    case (IHI_FACE)
       isocondiph = 0.5*(solnVec(cvarPERPCOND,i,j,k) + solnVec(cvarPERPCOND,i+1,j,k))*faceAreas(i+1,j,k,IAXIS)
       anicondiph = 0.5*(solnVec(cvarPARCOND,i,j,k) + solnVec(cvarPARCOND,i+1,j,k))*faceAreas(i+1,j,k,IAXIS) - isocondiph
       if (doCrossTerms) &
          crosscondiph = gfact*0.5*(solnVec(cvarCROSSCOND,i,j,k) + solnVec(cvarCROSSCOND,i+1,j,k))*faceAreas(i+1,j,k,IAXIS)
       Bxiph = 0.5*(solnVec(cvarMAGX,i,j,k) + solnVec(cvarMAGX,i+1,j,k))
       Byiph = 0.5*(solnVec(cvarMAGY,i,j,k) + solnVec(cvarMAGY,i+1,j,k))
       Bziph = 0.5*(solnVec(cvarMAGZ,i,j,k) + solnVec(cvarMAGZ,i+1,j,k))
       modB = sqrt(Bxiph**2+Byiph**2+Bziph**2+TINY)
       Bxiph = Bxiph/modB
       Byiph = Byiph/modB
       Bziph = Bziph/modB
       condiphx = anicondiph*Bxiph**2 + isocondiph
       condiphy = anicondiph*Bxiph*Byiph
       if (doCrossTerms) &
          condiphy = condiphy - crosscondiph*Bziph
#if NDIM == 3
       condiphz = anicondiph*Bxiph*Bziph
       if (doCrossTerms) &
          condiphz = condiphz + crosscondiph*Byiph
#endif
    case (JLO_FACE)
       isocondjmh = 0.5*(solnVec(cvarPERPCOND,i,j-1,k) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(i,j,k,JAXIS)
       anicondjmh = 0.5*(solnVec(cvarPARCOND,i,j-1,k) + solnVec(cvarPARCOND,i,j,k))*faceAreas(i,j,k,JAXIS) - isocondjmh
       if (doCrossTerms) &
          crosscondjmh = gfact*0.5*(solnVec(cvarCROSSCOND,i,j-1,k) + solnVec(cvarCROSSCOND,i,j,k))*faceAreas(i,j,k,JAXIS)
       Bxjmh = 0.5*(solnVec(cvarMAGX,i,j-1,k) + solnVec(cvarMAGX,i,j,k))
       Byjmh = 0.5*(solnVec(cvarMAGY,i,j-1,k) + solnVec(cvarMAGY,i,j,k))
       Bzjmh = 0.5*(solnVec(cvarMAGZ,i,j-1,k) + solnVec(cvarMAGZ,i,j,k))
       modB = sqrt(Bxjmh**2+Byjmh**2+Bzjmh**2+TINY)
       Bxjmh = Bxjmh/modB
       Byjmh = Byjmh/modB
       Bzjmh = Bzjmh/modB
       condjmhy = anicondjmh*Byjmh**2 + isocondjmh
       condjmhx = anicondjmh*Byjmh*Bxjmh 
       if (doCrossTerms) &
          condjmhx = condjmhx + crosscondjmh*Bzjmh
#if NDIM == 3
       condjmhz = anicondjmh*Byjmh*Bzjmh
       if (doCrossTerms) &
          condjmhz = condjmhz - crosscondjmh*Bxjmh
#endif
    case (JHI_FACE)
       isocondjph = 0.5*(solnVec(cvarPERPCOND,i,j,k) + solnVec(cvarPERPCOND,i,j+1,k))*faceAreas(i,j+1,k,JAXIS)
       anicondjph = 0.5*(solnVec(cvarPARCOND,i,j,k) + solnVec(cvarPARCOND,i,j+1,k))*faceAreas(i,j+1,k,JAXIS) - isocondjph
       if (doCrossTerms) &
          crosscondjph = gfact*0.5*(solnVec(cvarCROSSCOND,i,j,k) + solnVec(cvarCROSSCOND,i,j+1,k))*faceAreas(i,j+1,k,JAXIS)
       Bxjph = 0.5*(solnVec(cvarMAGX,i,j,k) + solnVec(cvarMAGX,i,j+1,k))
       Byjph = 0.5*(solnVec(cvarMAGY,i,j,k) + solnVec(cvarMAGY,i,j+1,k))
       Bzjph = 0.5*(solnVec(cvarMAGZ,i,j,k) + solnVec(cvarMAGZ,i,j+1,k))
       modB = sqrt(Bxjph**2+Byjph**2+Bzjph**2+TINY)
       Bxjph = Bxjph/modB
       Byjph = Byjph/modB
       Bzjph = Bzjph/modB
       condjphy = anicondjph*Byjph**2 + isocondjph
       condjphx = anicondjph*Byjph*Bxjph
       if (doCrossTerms) &
          condjphx = condjphx + crosscondjph*Bzjph
#if NDIM == 3
       condjphz = anicondjph*Byjph*Bzjph
       if (doCrossTerms) &
          condjphz = condjphz - crosscondjph*Bxjph
#endif
    case (KLO_FACE)
       if (NDIM /= 3) return
       isocondkmh = 0.5*(solnVec(cvarPERPCOND,i,j,k-1) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(i,j,k,KAXIS)
       anicondkmh = 0.5*(solnVec(cvarPARCOND,i,j,k-1) + solnVec(cvarPARCOND,i,j,k))*faceAreas(i,j,k,KAXIS) - isocondkmh
       if (doCrossTerms) &
          crosscondkmh = 0.5*(solnVec(cvarCROSSCOND,i,j,k-1) + solnVec(cvarCROSSCOND,i,j,k))*faceAreas(i,j,k,KAXIS)
       Bxkmh = 0.5*(solnVec(cvarMAGX,i,j,k-1) + solnVec(cvarMAGX,i,j,k))
       Bykmh = 0.5*(solnVec(cvarMAGY,i,j,k-1) + solnVec(cvarMAGY,i,j,k))
       Bzkmh = 0.5*(solnVec(cvarMAGZ,i,j,k-1) + solnVec(cvarMAGZ,i,j,k))
       modB = sqrt(Bxkmh**2+Bykmh**2+Bzkmh**2+TINY)
       Bxkmh = Bxkmh/modB
       Bykmh = Bykmh/modB
       Bzkmh = Bzkmh/modB
       condkmhz = anicondkmh*Bzkmh**2 + isocondkmh
       condkmhx = anicondkmh*Bzkmh*Bxkmh
       condkmhy = anicondkmh*Bzkmh*Bykmh
       if (doCrossTerms) then
          condkmhx = condkmhx - crosscondkmh*Bykmh
          condkmhy = condkmhy + crosscondkmh*Bxkmh
       end if
    case (KHI_FACE)
       if (NDIM /= 3) return
       isocondkph = 0.5*(solnVec(cvarPERPCOND,i,j,k) + solnVec(cvarPERPCOND,i,j,k+1))*faceAreas(i,j,k+1,KAXIS)
       anicondkph = 0.5*(solnVec(cvarPARCOND,i,j,k) + solnVec(cvarPARCOND,i,j,k+1))*faceAreas(i,j,k+1,KAXIS) - isocondkph
       if (doCrossTerms) &
          crosscondkph = 0.5*(solnVec(cvarCROSSCOND,i,j,k) + solnVec(cvarCROSSCOND,i,j,k+1))*faceAreas(i,j,k+1,KAXIS)
       Bxkph = 0.5*(solnVec(cvarMAGX,i,j,k) + solnVec(cvarMAGX,i,j,k+1))
       Bykph = 0.5*(solnVec(cvarMAGY,i,j,k) + solnVec(cvarMAGY,i,j,k+1))
       Bzkph = 0.5*(solnVec(cvarMAGZ,i,j,k) + solnVec(cvarMAGZ,i,j,k+1))
       modB = sqrt(Bxkph**2+Bykph**2+Bzkph**2+TINY)
       Bxkph = Bxkph/modB
       Bykph = Bykph/modB
       Bzkph = Bzkph/modB
       condkphz = anicondkph*Bzkph**2 + isocondkph
       condkphx = anicondkph*Bzkph*Bxkph
       condkphy = anicondkph*Bzkph*Bykph
       if (doCrossTerms) then
          condkphx = condkphx - crosscondkph*Bykph
          condkphy = condkphy + crosscondkph*Bxkph
       end if
    end select

  end subroutine myGetFaceValues


  !! Function used to calculate distance between two neighboring cells
  !! direction is either IAXIS, JAXIS, or KAXIS
  !! index1 and index2 are the stencil indices of the neighboring cells
  function mydel(direction,index1,index2)
#include "Flash_mpi_implicitNone.fh"

    real :: mydel
    integer, intent(IN) :: direction, index1, index2

    if (myNeghLevel(index1) == 0 .and. myNeghLevel(index2) == 0) mydel = del(direction) 
    if (myNeghLevel(index1) /= 0 .and. myNeghLevel(index2) == 0) mydel = 0.5*(mynegh_del(index1,direction) + del(direction))
    if (myNeghLevel(index1) == 0 .and. myNeghLevel(index2) /= 0) mydel = 0.5*(del(direction) + mynegh_del(index2,direction))
    if (myNeghLevel(index1) /= 0 .and. myNeghLevel(index2) /= 0) mydel = 0.5*(mynegh_del(index1,direction) &
                                                                              + mynegh_del(index2,direction))
  end function


#if (0)
  !!================================ NO LONGER USED =================================!!
  !!== Current version is coded as 'average of gradients' and uses slope limiting  ==!!
  !!==  The myweight function was used for previous 'gradient of averages' method  ==!!
  !!=================================================================================!!
  !! Function used to calculate the correct weight for averaging between 4 cells at a corner (2D) or edge (3D)
  !! cellID : array of the cell numbers (IDs) within the stencil. These should be given in a specific order
  !!          for the function to return the correct value. Put the center cell (ID = 1) first, then proceed
  !!          in a counter-clockwise direction.
  !! mycell : the cell number within the stencil for which the weight is returned (must be equal to one of cellID)
  !!
  !! EXAMPLE :  Say I am averaging cells in the upper-left corner of the i-j plane, and I want the weight for
  !!            cell #2. The correct usage would be: myweight((/1,5,8,2/), 2)
  function myweight(cellID,mycell)
#include "Flash_mpi_implicitNone.fh"

    real :: myweight
    integer, intent(IN) :: cellID(4), mycell
    integer :: myindex, sumlevels, levels(4)
    real :: weights(4)
    real, parameter :: sqrt2 = sqrt(2.)

    !! the array index within cellID for which the weight is returned
    myindex = minloc(cellID, 1, mask=cellID==mycell)

    levels(1:4) = myNeghLevel(cellID(1:4))
    sumlevels = sum(levels(:))

    select case (sumlevels)
    case (0)  !! all cells at same level
       weights(:) = 0.25
    case (-3) !! fine center cell, surrounded by 3 coarse cells
       weights(1) = (2. - sqrt2)*(2. - sqrt2)
       weights(2) = (2. - sqrt2)*(sqrt2 - 1.)
       weights(3) = (sqrt2 - 1.)*(sqrt2 - 1.)
       weights(4) = weights(2)
    case (-2) !! fine center cell, 2 coarse cell neighbors
       if (levels(2) == 0) then
          weights(1) = 1./3.
          weights(2) = 1./3.
          weights(3) = 1./6.
          weights(4) = 1./6.
       else if (levels(3) == 0) then
          weights(:) = 0.25
       else if (levels(4) == 0) then
          weights(1) = 1./3.
          weights(2) = 1./6.
          weights(3) = 1./6.
          weights(4) = 1./3.
       end if
    case (-1) !! fine center cell, 1 coarse cell neighbor
       if (levels(2) == -1) then
          weights(1) = (2. - sqrt2)*(sqrt2 - 1.)
          weights(2) = (sqrt2 - 1.)*(sqrt2 - 1.)
          weights(3) = weights(1)
          weights(4) = (2. - sqrt2)*(2. - sqrt2)
       else if (levels(3) == -1) then
          weights(1) = (2. - sqrt2)*(2. - sqrt2)
          weights(2) = (2. - sqrt2)*(sqrt2 - 1.)
          weights(3) = (sqrt2 - 1.)*(sqrt2 - 1.)
          weights(4) = weights(2)
       else if (levels(4) == -1) then
          weights(1) = (2. - sqrt2)*(sqrt2 - 1.)
          weights(2) = (2. - sqrt2)*(2. - sqrt2)
          weights(3) = weights(1)
          weights(4) = (sqrt2 - 1.)*(sqrt2 - 1.)
       end if
    case (+1) !! coarse center cell, 1 fine cell neighbor
       if (levels(2) == +1) then
          weights(1) = (2. - sqrt2)*(sqrt2 - 1.)
          weights(2) = (2. - sqrt2)*(2. - sqrt2)
          weights(3) = weights(1)
          weights(4) = (sqrt2 - 1.)*(sqrt2 - 1.)
       else if (levels(3) == +1) then
          weights(1) = (sqrt2 - 1.)*(sqrt2 - 1.)
          weights(2) = (2. - sqrt2)*(sqrt2 - 1.)
          weights(3) = (2. - sqrt2)*(2. - sqrt2)
          weights(4) = weights(2)
       else if (levels(4) == +1) then
          weights(1) = (2. - sqrt2)*(sqrt2 - 1.)
          weights(2) = (sqrt2 - 1.)*(sqrt2 - 1.)
          weights(3) = weights(1)
          weights(4) = (2. - sqrt2)*(2. - sqrt2)
       end if
    case (+2) !! coarse center cell, 2 fine cell neighbors
       if (levels(2) == 0) then
          weights(1) = 1./6.
          weights(2) = 1./6.
          weights(3) = 1./3.
          weights(4) = 1./3.
       else if (levels(3) == 0) then
          weights(:) = 0.25
       else if (levels(4) == 0) then
          weights(1) = 1./6.
          weights(2) = 1./3.
          weights(3) = 1./3.
          weights(4) = 1./6.
       end if
    case (+3) !! coarse center cell, surrounded by 3 fine cells
       weights(1) = (sqrt2 - 1.)*(sqrt2 - 1.)
       weights(2) = (2. - sqrt2)*(sqrt2 - 1.)
       weights(3) = (2. - sqrt2)*(2. - sqrt2)
       weights(4) = weights(2)
    end select

    myweight = weights(myindex)

  end function
#endif


  !! Function used to slope-limit a transverse gradient. Helps preserve monotonicty, so that heat does
  !! not flow from a cold cell to a hotter cell.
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
  !! EXAMPLE :  Say I want to slope limit the transverse gradient dT/dy at the lower x-face. Calling
  !!            this function will give the factors or multipliers that are applied to each of the 4 
  !!            gradients pictured above. The correct usage would be: slfactors(ILO_FACE,1)
  function slfactors(face,plane)
#include "Flash_mpi_implicitNone.fh"

    real :: slfactors(4)
    integer, intent(IN) :: face, plane
    integer :: cells(6), levels(6), sumlevels, method, myindex, iloc
    real :: dT1, dT2, dT3, dT4, dT13, dT24, dTfinal, dTdiff(22)

    method = gr_hypreSlopeLimType

    !! set the 6 stencil cells that this gradient depends on
    select case (face)
    case (ILO_FACE)
       if (plane == 1) then
          cells = (/8,5,2,1,6,4/)
       elseif (plane == 2) then
          cells = (/11,13,1,2,10,12/)
       end if
       myindex = minloc(cells, 1, mask=cells==2)
    case (IHI_FACE)
       if (plane == 1) then
          cells = (/5,9,1,3,4,7/)
       elseif (plane == 2) then
          cells = (/15,11,3,1,14,10/)
       end if
       myindex = minloc(cells, 1, mask=cells==3)
    case (JLO_FACE)
       if (plane == 1) then
          cells = (/3,7,1,4,2,6/)
       elseif (plane == 3) then
          cells = (/18,11,4,1,16,10/)
       end if
       myindex = minloc(cells, 1, mask=cells==4)
    case (JHI_FACE)
       if (plane == 1) then
          cells = (/9,3,5,1,8,2/)
       elseif (plane == 3) then
          cells = (/11,19,1,5,10,17/)
       end if
       myindex = minloc(cells, 1, mask=cells==5)
    case (KLO_FACE)
       if (plane == 2) then
          cells = (/14,3,10,1,12,2/)
       elseif (plane == 3) then
          cells = (/5,17,1,10,4,16/)
       end if
       myindex = minloc(cells, 1, mask=cells==10)
    case (KHI_FACE)
       if (plane == 2) then
          cells = (/3,15,1,11,2,13/)
       elseif (plane == 3) then
          cells = (/19,5,11,1,18,4/)
       end if
       myindex = minloc(cells, 1, mask=cells==11)
    end select

    levels(1:6) = myNeghLevel(cells(1:6))
    sumlevels = sum(levels(:))

    if (sumlevels /= 0) then
       !! we are on F/C boundary, use regular averaging since we cannot calculate correct temperature gradients
       slfactors(:) = 0.25                                  !! transverse gradient = average of 4 neighbor gradients

       if (myNeghLevel(cells(myindex)) /= 0) then
          slfactors(:) = 1./3.                              !! transverse gradient = average of 3 neighbor gradients
       else
          !! more complicated in 3D
          if (NDIM == 3) then
             if (sumlevels == 1) slfactors(:) = 0.2      !! transverse gradient = average of 5 neighbor gradients
             if (sumlevels == 2) slfactors(:) = 1./6.    !! transverse gradient = average of 6 neighbor gradients
          end if
       end if

       return
    end if

    !! calculate gradients
    dT1 = solnVec(iVar,i+offsets(cells(1),1),j+offsets(cells(1),2),k+offsets(cells(1),3)) &
          - solnVec(iVar,i+offsets(cells(3),1),j+offsets(cells(3),2),k+offsets(cells(3),3))
    dT2 = solnVec(iVar,i+offsets(cells(2),1),j+offsets(cells(2),2),k+offsets(cells(2),3)) &
          - solnVec(iVar,i+offsets(cells(4),1),j+offsets(cells(4),2),k+offsets(cells(4),3))
    dT3 = solnVec(iVar,i+offsets(cells(3),1),j+offsets(cells(3),2),k+offsets(cells(3),3)) &
          - solnVec(iVar,i+offsets(cells(5),1),j+offsets(cells(5),2),k+offsets(cells(5),3))
    dT4 = solnVec(iVar,i+offsets(cells(4),1),j+offsets(cells(4),2),k+offsets(cells(4),3)) &
          - solnVec(iVar,i+offsets(cells(6),1),j+offsets(cells(6),2),k+offsets(cells(6),3))

    !! ensure gradients are consistent with the homogeneous Neumann boundary condition
    select case (face)
    case (ILO_FACE)
       if (plane == 1) then
          if (.not. notLowerJBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperJBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notLowerIBoundary) then
             dT1 = dT2
             dT3 = dT4
          end if
       elseif (plane == 2) then
          if (.not. notLowerKBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperKBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notLowerIBoundary) then
             dT2 = dT1
             dT4 = dT3
          end if
       end if
    case (IHI_FACE)
       if (plane == 1) then
          if (.not. notLowerJBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperJBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notUpperIBoundary) then
             dT2 = dT1
             dT4 = dT3
          end if
       elseif (plane == 2) then
          if (.not. notLowerKBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperKBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notUpperIBoundary) then
             dT1 = dT2
             dT3 = dT4
          end if
       end if
    case (JLO_FACE)
       if (plane == 1) then
          if (.not. notLowerIBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperIBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notLowerJBoundary) then
             dT2 = dT1
             dT4 = dT3
          end if
       elseif (plane == 3) then
          if (.not. notLowerKBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperKBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notLowerJBoundary) then
             dT1 = dT2
             dT3 = dT4
          end if
       end if
    case (JHI_FACE)
       if (plane == 1) then
          if (.not. notLowerIBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperIBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notUpperJBoundary) then
             dT1 = dT2
             dT3 = dT4
          end if
       elseif (plane == 3) then
          if (.not. notLowerKBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperKBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notUpperJBoundary) then
             dT2 = dT1
             dT4 = dT3
          end if
       end if
    case (KLO_FACE)
       if (plane == 2) then
          if (.not. notLowerIBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperIBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notLowerKBoundary) then
             dT1 = dT2
             dT3 = dT4
          end if
       elseif (plane == 3) then
          if (.not. notLowerJBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperJBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notLowerKBoundary) then
             dT2 = dT1
             dT4 = dT3
          end if
       end if
    case (KHI_FACE)
       if (plane == 2) then
          if (.not. notLowerIBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperIBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notUpperKBoundary) then
             dT2 = dT1
             dT4 = dT3
          end if
       elseif (plane == 3) then
          if (.not. notLowerJBoundary) then
             dT3 = 0.
             dT4 = 0.
          elseif (.not. notUpperJBoundary) then
             dT1 = 0.
             dT2 = 0.
          end if
          if (.not. notUpperKBoundary) then
             dT1 = dT2
             dT3 = dT4
          end if
       end if
    end select

    !! apply slope limiter and return the multipliers
    select case (method)
    case (HYPRESL_MINMOD)
       !! minmod(a,b) =.5 * (sign(1.,a) + sign(1.,b))*min(abs(a),abs(b))
       dT13 = minmod(dT1,dT3)       !! 0, dT1, or dT3
       dT24 = minmod(dT2,dT4)       !! 0, dT2, or dT4
       dTfinal = minmod(dT13,dT24)  !! 0, dT1, dT2, dT3, or dT4

       if (dTfinal == 0) then
          slfactors(:) = 0.
       elseif (dTfinal == dT1) then
          slfactors = (/1., 0., 0., 0./)
       elseif (dTfinal == dT2) then
          slfactors = (/0., 1., 0., 0./)
       elseif (dTfinal == dT3) then
          slfactors = (/0., 0., 1., 0./)
       elseif (dTfinal == dT4) then
          slfactors = (/0., 0., 0., 1./)
       end if

    case (HYPRESL_MC)
       !! mc(a,b) = (sign(1.,a)+sign(1.,b))*min(abs(a),.25*abs(a+b),abs(b))
       dT13 = mc(dT1,dT3)         !! 0, 2*dT1, 0.5*(dT1+dT3), or 2*dT3
       dT24 = mc(dT2,dT4)         !! 0, 2*dT2, 0.5*(dT2+dT4), or 2*dT4
       dTfinal = mc(dT13,dT24)    !! 0, 2*dT13, 0.5*(dT13+dT24), or 2*dT24

       !! Unlike minmod, the mc method can have rounding or precision errors because of all
       !! the adding. So instead of using an if construct to check for equality, we create this
       !! array of differences, which allows us to determine which result dTfinal is closest to.
       dTdiff = abs(dTfinal - (/ 0., dT1, dT2, dT3, dT4, 4*dT1, 4*dT2, 4*dT3, 4*dT4, &
                                 dT1+dT2, dT1+dT3, dT1+dT4, dT2+dT3, dT2+dT4, dT3+dT4, &
                                 0.25*(dT1+dT3), 0.25*(dT2+dT4), 0.25*(dT1+dT3)+dT2, &
                                 0.25*(dT1+dT3)+dT4, 0.25*(dT2+dT4)+dT1, 0.25*(dT2+dT4)+dT3, &
                                 0.25*(dT1+dT2+dT3+dT4) /))
       iloc = minloc(dTdiff,1)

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
          !!PRINT*, "*** gr_hypreCreateMatrix1BlkAnisoCond: MC ERROR ***"
          !!PRINT*, "* used regular averaging instead of slope-limiter *"
       end select

    case (HYPRESL_VANLEER)
       !! if (a*b <=0.) then
       !!    vanLeer(a,b)=0.
       !! else
       !!    vanLeer(a,b)=2.*a*b/(a+b)
       !! endif
       dT13 = vanLeer(dT1,dT3)
       dT24 = vanLeer(dT2,dT4)
       dTfinal = vanLeer(dT13,dT24)

       !! can't back-out what slfactors should be, use regular averaging
       !!PRINT*, "*** gr_hypreCreateMatrix1BlkAnisoCond: VANLEER ERROR ***"
       !!PRINT*, "* used regular averaging instead of slope-limiter *"
       slfactors(:) = 0.25
    case (HYPRESL_NONE)
       !! regular averaging
       slfactors(:) = 0.25
    end select

  end function

!! Encompassing NDIM >= 2 statement
#endif

end subroutine gr_hypreCreateMatrix1BlkAnisoCond
