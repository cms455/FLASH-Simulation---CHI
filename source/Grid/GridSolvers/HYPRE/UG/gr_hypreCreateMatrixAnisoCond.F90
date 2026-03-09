!!****if* source/Grid/GridSolvers/HYPRE/UG/gr_hypreCreateMatrixAnisoCond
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
!! ARGUMENTS
!! 
!!   iVar         : Variable on which the diffusion operation is performed (e.g., TEMP_VAR)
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
!!   Currently, gr_hypreCreateMatrixAnisoCond is called from Grid_advanceAnisoDiffusion with
!!   JacobiMatrix==.FALSE. only when the implicitness parameter theta passed to
!!   Grid_advanceAnisoDiffusion is 0.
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
                               gr_hypreSolverType, gr_hypreSlopeLimType
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
    Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, &
    Grid_getBlkCornerID, Grid_getCellCoords, Grid_getBlkData, Grid_getDeltas
  use Timers_interface, ONLY : Timers_start, Timers_stop 
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
                               GRID_PDE_BND_NEUMANN,   &
                               GRID_PDE_BND_DIRICHLET, &
                               GRID_PDE_DIFFCOEF_NCOMP
  use gr_hypreSlopeLimiters, ONLY : minmod, mc, vanLeer
  use Driver_interface, ONLY : Driver_abortFlash
  use Grid_data, ONLY : gr_geometry 
  
  implicit none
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
  real, PARAMETER :: TINY = 1.e-30
  integer :: ierr
  real, dimension(MDIM)     :: del
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits 
  integer :: datasize(MDIM), datasizeGC(MDIM)
  integer, parameter ::  mypart = 0  !! HYPRE part
  integer ::  var
  integer ::  blockID
  integer ::  nentries, stencil_indices(19)
  integer :: i, j, k,  lb
  integer, dimension(2,MDIM):: faces 
  integer :: offsets(19,3)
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
  real :: theta
  real :: dirichlet_multiplier  
  integer :: dir, ii
  real, allocatable :: faceAreas  (:,:,:,:)   
  real, allocatable :: BoxVal(:)
  real :: dx, dy, dz
  logical :: notLowerIBoundary, notUpperIBoundary
  logical :: notLowerJBoundary, notUpperJBoundary
  logical :: notLowerKBoundary, notUpperKBoundary
  logical :: doCrossTerms

  !!-----------------------------------------------------------------------
  !! Anisotropic diffuusion; intended for
  !! anisotropic heat conduction along magnetic fields with HYPRE.
  !! Clearly, this feature is intended for use with MHD.
  !! Pointers for face magnetic fields in each direction
  real, pointer, dimension(:,:,:,:) :: Bfcx, Bfcy, Bfcz
  real :: Bximh, Bxiph, Byimh, Byiph, Bzimh, Bziph
  real :: Bxjmh, Bxjph, Byjmh, Byjph, Bzjmh, Bzjph
  real :: Bxkmh, Bxkph, Bykmh, Bykph, Bzkmh, Bzkph
  real :: modB
  !!-----------------------------------------------------------------------
  integer :: cvarPARCOND, cvarPERPCOND, cvarCROSSCOND
  integer :: fvarMAG,     cvarMAGZ

  call Timers_start("hypreCreateMatrixAniso")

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

  cvarPARCOND   = iFactorsB(1)
  cvarPERPCOND  = iFactorsB(2)
  cvarCROSSCOND = iFactorsB(3)
#ifdef FLASH_DIFFU_SUPPORTANISO
  fvarMAG = MAG_FACE_VAR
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

  if(JacobiMatrix) then
     theta = alpha
     dirichlet_multiplier = 1.0
  else
     theta = alpha - 1.0
     dirichlet_multiplier = 0.0     
  end if
  
  ! HYPRE for anisotropic diffusion only supports 2D and 3D.
  ! This is meant to be used with multidimensional MHD.
  if (NDIM == 1) then
     call Driver_abortFlash&
       ('The HYPRE GridSolver for anisotropic diffusion is only available for multidimensional setups')
  elseif (NDIM == 2) then
     nentries = 9
  elseif (NDIM == 3) then
     nentries = 19 !(27-8)
  endif

  do i = 1, nentries
     stencil_indices(i) = i-1
  enddo
  
  var    = 0  !! var iterator.
  
  do lb = 1, blockCount 
     
     blockID = blockList(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
     call Grid_getBlkPtr(blockID, solnVec)
     call Grid_getDeltas(blockID, del)
     call Grid_getBlkBC (blockID, faces)

     dx = del(IAXIS)
     dy = del(JAXIS)
     dz = del(KAXIS)
     if (NDIM==2) dz = 1.    ! prevents divide by zero

     !! For anisotropic thermal conduction along magnetic fields
     ! Note that facevariables are only defined for multidimensional MHD
     call Grid_getBlkPtr(blockID, Bfcx, FACEX)
     call Grid_getBlkPtr(blockID, Bfcy, FACEY)
     if (NDIM > 2) call Grid_getBlkPtr(blockID, Bfcz, FACEZ)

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
     
     call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(JAXIS,:,:,:), datasizeGC)       
     
#if NDIM == 3
     
     call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
          blkLimitsGC(LOW,:), faceAreas(KAXIS,:,:,:), datasizeGC)   
#endif
     
     
     ii = 1
     BoxVal = 0.0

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

     !! We construct the matrix A (of AX=b) here, without taking into account
     !! those values in GC regions. In other words, BoxVal at
     !! ii = blkLimits(LOW,IAXIS) or blkLimits(HIGH, IAXIS) does not
     !! include condimh or condiph in this do-loop.
     !! We include these in the below by calling gr_hypreApplyBcToFace separately.
     do i = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
        do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
           do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)      
              !print*,JacobiMatrix;stop

              !! X FLUXES
              isocondimh = 0.
              isocondiph = 0.
              anicondimh = 0.
              anicondiph = 0.
              crosscondimh = 0.
              crosscondiph = 0.
              Bximh = 0.
              Bxiph = 0.
              Byimh = 0.
              Byiph = 0.              
              Bzimh = 0.
              Bziph = 0.              
              modB = 0.

              notLowerIBoundary = .FALSE.
              notUpperIBoundary = .FALSE.
              notLowerJBoundary = .FALSE.
              notUpperJBoundary = .FALSE.
              notLowerKBoundary = .FALSE.
              notUpperKBoundary = .FALSE.

              if ((i /= blkLimits(LOW, IAXIS)) .or. (faces(1,IAXIS) == NOT_BOUNDARY)) notLowerIBoundary = .TRUE.
              if ((i /= blkLimits(HIGH, IAXIS)) .or. (faces(2,IAXIS) == NOT_BOUNDARY)) notUpperIBoundary = .TRUE.
              if ((j /= blkLimits(LOW, JAXIS)) .or. (faces(1,JAXIS) == NOT_BOUNDARY)) notLowerJBoundary = .TRUE.
              if ((j /= blkLimits(HIGH, JAXIS)) .or. (faces(2,JAXIS) == NOT_BOUNDARY)) notUpperJBoundary = .TRUE.
#if NDIM == 3
              if ((k /= blkLimits(LOW, KAXIS)) .or. (faces(1,KAXIS) == NOT_BOUNDARY)) notLowerKBoundary = .TRUE.
              if ((k /= blkLimits(HIGH, KAXIS)) .or. (faces(2,KAXIS) == NOT_BOUNDARY)) notUpperKBoundary = .TRUE.
#endif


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


              !! i-1,j,k
              if (notLowerIBoundary) then                         
                 isocondimh = 0.5*(solnVec(cvarPERPCOND,i-1,j,k) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(IAXIS,i,j,k)
                 anicondimh = 0.5*(solnVec(cvarPARCOND,i-1,j,k) + solnVec(cvarPARCOND,i,j,k))*faceAreas(IAXIS,i,j,k) - isocondimh
                 if (doCrossTerms) &
                      crosscondimh = gfact*0.5*(solnVec(cvarCROSSCOND,i-1,j,k) + &
                           solnVec(cvarCROSSCOND,i,j,k))*faceAreas(IAXIS,i,j,k)
                 Bximh = Bfcx(fvarMAG,i,j,k)
                 Byimh = 0.25*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k) + &
                         Bfcy(fvarMAG,i-1,j,k) + Bfcy(fvarMAG,i-1,j+1,k))
                 Bzimh = 0.5*(solnVec(cvarMAGZ,i-1,j,k) + solnVec(cvarMAGZ,i,j,k))
#if NDIM == 3
                 Bzimh = 0.25*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1) + &
                         Bfcz(fvarMAG,i-1,j,k) + Bfcz(fvarMAG,i-1,j,k+1))
#endif             
                 modB = sqrt(Bximh**2+Byimh**2+Bzimh**2+TINY)
                 Bximh = Bximh/modB
                 Byimh = Byimh/modB
                 Bzimh = Bzimh/modB
                 BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*(isocondimh + anicondimh*Bximh**2)/dx
                 if (notLowerJBoundary) BoxVal(ii+1) = BoxVal(ii+1) + theta*dt*slimy(3)*anicondimh*Bximh*Byimh/dy
                 if (notUpperJBoundary) BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*slimy(1)*anicondimh*Bximh*Byimh/dy
                 if (doCrossTerms) then
                    if (notLowerJBoundary) BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*slimy(3)*crosscondimh*Bzimh/dy
                    if (notUpperJBoundary) BoxVal(ii+1) = BoxVal(ii+1) + theta*dt*slimy(1)*crosscondimh*Bzimh/dy
                 end if
#if NDIM == 3
                 if (notLowerKBoundary) BoxVal(ii+1) = BoxVal(ii+1) + theta*dt*slimz(4)*anicondimh*Bximh*Bzimh/dz
                 if (notUpperKBoundary) BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*slimz(2)*anicondimh*Bximh*Bzimh/dz
                 if (doCrossTerms) then
                    if (notLowerKBoundary) BoxVal(ii+1) = BoxVal(ii+1) + theta*dt*slimz(4)*crosscondimh*Byimh/dz
                    if (notUpperKBoundary) BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*slimz(2)*crosscondimh*Byimh/dz
                 end if
#endif             
              end if
              
              !! i+1,j,k
              if (notUpperIBoundary) then                         
                 isocondiph = 0.5*(solnVec(cvarPERPCOND,i,j,k) + solnVec(cvarPERPCOND,i+1,j,k))*faceAreas(IAXIS,i+1,j,k)
                 anicondiph = 0.5*(solnVec(cvarPARCOND,i,j,k) + solnVec(cvarPARCOND,i+1,j,k))*faceAreas(IAXIS,i+1,j,k) - isocondiph
                 if (doCrossTerms) &
                      crosscondiph = gfact*0.5*(solnVec(cvarCROSSCOND,i,j,k) + &
                           solnVec(cvarCROSSCOND,i+1,j,k))*faceAreas(IAXIS,i+1,j,k)
                 Bxiph = Bfcx(fvarMAG,i+1,j,k)
                 Byiph = 0.25*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k) + &
                         Bfcy(fvarMAG,i+1,j,k) + Bfcy(fvarMAG,i+1,j+1,k))
                 Bziph = 0.5*(solnVec(cvarMAGZ,i,j,k) + solnVec(cvarMAGZ,i+1,j,k))
#if NDIM == 3
                 Bziph = 0.25*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1) + &
                         Bfcz(fvarMAG,i+1,j,k) + Bfcz(fvarMAG,i+1,j,k+1))
#endif             
                 modB = sqrt(Bxiph**2+Byiph**2+Bziph**2+TINY)
                 Bxiph = Bxiph/modB
                 Byiph = Byiph/modB
                 Bziph = Bziph/modB
                 BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*(isocondiph + anicondiph*Bxiph**2)/dx
                 if (notLowerJBoundary) BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*slipy(4)*anicondiph*Bxiph*Byiph/dy
                 if (notUpperJBoundary) BoxVal(ii+2) = BoxVal(ii+2) + theta*dt*slipy(2)*anicondiph*Bxiph*Byiph/dy
                 if (doCrossTerms) then
                    if (notLowerJBoundary) BoxVal(ii+2) = BoxVal(ii+2) + theta*dt*slipy(4)*crosscondiph*Bziph/dy
                    if (notUpperJBoundary) BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*slipy(2)*crosscondiph*Bziph/dy
                 end if
#if NDIM == 3
                 if (notLowerKBoundary) BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*slipz(3)*anicondiph*Bxiph*Bziph/dz
                 if (notUpperKBoundary) BoxVal(ii+2) = BoxVal(ii+2) + theta*dt*slipz(1)*anicondiph*Bxiph*Bziph/dz
                 if (doCrossTerms) then
                    if (notLowerKBoundary) BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*slipz(3)*crosscondiph*Byiph/dz
                    if (notUpperKBoundary) BoxVal(ii+2) = BoxVal(ii+2) + theta*dt*slipz(1)*crosscondiph*Byiph/dz
                 end if
#endif             
              end if

              !! i,j,k              
              BoxVal(ii) = BoxVal(ii) + theta*dt*(isocondimh+isocondiph+anicondimh*Bximh**2+anicondiph*Bxiph**2)/dx

              !! Some terms sort of apply part of the Neumann boundary condition
              !! e.g., terms with d/dy dependency along i-boundaries, so we need
              !! to make sure imh values are defined on lower i-boundary
              if (.not. notLowerIBoundary) then
                 anicondimh = (solnVec(cvarPARCOND,i,j,k)-solnVec(cvarPERPCOND,i,j,k))*faceAreas(IAXIS,i,j,k)
                 if (doCrossTerms) &
                      crosscondimh = gfact*solnVec(cvarCROSSCOND,i,j,k)*faceAreas(IAXIS,i,j,k)
                 Bximh = Bfcx(fvarMAG,i,j,k)
                 Byimh = 0.5*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k))
                 Bzimh = solnVec(cvarMAGZ,i,j,k)
#if NDIM == 3
                 Bzimh = 0.5*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1))
#endif             
                 modB = sqrt(Bximh**2+Byimh**2+Bzimh**2+TINY)
                 Bximh = Bximh/modB
                 Byimh = Byimh/modB
                 Bzimh = Bzimh/modB
              end if
              if (.not. notUpperIBoundary) then
                 anicondiph = (solnVec(cvarPARCOND,i,j,k)-solnVec(cvarPERPCOND,i,j,k))*faceAreas(IAXIS,i+1,j,k)
                 if (doCrossTerms) &
                      crosscondiph = gfact*solnVec(cvarCROSSCOND,i,j,k)*faceAreas(IAXIS,i+1,j,k)
                 Bxiph = Bfcx(fvarMAG,i+1,j,k)
                 Byiph = 0.5*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k))
                 Bziph = solnVec(cvarMAGZ,i,j,k)
#if NDIM == 3
                 Bziph = 0.5*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1))
#endif             
                 modB = sqrt(Bxiph**2+Byiph**2+Bziph**2+TINY)
                 Bxiph = Bxiph/modB
                 Byiph = Byiph/modB
                 Bziph = Bziph/modB
              end if

              !! i,j,k              
              if (notLowerJBoundary) then
                 BoxVal(ii) = BoxVal(ii) + theta*dt*(slimy(4)*anicondimh*Bximh*Byimh - slipy(3)*anicondiph*Bxiph*Byiph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) - theta*dt*(slimy(4)*crosscondimh*Bzimh - slipy(3)*crosscondiph*Bziph)/dy
              end if
              if (notUpperJBoundary) then
                 BoxVal(ii) = BoxVal(ii) - theta*dt*(slimy(2)*anicondimh*Bximh*Byimh - slipy(1)*anicondiph*Bxiph*Byiph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) + theta*dt*(slimy(2)*crosscondimh*Bzimh - slipy(1)*crosscondiph*Bziph)/dy
              end if

              !! i,j-1,k
              if (notLowerJBoundary) then
                 BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*(slimy(4)*anicondimh*Bximh*Byimh - slipy(3)*anicondiph*Bxiph*Byiph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii+3) = BoxVal(ii+3) + theta*dt*(slimy(4)*crosscondimh*Bzimh - slipy(3)*crosscondiph*Bziph)/dy
              end if

              !! i,j+1,k
              if (notUpperJBoundary) then
                 BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*(slimy(2)*anicondimh*Bximh*Byimh - slipy(1)*anicondiph*Bxiph*Byiph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii+4) = BoxVal(ii+4) - theta*dt*(slimy(2)*crosscondimh*Bzimh - slipy(1)*crosscondiph*Bziph)/dy
              end if
 
              !! i-1,j-1,k
              if (notLowerIBoundary .AND. notLowerJBoundary) then
                 BoxVal(ii+5) = BoxVal(ii+5) - slimy(3)*theta*dt*anicondimh*Bximh*Byimh/dy
                 if (doCrossTerms) &
                      BoxVal(ii+5) = BoxVal(ii+5) + slimy(3)*theta*dt*crosscondimh*Bzimh/dy
              end if

              !! i+1,j-1,k
              if (notUpperIBoundary .AND. notLowerJBoundary) then
                 BoxVal(ii+6) = BoxVal(ii+6) + slipy(4)*theta*dt*anicondiph*Bxiph*Byiph/dy
                 if (doCrossTerms) &
                      BoxVal(ii+6) = BoxVal(ii+6) - slipy(4)*theta*dt*crosscondiph*Bziph/dy
              end if

              !! i-1,j+1,k
              if (notLowerIBoundary .AND. notUpperJBoundary) then
                 BoxVal(ii+7) = BoxVal(ii+7) + slimy(1)*theta*dt*anicondimh*Bximh*Byimh/dy
                 if (doCrossTerms) &
                      BoxVal(ii+7) = BoxVal(ii+7) - slimy(1)*theta*dt*crosscondimh*Bzimh/dy
              end if

              !! i+1,j+1,k
              if (notUpperIBoundary .AND. notUpperJBoundary) then
                 BoxVal(ii+8) = BoxVal(ii+8) - slipy(2)*theta*dt*anicondiph*Bxiph*Byiph/dy
                 if (doCrossTerms) &
                      BoxVal(ii+8) = BoxVal(ii+8) + slipy(2)*theta*dt*crosscondiph*Bziph/dy
              end if

#if NDIM == 3
              !! i,j,k              
              if (notLowerKBoundary) then
                 BoxVal(ii) = BoxVal(ii) + theta*dt*(slimz(3)*anicondimh*Bximh*Bzimh - slipz(4)*anicondiph*Bxiph*Bziph)/dz
                  if (doCrossTerms) &
                       BoxVal(ii) = BoxVal(ii) + theta*dt*(slimz(3)*crosscondimh*Byimh - slipz(4)*crosscondiph*Byiph)/dz
              end if
              if (notUpperKBoundary) then
                 BoxVal(ii) = BoxVal(ii) - theta*dt*(slimz(1)*anicondimh*Bximh*Bzimh - slipz(2)*anicondiph*Bxiph*Bziph)/dz
                  if (doCrossTerms) &
                       BoxVal(ii) = BoxVal(ii) - theta*dt*(slimz(1)*crosscondimh*Byimh - slipz(2)*crosscondiph*Byiph)/dz
              end if

              !! i,j,k-1
              if (notLowerKBoundary) then
                  BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*(slimz(3)*anicondimh*Bximh*Bzimh - slipz(4)*anicondiph*Bxiph*Bziph)/dz
                  if (doCrossTerms) &
                       BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*(slimz(3)*crosscondimh*Byimh - slipz(4)*crosscondiph*Byiph)/dz
              end if

              !! i,j,k+1
              if (notUpperKBoundary) then
                 BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*(slimz(1)*anicondimh*Bximh*Bzimh - slipz(2)*anicondiph*Bxiph*bziph)/dz
                 if (doCrossTerms) &
                      BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*(slimz(1)*crosscondimh*Byimh - slipz(2)*crosscondiph*Byiph)/dz
              end if

              !! i-1,j,k-1
              if (notLowerIBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+11) = BoxVal(ii+11) - theta*dt*slimz(4)*anicondimh*Bximh*Bzimh/dz
                 if (doCrossTerms) BoxVal(ii+11) = BoxVal(ii+11) - theta*dt*slimz(4)*crosscondimh*Byimh/dz
              end if

              !! i-1,j,k+1
              if (notLowerIBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+12) = BoxVal(ii+12) + theta*dt*slimz(2)*anicondimh*Bximh*Bzimh/dz
                 if (doCrossTerms) BoxVal(ii+12) = BoxVal(ii+12) + theta*dt*slimz(2)*crosscondimh*Byimh/dz
              end if

              !! i+1,j,k-1
              if (notUpperIBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+13) = BoxVal(ii+13) + theta*dt*slipz(3)*anicondiph*Bxiph*Bziph/dz
                 if (doCrossTerms) BoxVal(ii+13) = BoxVal(ii+13) + theta*dt*slipz(3)*crosscondiph*Byiph/dz
              end if

              !! i+1,j,k+1
              if (notUpperIBoundary .AND. notUpperKboundary) then
                 BoxVal(ii+14) = BoxVal(ii+14) - theta*dt*slipz(1)*anicondiph*Bxiph*Bziph/dz
                 if (doCrossTerms) BoxVal(ii+14) = BoxVal(ii+14) - theta*dt*slipz(1)*crosscondiph*Byiph/dz
              end if
#endif             

              !! Y FLUXES
              isocondjmh = 0.
              isocondjph = 0.
              anicondjmh = 0.
              anicondjph = 0.
              crosscondjmh = 0.
              crosscondjph = 0.
              Bxjmh = 0.
              Bxjph = 0.
              Byjmh = 0.
              Byjph = 0.              
              Bzjmh = 0.
              Bzjph = 0.              
              modB = 0.

              !! i,j-1,k
              if (notLowerJBoundary) then                         
                 isocondjmh = 0.5*(solnVec(cvarPERPCOND,i,j-1,k) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(JAXIS,i,j,k)
                 anicondjmh = 0.5*(solnVec(cvarPARCOND,i,j-1,k) + solnVec(cvarPARCOND,i,j,k))*faceAreas(JAXIS,i,j,k) - isocondjmh
                 if (doCrossTerms) &
                      crosscondjmh = gfact*0.5*(solnVec(cvarCROSSCOND,i,j-1,k) + &
                           solnVec(cvarCROSSCOND,i,j,k))*faceAreas(JAXIS,i,j,k)
                 Bxjmh = 0.25*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k) + &
                         Bfcx(fvarMAG,i,j-1,k) + Bfcx(fvarMAG,i+1,j-1,k))
                 Byjmh = Bfcy(fvarMAG,i,j,k)
                 Bzjmh = 0.5*(solnVec(cvarMAGZ,i,j-1,k) + solnVec(cvarMAGZ,i,j,k))
#if NDIM == 3
                 Bzjmh = 0.25*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1) + &
                         Bfcz(fvarMAG,i,j-1,k) + Bfcz(fvarMAG,i,j-1,k+1))
#endif             
                 modB = sqrt(Bxjmh**2+Byjmh**2+Bzjmh**2+TINY)
                 Bxjmh = Bxjmh/modB
                 Byjmh = Byjmh/modB
                 Bzjmh = Bzjmh/modB
                 BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*(isocondjmh + anicondjmh*Byjmh**2)/dy
                 if (notLowerIBoundary) BoxVal(ii+3) = BoxVal(ii+3) + theta*dt*sljmx(4)*anicondjmh*Byjmh*Bxjmh/dx
                 if (notUpperIBoundary) BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*sljmx(2)*anicondjmh*Byjmh*Bxjmh/dx
                 if (doCrossTerms) then
                    if (notLowerIBoundary) BoxVal(ii+3) = BoxVal(ii+3) + theta*dt*sljmx(4)*crosscondjmh*Bzjmh/dx
                    if (notUpperIBoundary) BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*sljmx(2)*crosscondjmh*Bzjmh/dx
                 end if
#if NDIM == 3
                 if (notLowerKBoundary) BoxVal(ii+3) = BoxVal(ii+3) + theta*dt*sljmz(3)*anicondjmh*Byjmh*Bzjmh/dz
                 if (notUpperKBoundary) BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*sljmz(1)*anicondjmh*Byjmh*Bzjmh/dz
                 if (doCrossTerms) then
                    if (notLowerKBoundary) BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*sljmz(3)*crosscondjmh*Bxjmh/dz
                    if (notUpperKBoundary) BoxVal(ii+3) = BoxVal(ii+3) + theta*dt*sljmz(1)*crosscondjmh*Bxjmh/dz
                 end if
#endif             
              end if
              
              !! i,j+1,k
              if (notUpperJBoundary) then                         
                 isocondjph = 0.5*(solnVec(cvarPERPCOND,i,j+1,k) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(JAXIS,i,j+1,k)
                 anicondjph = 0.5*(solnVec(cvarPARCOND,i,j+1,k) + solnVec(cvarPARCOND,i,j,k))*faceAreas(JAXIS,i,j+1,k) - isocondjph
                 if (doCrossTerms) &
                      crosscondjph = gfact*0.5*(solnVec(cvarCROSSCOND,i,j+1,k) + &
                           solnVec(cvarCROSSCOND,i,j,k))*faceAreas(JAXIS,i,j+1,k)
                 Bxjph = 0.25*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k) + &
                         Bfcx(fvarMAG,i,j+1,k) + Bfcx(fvarMAG,i+1,j+1,k))
                 Byjph = Bfcy(fvarMAG,i,j+1,k)
                 Bzjph = 0.5*(solnVec(cvarMAGZ,i,j+1,k) + solnVec(cvarMAGZ,i,j,k))
#if NDIM == 3
                 Bzjph = 0.25*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1) + &
                         Bfcz(fvarMAG,i,j+1,k) + Bfcz(fvarMAG,i,j+1,k+1))
#endif             
                 modB = sqrt(Bxjph**2+Byjph**2+Bzjph**2+TINY)
                 Bxjph = Bxjph/modB
                 Byjph = Byjph/modB
                 Bzjph = Bzjph/modB
                 BoxVal(ii+4) = BoxVal(ii+4) - theta*dt*(isocondjph + anicondjph*Byjph**2)/dy
                 if (notLowerIBoundary) BoxVal(ii+4) = BoxVal(ii+4) - theta*dt*sljpx(3)*anicondjph*Byjph*Bxjph/dx
                 if (notUpperIBoundary) BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*sljpx(1)*anicondjph*Byjph*Bxjph/dx
                 if (doCrossTerms) then
                    if (notLowerIBoundary) BoxVal(ii+4) = BoxVal(ii+4) - theta*dt*sljpx(3)*crosscondjph*Bzjph/dx
                    if (notUpperIBoundary) BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*sljpx(1)*crosscondjph*Bzjph/dx
                 end if
#if NDIM == 3
                 if (notLowerKBoundary) BoxVal(ii+4) = BoxVal(ii+4) - theta*dt*sljpz(4)*anicondjph*Byjph*Bzjph/dz
                 if (notUpperKBoundary) BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*sljpz(2)*anicondjph*Byjph*Bzjph/dz
                 if (doCrossTerms) then
                    if (notLowerKBoundary) BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*sljpz(4)*crosscondjph*Bxjph/dz
                    if (notUpperKBoundary) BoxVal(ii+4) = BoxVal(ii+4) - theta*dt*sljpz(2)*crosscondjph*Bxjph/dz
                 end if
#endif             
              end if
              
              !! i,j,k              
              BoxVal(ii) = BoxVal(ii) + theta*dt*(isocondjmh+isocondjph+anicondjmh*Byjmh**2+anicondjph*Byjph**2)/dy

              !! Some terms sort of apply part of the Neumann boundary condition
              !! e.g., terms with d/dx dependency along j-boundaries, so we need
              !! to make sure jmh values are defined on lower j-boundary
              if (.not. notLowerJBoundary) then
                 anicondjmh = (solnVec(cvarPARCOND,i,j,k)-solnVec(cvarPERPCOND,i,j,k))*faceAreas(JAXIS,i,j,k)
                 if (doCrossTerms) &
                      crosscondjmh = gfact*solnVec(cvarCROSSCOND,i,j,k)*faceAreas(JAXIS,i,j,k)
                 Bxjmh = 0.5*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k))
                 Byjmh = Bfcy(fvarMAG,i,j,k)
                 Bzjmh = solnVec(cvarMAGZ,i,j,k)
#if NDIM == 3
                 Bzjmh = 0.5*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1))
#endif             
                 modB = sqrt(Bxjmh**2+Byjmh**2+Bzjmh**2+TINY)
                 Bxjmh = Bxjmh/modB
                 Byjmh = Byjmh/modB
                 Bzjmh = Bzjmh/modB
              end if
              if (.not. notUpperJBoundary) then
                 anicondjph = (solnVec(cvarPARCOND,i,j,k)-solnVec(cvarPERPCOND,i,j,k))*faceAreas(JAXIS,i,j+1,k)
                 if (doCrossTerms) &
                      crosscondjph = gfact*solnVec(cvarCROSSCOND,i,j,k)*faceAreas(JAXIS,i,j+1,k)
                 Bxjph = 0.5*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k))
                 Byjph = Bfcy(fvarMAG,i,j+1,k)
                 Bzjph = solnVec(cvarMAGZ,i,j,k)
#if NDIM == 3
                 Bzjph = 0.5*(Bfcz(fvarMAG,i,j,k) + Bfcz(fvarMAG,i,j,k+1))
#endif             
                 modB = sqrt(Bxjph**2+Byjph**2+Bzjph**2+TINY)
                 Bxjph = Bxjph/modB
                 Byjph = Byjph/modB
                 Bzjph = Bzjph/modB
              end if

              !! i,j,k              
              if (notLowerIBoundary) then
                 BoxVal(ii) = BoxVal(ii) + theta*dt*(sljmx(3)*anicondjmh*Bxjmh*Byjmh - sljpx(4)*anicondjph*Bxjph*Byjph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) + theta*dt*(sljmx(3)*crosscondjmh*Bzjmh - sljpx(4)*crosscondjph*Bzjph)/dx
              end if
              if (notUpperIBoundary) then
                 BoxVal(ii) = BoxVal(ii) - theta*dt*(sljmx(1)*anicondjmh*Bxjmh*Byjmh - sljpx(2)*anicondjph*Bxjph*Byjph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) - theta*dt*(sljmx(1)*crosscondjmh*Bzjmh - sljpx(2)*crosscondjph*Bzjph)/dx
              end if

              !! i-1,j,k
              if (notLowerIBoundary) then
                 BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*(sljmx(3)*anicondjmh*Bxjmh*Byjmh - sljpx(4)*anicondjph*Bxjph*Byjph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*(sljmx(3)*crosscondjmh*Bzjmh - sljpx(4)*crosscondjph*Bzjph)/dx
              end if

              !! i+1,j,k
              if (notUpperIBoundary) then
                 BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*(sljpx(2)*anicondjph*Bxjph*Byjph - sljmx(1)*anicondjmh*Bxjmh*Byjmh)/dx
                 if (doCrossTerms) &
                      BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*(sljpx(2)*crosscondjph*Bzjph - sljmx(1)*crosscondjmh*Bzjmh)/dx
              end if

              !! i-1,j-1,k
              if (notLowerIBoundary .AND. notLowerJBoundary) then 
                 BoxVal(ii+5) = BoxVal(ii+5) - theta*dt*sljmx(4)*anicondjmh*Bxjmh*Byjmh/dx
                 if (doCrossTerms) BoxVal(ii+5) = BoxVal(ii+5) - theta*dt*sljmx(4)*crosscondjmh*Bzjmh/dx
              end if

              !! i+1,j-1,k
              if (notUpperIBoundary .AND. notLowerJBoundary) then
                 BoxVal(ii+6) = BoxVal(ii+6) + theta*dt*sljmx(2)*anicondjmh*Bxjmh*Byjmh/dx
                 if (doCrossTerms) BoxVal(ii+6) = BoxVal(ii+6) + theta*dt*sljmx(2)*crosscondjmh*Bzjmh/dx
              end if

              !! i-1,j+1,k
              if (notLowerIBoundary .AND. notUpperJBoundary) then
                 BoxVal(ii+7) = BoxVal(ii+7) + theta*dt*sljpx(3)*anicondjph*Bxjph*Byjph/dx
                 if (doCrossTerms) BoxVal(ii+7) = BoxVal(ii+7) + theta*dt*sljpx(3)*crosscondjph*Bzjph/dx
              end if

              !! i+1,j+1,k
              if (notUpperIBoundary .AND. notUpperJBoundary) then
                 BoxVal(ii+8) = BoxVal(ii+8) - theta*dt*sljpx(1)*anicondjph*Bxjph*Byjph/dx
                 if (doCrossTerms) BoxVal(ii+8) = BoxVal(ii+8) - theta*dt*sljpx(1)*crosscondjph*Bzjph/dx
              end if

#if NDIM == 3
              !! i,j,k              
              if (notLowerKBoundary) then
                 BoxVal(ii) = BoxVal(ii) + theta*dt*(sljmz(4)*anicondjmh*Byjmh*Bzjmh - sljpz(3)*anicondjph*Byjph*Bzjph)/dz
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) - theta*dt*(sljmz(4)*crosscondjmh*Bxjmh - sljpz(3)*crosscondjph*Bxjph)/dz
              end if
              if (notUpperKBoundary) then
                 BoxVal(ii) = BoxVal(ii) - theta*dt*(sljmz(2)*anicondjmh*Byjmh*Bzjmh - sljpz(1)*anicondjph*Byjph*Bzjph)/dz
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) + theta*dt*(sljmz(2)*crosscondjmh*Bxjmh - sljpz(1)*crosscondjph*Bxjph)/dz
              end if

              !! i,j,k-1
              if (notLowerKBoundary) then
                 BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*(sljmz(4)*anicondjmh*Byjmh*Bzjmh - sljpz(3)*anicondjph*Byjph*Bzjph)/dz
                 if (doCrossTerms) &
                      BoxVal(ii+9) = BoxVal(ii+9) + theta*dt*(sljmz(4)*crosscondjmh*Bxjmh - sljpz(3)*crosscondjph*Bxjph)/dz
              end if

              !! i,j,k+1
              if (notUpperKBoundary) then
                 BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*(sljmz(2)*anicondjmh*Byjmh*Bzjmh - sljpz(1)*anicondjph*Byjph*Bzjph)/dz
                 if (doCrossTerms) &
                      BoxVal(ii+10) = BoxVal(ii+10) - theta*dt*(sljmz(2)*crosscondjmh*Bxjmh - sljpz(1)*crosscondjph*Bxjph)/dz
              end if

              !! i,j-1,k-1
              if (notLowerJBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+15) = BoxVal(ii+15) - theta*dt*sljmz(3)*anicondjmh*Byjmh*Bzjmh/dz
                 if (doCrossTerms) BoxVal(ii+15) = BoxVal(ii+15) + theta*dt*sljmz(3)*crosscondjmh*Bxjmh/dz
              end if

              !! i,j+1,k-1
              if (notUpperJBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+16) = BoxVal(ii+16) + theta*dt*sljpz(4)*anicondjph*Byjph*Bzjph/dz
                 if (doCrossTerms) BoxVal(ii+16) = BoxVal(ii+16) - theta*dt*sljpz(4)*crosscondjph*Bxjph/dz
              end if

              !! i,j-1,k+1
              if (notLowerJBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+17) = BoxVal(ii+17) + theta*dt*sljmz(1)*anicondjmh*Byjmh*Bzjmh/dz
                 if (doCrossTerms) BoxVal(ii+17) = BoxVal(ii+17) - theta*dt*sljmz(1)*crosscondjmh*Bxjmh/dz
              end if

              !! i,j+1,k+1
              if (notUpperJBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+18) = BoxVal(ii+18) - theta*dt*sljpz(2)*anicondjph*Byjph*Bzjph/dz
                 if (doCrossTerms) BoxVal(ii+18) = BoxVal(ii+18) + theta*dt*sljpz(2)*crosscondjph*Bxjph/dz
              end if
#endif             

#if NDIM == 3
              !! Z FLUXES
              isocondkmh = 0.
              isocondkph = 0.
              anicondkmh = 0.
              anicondkph = 0.
              crosscondkmh = 0.
              crosscondkph = 0.
              Bxkmh = 0.
              Bxkph = 0.
              Bykmh = 0.
              Bykph = 0.              
              Bzkmh = 0.
              Bzkph = 0.              
              modB = 0.
              
              !! i,j,k-1
              if (notLowerKBoundary) then
                 isocondkmh = 0.5*(solnVec(cvarPERPCOND,i,j,k-1) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(KAXIS,i,j,k)
                 anicondkmh = 0.5*(solnVec(cvarPARCOND,i,j,k-1) + solnVec(cvarPARCOND,i,j,k))*faceAreas(KAXIS,i,j,k) - isocondkmh
                 if (doCrossTerms) &
                      crosscondkmh = gfact*0.5*(solnVec(cvarCROSSCOND,i,j,k-1) + &
                           solnVec(cvarCROSSCOND,i,j,k))*faceAreas(KAXIS,i,j,k)
                 Bxkmh = 0.25*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k) + &
                         Bfcx(fvarMAG,i,j,k-1) + Bfcx(fvarMAG,i+1,j,k-1))
                 Bykmh = 0.25*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k) + &
                         Bfcy(fvarMAG,i,j,k-1) + Bfcy(fvarMAG,i,j+1,k-1))
                 Bzkmh = Bfcz(fvarMAG,i,j,k)
                 modB = sqrt(Bxkmh**2+Bykmh**2+Bzkmh**2+TINY)
                 Bxkmh = Bxkmh/modB
                 Bykmh = Bykmh/modB
                 Bzkmh = Bzkmh/modB
                 BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*(isocondkmh + anicondkmh*Bzkmh**2)/dz
                 if (notLowerJBoundary) BoxVal(ii+9) = BoxVal(ii+9) + theta*dt*slkmy(4)*anicondkmh*Bzkmh*Bykmh/dy
                 if (notUpperJBoundary) BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*slkmy(2)*anicondkmh*Bzkmh*Bykmh/dy
                 if (notLowerIBoundary) BoxVal(ii+9) = BoxVal(ii+9) + theta*dt*slkmx(3)*anicondkmh*Bzkmh*Bxkmh/dx
                 if (notUpperIBoundary) BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*slkmx(1)*anicondkmh*Bzkmh*Bxkmh/dx
                 if (doCrossTerms) then
                    if (notLowerJBoundary) BoxVal(ii+9) = BoxVal(ii+9) + theta*dt*slkmy(4)*crosscondkmh*Bxkmh/dy
                    if (notUpperJBoundary) BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*slkmy(2)*crosscondkmh*Bxkmh/dy
                    if (notLowerIBoundary) BoxVal(ii+9) = BoxVal(ii+9) - theta*dt*slkmx(3)*crosscondkmh*Bykmh/dx
                    if (notUpperIBoundary) BoxVal(ii+9) = BoxVal(ii+9) + theta*dt*slkmx(1)*crosscondkmh*Bykmh/dx
                 end if
              end if
              
              !! i,j,k+1
              if (notUpperKBoundary) then
                 isocondkph = 0.5*(solnVec(cvarPERPCOND,i,j,k+1) + solnVec(cvarPERPCOND,i,j,k))*faceAreas(KAXIS,i,j,k+1)
                 anicondkph = 0.5*(solnVec(cvarPARCOND,i,j,k+1) + solnVec(cvarPARCOND,i,j,k))*faceAreas(KAXIS,i,j,k+1) - isocondkph
                 if (doCrossTerms) &
                      crosscondkph = gfact*0.5*(solnVec(cvarCROSSCOND,i,j,k+1) + &
                           solnVec(cvarCROSSCOND,i,j,k))*faceAreas(KAXIS,i,j,k+1)
                 Bxkph = 0.25*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k) + &
                         Bfcx(fvarMAG,i,j,k+1) + Bfcx(fvarMAG,i+1,j,k+1))
                 Bykph = 0.25*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k) + &
                         Bfcy(fvarMAG,i,j,k+1) + Bfcy(fvarMAG,i,j+1,k+1))
                 Bzkph = Bfcz(fvarMAG,i,j,k+1)
                 modB = sqrt(Bxkph**2+Bykph**2+Bzkph**2+TINY)
                 Bxkph = Bxkph/modB
                 Bykph = Bykph/modB
                 Bzkph = Bzkph/modB
                 BoxVal(ii+10) = BoxVal(ii+10) - theta*dt*(isocondkph + anicondkph*Bzkph**2)/dz
                 if (notLowerJBoundary) BoxVal(ii+10) = BoxVal(ii+10) - theta*dt*slkpy(3)*anicondkph*Bzkph*Bykph/dy
                 if (notUpperJBoundary) BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*slkpy(1)*anicondkph*Bzkph*Bykph/dy
                 if (notLowerIBoundary) BoxVal(ii+10) = BoxVal(ii+10) - theta*dt*slkpx(4)*anicondkph*Bzkph*Bxkph/dx
                 if (notUpperIBoundary) BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*slkpx(2)*anicondkph*Bzkph*Bxkph/dx
                 if (doCrossTerms) then
                    if (notLowerJBoundary) BoxVal(ii+10) = BoxVal(ii+10) - theta*dt*slkpy(3)*crosscondkph*Bxkph/dy
                    if (notUpperJBoundary) BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*slkpy(1)*crosscondkph*Bxkph/dy
                    if (notLowerIBoundary) BoxVal(ii+10) = BoxVal(ii+10) + theta*dt*slkpx(4)*crosscondkph*Bykph/dx
                    if (notUpperIBoundary) BoxVal(ii+10) = BoxVal(ii+10) - theta*dt*slkpx(2)*crosscondkph*Bykph/dx
                 end if
              end if
              
              !! i,j,k              
              BoxVal(ii) = BoxVal(ii) + theta*dt*(isocondkmh + isocondkph + anicondkmh*Bzkmh**2 + anicondkph*Bzkph**2)/dz

              !! Some terms sort of apply part of the Neumann boundary condition
              !! e.g., terms with d/dy dependency along k-boundaries, so we need
              !! to make sure kmh values are defined on lower k-boundary
              if (.not. notLowerKBoundary) then
                 anicondkmh = (solnVec(cvarPARCOND,i,j,k)-solnVec(cvarPERPCOND,i,j,k))*faceAreas(KAXIS,i,j,k)
                 if (doCrossTerms) &
                      crosscondkmh = gfact*solnVec(cvarCROSSCOND,i,j,k)*faceAreas(KAXIS,i,j,k)
                 Bxkmh = 0.5*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k))
                 Bykmh = 0.5*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k))
                 Bzkmh = Bfcz(fvarMAG,i,j,k)
                 modB = sqrt(Bxkmh**2+Bykmh**2+Bzkmh**2+TINY)
                 Bxkmh = Bxkmh/modB
                 Bykmh = Bykmh/modB
                 Bzkmh = Bzkmh/modB
              end if
              if (.not. notUpperKBoundary) then
                 anicondkph = (solnVec(cvarPARCOND,i,j,k)-solnVec(cvarPERPCOND,i,j,k))*faceAreas(KAXIS,i,j,k+1)
                 if (doCrossTerms) &
                      crosscondkph = gfact*solnVec(cvarCROSSCOND,i,j,k)*faceAreas(KAXIS,i,j,k+1)
                 Bxkph = 0.5*(Bfcx(fvarMAG,i,j,k) + Bfcx(fvarMAG,i+1,j,k))
                 Bykph = 0.5*(Bfcy(fvarMAG,i,j,k) + Bfcy(fvarMAG,i,j+1,k))
                 Bzkph = Bfcz(fvarMAG,i,j,k+1)
                 modB = sqrt(Bxkph**2+Bykph**2+Bzkph**2+TINY)
                 Bxkph = Bxkph/modB
                 Bykph = Bykph/modB
                 Bzkph = Bzkph/modB
              end if

              !! i,j,k              
              if (notLowerJBoundary) then
                 BoxVal(ii) = BoxVal(ii) + theta*dt*(slkmy(3)*anicondkmh*Bzkmh*Bykmh - slkpy(4)*anicondkph*Bzkph*Bykph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) + theta*dt*(slkmy(3)*crosscondkmh*Bxkmh - slkpy(4)*crosscondkph*Bxkph)/dy
              end if
              if (notUpperJBoundary) then
                 BoxVal(ii) = BoxVal(ii) - theta*dt*(slkmy(1)*anicondkmh*Bzkmh*Bykmh - slkpy(2)*anicondkph*Bzkph*Bykph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) - theta*dt*(slkmy(1)*crosscondkmh*Bxkmh - slkpy(2)*crosscondkph*Bxkph)/dy
              end if
              if (notLowerIBoundary) then
                 BoxVal(ii) = BoxVal(ii) + theta*dt*(slkmx(4)*anicondkmh*Bzkmh*Bxkmh - slkpx(3)*anicondkph*Bzkph*Bxkph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) - theta*dt*(slkmx(4)*crosscondkmh*Bykmh - slkpx(3)*crosscondkph*Bykph)/dx
              end if
              if (notUpperIBoundary) then
                 BoxVal(ii) = BoxVal(ii) - theta*dt*(slkmx(2)*anicondkmh*Bzkmh*Bxkmh - slkpx(1)*anicondkph*Bzkph*Bxkph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii) = BoxVal(ii) + theta*dt*(slkmx(2)*crosscondkmh*Bykmh - slkpx(1)*crosscondkph*Bykph)/dx
              end if

              !! i-1,j,k
              if (notLowerIBoundary) then
                 BoxVal(ii+1) = BoxVal(ii+1) - theta*dt*(slkmx(4)*anicondkmh*Bxkmh*Bzkmh - slkpx(3)*anicondkph*Bxkph*Bzkph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii+1) = BoxVal(ii+1) + theta*dt*(slkmx(4)*crosscondkmh*Bykmh - slkpx(3)*crosscondkph*Bykph)/dx
              end if

              !! i+1,j,k
              if (notUpperIBoundary) then
                 BoxVal(ii+2) = BoxVal(ii+2) + theta*dt*(slkmx(2)*anicondkmh*Bxkmh*Bzkmh - slkpx(1)*anicondkph*Bxkph*Bzkph)/dx
                 if (doCrossTerms) &
                      BoxVal(ii+2) = BoxVal(ii+2) - theta*dt*(slkmx(2)*crosscondkmh*Bykmh - slkpx(1)*crosscondkph*Bykph)/dx
              end if

              !! i-1,j,k-1
              if (notLowerIBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+11) = BoxVal(ii+11) - theta*dt*slkmx(3)*anicondkmh*Bxkmh*Bzkmh/dx
                 if (doCrossTerms) BoxVal(ii+11) = BoxVal(ii+11) + theta*dt*slkmx(3)*crosscondkmh*Bykmh/dx
              end if

              !! i-1,j,k+1
              if (notLowerIBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+12) = BoxVal(ii+12) + theta*dt*slkpx(4)*anicondkph*Bxkph*Bzkph/dx
                 if (doCrossTerms) BoxVal(ii+12) = BoxVal(ii+12) - theta*dt*slkpx(4)*crosscondkph*Bykph/dx
              end if

              !! i+1,j,k-1
              if (notUpperIBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+13) = BoxVal(ii+13) + theta*dt*slkmx(1)*anicondkmh*Bxkmh*Bzkmh/dx
                 if (doCrossTerms) BoxVal(ii+13) = BoxVal(ii+13) - theta*dt*slkmx(1)*crosscondkmh*Bykmh/dx
              end if

              !! i+1,j,k+1
              if (notUpperIBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+14) = BoxVal(ii+14) - theta*dt*slkpx(2)*anicondkph*Bxkph*Bzkph/dx
                 if (doCrossTerms) BoxVal(ii+14) = BoxVal(ii+14) + theta*dt*slkpx(2)*crosscondkph*Bykph/dx
              end if

              !! i,j-1,k
              if (notLowerJBoundary) then
                 BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*(slkmy(3)*anicondkmh*Bykmh*Bzkmh - slkpy(4)*anicondkph*Bykph*Bzkph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii+3) = BoxVal(ii+3) - theta*dt*(slkmy(3)*crosscondkmh*Bxkmh - slkpy(4)*crosscondkph*Bxkph)/dy
              end if

              !! i,j+1,k
              if (notUpperJBoundary) then
                 BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*(slkmy(1)*anicondkmh*Bykmh*Bzkmh - slkpy(2)*anicondkph*Bykph*Bzkph)/dy
                 if (doCrossTerms) &
                      BoxVal(ii+4) = BoxVal(ii+4) + theta*dt*(slkmy(1)*crosscondkmh*Bxkmh - slkpy(2)*crosscondkph*Bxkph)/dy
              end if

              !! i,j-1,k-1
              if (notLowerJBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+15) = BoxVal(ii+15) - theta*dt*slkmy(4)*anicondkmh*Bykmh*Bzkmh/dy
                 if (doCrossTerms) BoxVal(ii+15) = BoxVal(ii+15) - theta*dt*slkmy(4)*crosscondkmh*Bxkmh/dy
              end if

              !! i,j+1,k-1
              if (notUpperJBoundary .AND. notLowerKBoundary) then
                 BoxVal(ii+16) = BoxVal(ii+16) + theta*dt*slkmy(2)*anicondkmh*Bykmh*Bzkmh/dy
                 if (doCrossTerms) BoxVal(ii+16) = BoxVal(ii+16) + theta*dt*slkmy(2)*crosscondkmh*Bxkmh/dy
              end if

              !! i,j-1,k+1
              if (notLowerJBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+17) = BoxVal(ii+17) + theta*dt*slkpy(3)*anicondkph*Bykph*Bzkph/dy
                 if (doCrossTerms) BoxVal(ii+17) = BoxVal(ii+17) + theta*dt*slkpy(3)*crosscondkph*Bxkph/dy
              end if

              !! i,j+1,k+1
              if (notUpperJBoundary .AND. notUpperKBoundary) then
                 BoxVal(ii+18) = BoxVal(ii+18) - theta*dt*slkpy(1)*anicondkph*Bykph*Bzkph/dy
                 if (doCrossTerms) BoxVal(ii+18) = BoxVal(ii+18) - theta*dt*slkpy(1)*crosscondkph*Bxkph/dy
              end if
#endif             

              ii = ii + nentries
           end do
        end do
     end do

      !! Some useful output for debugging 5x5 grid
!     PRINT*, "***LOWER LEFT***"
!     PRINT*, BoxVal(1:19) 
!     PRINT*, "***ONE ABOVE***"
!     PRINT*, BoxVal(10:18) 
!     PRINT*, "***ONE RIGHT***"
!     PRINT*, BoxVal(46:54) 
!     PRINT*, "***ABOVE AND RIGHT***"
!     PRINT*, BoxVal(55:63)
     
   ! print*, "gr_hypreCreateMatrixAnisoCond: calling HYPRE_SStructMatrixSetBoxValues, ierr=", ierr 
     call HYPRE_SStructMatrixSetBoxValues(gr_hypreMatA, mypart, gr_hypreLower(lb,1:NDIM), &
          gr_hypreUpper(lb,1:NDIM), var, nentries, stencil_indices(1:nentries), BoxVal(:), ierr)
   ! print*, "gr_hypreCreateMatrixAnisoCond: called HYPRE_SStructMatrixSetBoxValues, ierr=", ierr 
     
     !! We fix BoxVal at the block boundaries.
     dir = ILO_FACE
     do i = IAXIS, NDIM
        do j = LOW, HIGH
           if (faces(j,i) /= NOT_BOUNDARY) then               
              call gr_hypreApplyBcToFaceAnisoCond(blkLimits,blkLimitsGC,mypart,var,iFactorsB(1),bcTypes(dir),dir, &
                   bcValues(:,dir), dt, theta, del(i), gr_hypreLower(lb,:), dirichlet_multiplier, faceAreas(i,:,:,:), solnVec, &
                   blockID)
           end if
           dir = dir + 1
        end do
     end do
     
     call Grid_releaseBlkPtr(blockID, solnVec)

     !! For anisotropic thermal conduction along magnetic fields
     !! Note that facevariables are only defined for multidimensional MHD
     call Grid_releaseBlkPtr(blockID, Bfcx, FACEX)
     call Grid_releaseBlkPtr(blockID, Bfcy, FACEY)
     if (NDIM > 2) call Grid_releaseBlkPtr(blockID, Bfcz, FACEZ)
     
     deallocate (faceAreas)     
     deallocate (BoxVal)
     
     
  end do !! block
  
  !!-----------------------------------------------------------------------
  !!         THIS IS A GLOBAL CALL.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixAssemble(gr_hypreMatA, ierr)    
  
  call Timers_stop("hypreCreateMatrixAniso")
  
  return

  
contains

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
    implicit none

    real :: slfactors(4)
    integer, intent(IN) :: face, plane
    integer :: cells(6), method, iloc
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

end subroutine gr_hypreCreateMatrixAnisoCond
