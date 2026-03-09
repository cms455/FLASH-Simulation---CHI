!!****if* source/Grid/localAPI/gr_hypreCreateMatrixAnisoCond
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
!!   Currently, gr_hypreCreateMatrixAnisoCond is called from Grid_advanceAnisoDiffusion with
!!   JacobiMatrix==.FALSE. only when the implicitness parameter theta passed to
!!   Grid_advanceAnisoDiffusion is 0.
!!
!! SEE ALSO
!!
!!  Grid_interface
!!***


subroutine gr_hypreCreateMatrixAnisoCond(iVar, iFactorsB, iFactorA, bcTypes, bcValues, dt, alpha, &
     blockCount, blockList, JacobiMatrix)
  
  use Grid_interface, ONLY: GRID_PDE_DIFFCOEF_NCOMP
  implicit none 
  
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
  

  
  return
  
end subroutine gr_hypreCreateMatrixAnisoCond
