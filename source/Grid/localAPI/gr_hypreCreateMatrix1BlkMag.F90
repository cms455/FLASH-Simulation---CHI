!!****if* source/Grid/localAPI/gr_hypreCreateMatrix1BlkMag
!!
!!  NAME 
!!
!!   gr_hypreCreateMatrix1BlkMag
!!
!!  SYNOPSIS
!!
!!   call gr_hypreCreateMatrix1BlkMag(integer(IN)           :: iVar,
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

#include "constants.h"

subroutine gr_hypreCreateMatrix1BlkMag(iVar, iFactorsB, dt, theta, &
     blkLimits, datasize, solnVec, nentries, faces, mylevel, var, faceAreas, &
     del, negh_del, xflux,yflux,zflux, lb, blockID)
   implicit none
   integer, intent(IN) :: iVar
   integer, intent(IN) :: iFactorsB(2)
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
   real, POINTER, DIMENSION(:,:,:,:) :: solnVec

   return
  
end subroutine gr_hypreCreateMatrix1BlkMag
