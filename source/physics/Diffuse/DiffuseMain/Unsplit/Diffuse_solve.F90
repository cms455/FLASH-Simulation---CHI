!> This solves the generalized diffusion equation
!! A_i \frac{\partial U_i}{\partial t} =  C_{ij}U_j + \partial_k B_{ijkl} \partial_l U_j + D_i
!! Where the various coefficients (ie A_i) is built using constant factors FactorA(i) and local coefficients 
!! that have been stored in the solnvec(iFactorA(i))
!! A_i = FactorA(i)*solnvec(iFactorA(i))
!! And the same for C, and D
!! And the variable to solve for
!! U_i = solnvec(iVar(i))
!! The B factors are a little different - since these may need to be synchronized between coarse fine boundaries.  The iFactorBMap contains the unique values in solnvec - and iFactorB has the corresponding indices ie(1,2,3,etc...)
!! B_{ijkl}=FactorB(i,j,k,l)*solnvec(iFactorBMap(iFactorB(i,j,k,l)))
!! Bctypes and BCValues store the type of boundary condition at each of the possible 6 domain boundaries as well as values for the unknown variables - or potentially fluxes of quantities (usually energy) associated with the variable
!! dt is the time step and theta allows for controlling the degree of implicitness

subroutine Diffuse_solve(problem, dt)
  use Diffuse_data,     ONLY: diff_dbgContext
  use Grid_interface,   ONLY : Grid_setSolverDbgContextInfo, Grid_advanceImplicit

  use Grid_parabolicProblem

  type(parabolicProblemParms), intent(IN) :: problem
  real, intent(IN)    :: dt 

  call Grid_setSolverDbgContextInfo(component=diff_dbgContext%component, group=diff_dbgContext%group)  
  call Grid_advanceImplicit (problem, dt)
end subroutine Diffuse_solve
