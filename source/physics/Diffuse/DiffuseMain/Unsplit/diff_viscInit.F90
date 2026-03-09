!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/diff_viscInit
!!
!! NAME
!!
!!  diff_viscInit
!!
!!
!! SYNOPSIS
!!
!!  call diff_viscInit()
!!
!! Description
!!
!!  Initializes local data for Unit Diffuse defined in Module Diffuse_data.
!!  All the variables here are initialized by calling the
!!  RuntimeParameters_get subroutine. These data variables are for
!!  Unit Scope ->  Diffuse, and used by all three major diffuse subroutines,
!!  Diffuse_species(for mass diffusivity), useDiffusetherm (for 
!!  thermal Conductivity), and useDiffuseVisc (for viscosity).
!!
!! ARGUMENTS
!!
!!   
!!
!! PARAMETERS
!!
!!    useDiffuse
!!        whether any method of the Diffuse unit should contribute to fluxes
!!    diffusion_cutoff_density
!!        density below which we no longer diffuse
!!    thermal_diff_method
!!***
subroutine diff_viscInit()
#include "Flash.h"
#ifndef HYPRE_UNIFIED
  ! TODO AR: figure out how to unifiy with unified hypre solvers
#else
  use Diffuse_data, ONLY: diff_geometry
  use diff_saData, only : diff_visc, diff_viscUseAngularMomentum
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get, &
       RuntimeParameters_mapStrToInt
  use Grid_interface,   ONLY : Grid_getDomainBC, GRID_PDE_BND_PERIODIC,  &
       GRID_PDE_BND_NEUMANN,   &
       GRID_PDE_BND_DIRICHLET, Grid_initParabolicProblemSolver
  use Driver_interface, ONLY : Driver_abortFlash
  use Grid_parabolicProblem, ONLY: Grid_initParabolicProblem, parabolicProblemParms, ARITHMETIC_MEAN, HARMONIC_MEAN

  implicit none
#include "constants.h"

  integer :: nvars
  integer :: ncoeffs
  integer :: iVisc_Var
  integer, parameter :: viscvar=COND_VAR
  integer :: i,j, var, var2, dim, dim2, edge
  character(len=MAX_STRING_LENGTH) :: solver
  character(len=MAX_STRING_LENGTH) :: pc
  character(len=MAX_STRING_LENGTH) :: slopelim
  integer, dimension(2,MDIM) :: domainBC
  logical :: harmonic

!   call RuntimeParameters_get("conserveAngMomentum", diff_viscUseAngularMomentum)
   call RuntimeParameters_get("useViscHarmonicAvg", harmonic)
   !diff_viscUseAngularMomentum=.true.

  nvars=1
#ifdef VELY_VAR
  nvars=nvars+1
#ifdef VELZ_VAR
  nvars=nvars+1
#endif
#endif

  diff_visc = Grid_initParabolicProblem(nvars, IVISCOSITY)

  diff_visc%mode=FL_HARMONIC
  diff_visc%GridTypes(:)=CENTER
  if (harmonic) diff_visc%avgMethod = HARMONIC_MEAN
  diff_visc%useEdgeCenteredCrossDerivs=.false.

#ifdef VELX_VAR
  diff_visc%iVar(1) = VELX_VAR
#endif
#ifdef VELY_VAR
  if (nvars >= 2) diff_visc%iVar(2) = VELY_VAR
#endif
#ifdef VELZ_VAR
  if (nvars >= 3) diff_visc%iVar(3) = VELZ_VAR     
#endif


  ! Location to store flux limiter
  diff_visc%Flux(1:nvars)=1.0 !Multiplication factor
  diff_visc%iFlux(1:nvars)=FLLM_VAR !All variables use the same maximum flux field

  ! Derivative terms between variables / dimensions
     

  ! row = derivative and column = variable
  do var=1,nvars !Here we have to loop over all velocity variables - since higher dimensionality components still need lower dimensional derivatives
     do dim=1,NDIM
        !Normal scalar diffusion
        var2=var
        dim2=dim           
        diff_visc%iFactorB(var,var2,dim,dim2) = viscVar
        diff_visc%FactorB (var,var2,dim,dim2) = diff_visc%FactorB(var,var2,dim,dim2)+1 !delta_ij delta_kl term
     end do
  end do

  ! For cross derivatives, we only have contributions when the velocity dimension is less than or equal to the domain dimension
  do var=1,NDIM
     do dim=1,NDIM
        var2=dim 
        dim2=var
        ! row = variable and column = derivative
        diff_visc%iFactorB(var,var2,dim,dim2) = viscVar
        diff_visc%FactorB (var,var2,dim,dim2) = diff_visc%FactorB(var,var2,dim,dim2)+1 !delta_il delta_kjx term
     end do
  end do

  do var=1,NDIM
     do var2=1,NDIM
        dim=var
        dim2=var2
        ! row = column and variable = derivative
        diff_visc%iFactorB(var,var2,dim,dim2) = viscVar
        diff_visc%FactorB (var,var2,dim,dim2) = diff_visc%FactorB(var,var2,dim,dim2)-2.0/3.0 !delta_ik delta_jl term           
     end do
  end do

  if (diff_geometry == CYLINDRICAL) then
     ! Divergence corrections on diagonal v_r/r        
     do dim=1,NDIM     
        diff_visc%FactorE(dim,1,dim)=-2.0/3.0
        diff_visc%iFactorE(dim,1,dim)=viscVar

        diff_visc%FactorF(1,dim,dim)=2d0/3d0
        diff_visc%iFactorF(1,dim,dim)=viscVar
     end do
     diff_visc%FactorG(1,1)=-2 + 2d0/3d0        
     diff_visc%iFactorG(1,1)=viscVar
     if (diff_viscUseAngularMomentum) then
        if (nvars == 3) then
           diff_visc%FactorE(3,3,1)=-2.0
           diff_visc%iFactorE(3,3,1)=viscVar
        end if
     else
        if (nvars == 3) then
           diff_visc%FactorE(3,3,1)=-1.0
           diff_visc%iFactorE(3,3,1)=viscVar
           diff_visc%FactorF(3,3,1)=1
           diff_visc%iFactorF(3,3,1)=viscvar
           diff_visc%FactorG(3,3)=-1           
           diff_visc%iFactorG(3,3)=viscvar
        end if
     end if
  end if

  diff_visc%iFactorA=DENS_VAR ! Weighting factors for each variable
  diff_visc%FactorA=1

  call Grid_getDomainBC(domainBC)
  do dim=1,NDIM
     do edge=1,2
        select case(domainBC(edge,dim))
        case(PERIODIC)
           diff_visc%bcTypes(dim,:,edge)=GRID_PDE_BND_PERIODIC
        case(OUTFLOW)
           diff_visc%bcTypes(dim,:,edge)=GRID_PDE_BND_NEUMANN
        case(AXISYMMETRIC)
           if (edge == 1 .and. dim == 1) then
              diff_visc%bcTypes(dim,1,edge) = GRID_PDE_BND_DIRICHLET
              if (nVars >= 2) diff_visc%bcTypes(dim,2,edge) = GRID_PDE_BND_NEUMANN
              if (diff_viscUseAngularMomentum) then
                 if (nVars == 3) diff_visc%bcTypes(dim,3,edge) = GRID_PDE_BND_DIRICHLET !NEUMANN  !Neumann on r*v = dirichlet on r
              else
                 if (nVars == 3) diff_visc%bcTypes(dim,3,edge) = GRID_PDE_BND_DIRICHLET
              end if
           else
              call Driver_abortFlash("Axisymmetric inner boundary should only be used for xl boundary")
           end if
        case(USER_DEFINED) !Currently only supported for no velocity
           diff_visc%bcTypes(dim,:,edge) = GRID_PDE_BND_DIRICHLET              
        case(NOSLIP)
           diff_visc%bcTypes(dim,:,edge)=GRID_PDE_BND_DIRICHLET     !Zero value for all components of velocity           
        case(REFLECTING)
           diff_visc%bcTypes(dim,:,edge)=GRID_PDE_BND_NEUMANN     !Zero slope for non-normal components
           diff_visc%bcTypes(dim,dim,edge)=GRID_PDE_BND_DIRICHLET !Zero value for normal component of velocity
        end select
     end do
  end do

  call Grid_initParabolicProblemSolver(diff_visc)

  !ifdef HYPRE_UNIFIED
#endif
end subroutine diff_viscInit
