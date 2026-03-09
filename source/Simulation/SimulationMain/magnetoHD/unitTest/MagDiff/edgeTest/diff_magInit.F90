!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/diff_magInit
!!
!! NAME
!!
!!  diff_magInit
!!
!!
!! SYNOPSIS
!!
!!  call diff_magInit()
!!
!! Description
!!
!!  Initializes local data for Unit Diffuse defined in Module Diffuse_data.
!!  All the variables here are initialized by calling the
!!  RuntimeParameters_get subroutine. These data variables are for
!!  Unit Scope ->  Diffuse, and used by all three major diffuse subroutines,
!!  Diffuse_species(for mass diffusivity), useDiffusetherm (for
!!  thermal Conductivity), and useDiffusemag (for magnetic resistivity).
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
subroutine diff_magInit()
#include "Flash.h"
   use Diffuse_data, ONLY: diff_geometry

   use diff_saData, only: diff_mag, diff_magThetaImplct, diff_magUseAngularField, diff_magzVar
   use RuntimeParameters_interface, ONLY: RuntimeParameters_get, &
                                          RuntimeParameters_mapStrToInt
   use Grid_interface, ONLY: Grid_getDomainBC, GRID_PDE_BND_PERIODIC, &
                             GRID_PDE_BND_NEUMANN, &
                             GRID_PDE_BND_DIRICHLET, Grid_initParabolicProblemSolver, &
                             GRID_PDE_BND_DIRICHLET_GHOST, GRID_PDE_BND_NEUMANN_GHOST
   use Driver_interface, ONLY: Driver_abortFlash
   use Grid_parabolicProblem, ONLY: Grid_initParabolicProblem, parabolicProblemParms, ARITHMETIC_MEAN, HARMONIC_MEAN

   implicit none
#include "constants.h"

   integer :: nvars
   integer :: nCoeffs
   integer, parameter :: cvarParRes = RES1_VAR
   integer, parameter :: cvarPerpRes = RES2_VAR
   integer :: i, j, var, var2, dim, dim2, edge
   character(len=MAX_STRING_LENGTH) :: solver
   character(len=MAX_STRING_LENGTH) :: pc
   character(len=MAX_STRING_LENGTH) :: slopelim
   integer, dimension(2, MDIM) :: domainBC
   logical :: magzOnly, harmonic, killdivb

   call RuntimeParameters_get("diff_conserveAngFieldMag", diff_magUseAngularField)
   call RuntimeParameters_get("diff_magzOnly", magzOnly)
   call RuntimeParameters_get("useMagHarmonicAvg", harmonic)

   magzOnly = magzOnly .and. (diff_geometry == CYLINDRICAL)
#if NDIM >1
   call RuntimeParameters_get("killdivb",  killdivb) 
   killdivb = killdivb .and. (.not. magzOnly)
#else
   killdivb = .false.
#endif
   if (magzOnly) then
      nvars = 1
      diff_magzVar = 1
   else
      nvars = MDIM
      diff_magzVar = KAXIS
   end if

   nCoeffs = 1
   if (killdivb) nCoeffs = nCoeffs + 1
   diff_mag = Grid_initParabolicProblem(nvars, nCoeffs, IMAG)
   diff_mag%GridTypes(:) = CENTER
   if (harmonic) diff_mag%avgMethod(:) = HARMONIC_MEAN
   diff_mag%theta = diff_magThetaImplct
   diff_mag%useEdgeCenteredCrossDerivs=.true.

   if (nvars > 1) then
      diff_mag%iVar(IAXIS) = MAGX_VAR
      diff_mag%iVar(JAXIS) = MAGY_VAR
   end if
   diff_mag%iVar(diff_magzVar) = MAGZ_VAR

   diff_mag%iFlux(1:nvars) = FLLM_VAR
   diff_mag%Flux(1:nvars) = 1.

   !TODO: should take mode from runtime parameter
   diff_mag%mode = FL_NONE
   diff_mag%iFactorBmap(1) = RES2_VAR
   if (killdivb) diff_mag%iFactorBmap(2) = COND_VAR

   ! the magnetic field update is
  !! d/dt B_i = d_k \eta ( d_k B_i - d_i B_k )

   !     dvar = d_dim mu d_dim2 var2

   ! diff_mag%FactorB = 0.
   ! d/dt B_i = d_k \eta d_k B_i -> dim = dim2 & var = var2
   !          = d_k \eta \delta_lk \delta_ij d_l B_j
   do var = 1, nVars
      do dim = 1, NDIM
         var2 = var
         dim2 = dim
         diff_mag%iFactorB(var, var2, dim, dim2) = 1
         diff_mag%FactorB(var, var2, dim, dim2) = diff_mag%FactorB(var, var2, dim, dim2) + 1.
      end do
   end do
   ! d/dt B_i = d_k \eta d_i B_k -> dim = var2 & var = dim2
   !          = d_k \eta \delta_il \delta_jk d_l B_j
   if (.not. magzOnly) then
      do var = 1, NDIM
         do dim = 1, NDIM
            dim2 = var
            var2 = dim
            diff_mag%iFactorB(var, var2, dim, dim2) = 1
            diff_mag%FactorB(var, var2, dim, dim2) = diff_mag%FactorB(var, var2, dim, dim2) - 1.
         end do
      end do
#if NDIM > 1
      !parabolic divergence cleaning
      ! dt_B_i  = -cp^2grad( div(B)) = cp^2 d_i d_j B_j
      if (killdivb) then
         do var = 1, NDIM
            do var2 = 1, NDIM
               dim = var
               dim2 = var2
               ! if (var  == 1) cycle
               ! if (var2 == 1) cycle
               diff_mag%iFactorB(var,var2,dim,dim2) = 2
               diff_mag%FactorB(var,var2,dim,dim2) = diff_mag%FactorB(var,var2,dim,dim2) + 1
            enddo
         enddo

         if (diff_geometry == CYLINDRICAL) then
            diff_mag%iFactorE(IAXIS,IAXIS,IAXIS) = 2
            diff_mag%FactorE(IAXIS,IAXIS,IAXIS) = diff_mag%FactorE(IAXIS,IAXIS,IAXIS) - 1

            diff_mag%iFactorF(IAXIS,IAXIS,IAXIS) = 2
            diff_mag%FactorF(IAXIS,IAXIS,IAXIS) = diff_mag%FactorE(IAXIS,IAXIS,IAXIS) + 1
         endif
      endif
#endif
   end if
   diff_mag%FactorB(:,:,:,:) = 0
   diff_mag%FactorB(1,2,2,1) =-1.

   if (diff_geometry == CYLINDRICAL) then
      if (diff_magUseAngularField) then
         diff_mag%iFactorE(diff_magzVar, diff_magzVar, 1) = 1
         diff_mag%FactorE(diff_magzVar, diff_magzVar, 1) = 2.
      else
         !! use V-factors d_r(\eta/r * (r*B_phi))
         diff_mag%FactorB(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 0.
         diff_mag%iFactorV(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 1
         diff_mag%FactorV(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 1.
         ! diff_mag%iFactorE(diff_magzVar, diff_magzVar, 1) = 1
         ! diff_mag%FactorE(diff_magzVar, diff_magzVar, 1) = 1.

         ! diff_mag%iFactorF(diff_magzVar, diff_magzVar, 1) = 1
         ! diff_mag%FactorF(diff_magzVar, diff_magzVar, 1) = -1.

         ! diff_mag%iFactorG(diff_magzVar, diff_magzVar) = 1
         ! diff_mag%FactorG(diff_magzVar, diff_magzVar) = -1.
      end if
   end if

   ! setting iFactorA = 0 like this doesn't map unk onto FactorA
   diff_mag%iFactorA = 0
   diff_mag%FactorA(1:nvars) = 1.

   call Grid_getDomainBC(domainBC)
   do dim = 1, NDIM
      do edge = 1, 2
         select case (domainBC(edge, dim))
         case (PERIODIC)
            diff_mag%bcTypes(dim, :, edge) = GRID_PDE_BND_PERIODIC
         case (OUTFLOW)
            ! I have no idea what this should be in conserveAngField...
            diff_mag%bcTypes(dim, :, edge) = GRID_PDE_BND_NEUMANN
         case (AXISYMMETRIC)
            if (edge == 1 .and. dim == 1) then
               if (nvars > 1) then
                  diff_mag%bcTypes(dim, IAXIS, edge) = GRID_PDE_BND_DIRICHLET
                  diff_mag%bcTypes(dim, JAXIS, edge) = GRID_PDE_BND_NEUMANN
               end if
               if (diff_magUseAngularField ) then
                  diff_mag%bcTypes(dim, diff_magzVar, edge) = GRID_PDE_BND_NEUMANN
               else
                  diff_mag%bcTypes(dim, diff_magzVar, edge) = GRID_PDE_BND_DIRICHLET
               end if
            else
               call Driver_abortFlash("Axisymmetric inner boundary should only be used for xl boundary")
            end if
            !TODO: add a case for the CIRCUIT BC
         case (CIRCUIT)
            if (diff_geometry == CYLINDRICAL) then
               if (edge == 2 .and. dim == 1) then
                  if (nvars > 1) then
                     diff_mag%bcTypes(dim, IAXIS, edge) = GRID_PDE_BND_NEUMANN
                     diff_mag%bcTypes(dim, JAXIS, edge) = GRID_PDE_BND_NEUMANN
                  end if
                  diff_mag%bcTypes(dim, diff_magzVar, edge) = GRID_PDE_BND_DIRICHLET
               else
                  call Driver_abortFlash("Circuit outer boundary should only be used for xr boundary")
               end if
            else
               diff_mag%bcTypes(dim,:,edge) = GRID_PDE_BND_DIRICHLET_GHOST
            end if
         case (USER_DEFINED)
            ! by default this is a zero value dirichlet, but this could be set to a non-zero value elsewhere
            diff_mag%bcTypes(dim, :, edge) = GRID_PDE_BND_DIRICHLET
         case (REFLECTING)
            diff_mag%bcTypes(dim, :, edge) = GRID_PDE_BND_NEUMANN     !Zero slope for non-normal components
            if (nvars > 1) diff_mag%bcTypes(dim, dim, edge) = GRID_PDE_BND_DIRICHLET !Zero value for normal component of velocity
         end select
      end do
   end do
   call Grid_initParabolicProblemSolver(diff_mag)
end subroutine diff_magInit
