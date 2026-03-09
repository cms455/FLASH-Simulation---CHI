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

   use diff_magData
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
   logical :: magzOnly, harmonic, killdivb, edgeCentered
   logical :: sepMagZ=.false.
   real :: theta

   ! initialize parameters
   call RuntimeParameters_get("diff_conserveAngFieldMag", diff_magUseAngularField)
   call RuntimeParameters_get("diff_magzOnly", magzOnly)
   call RuntimeParameters_get("useMagHarmonicAvg", harmonic)
   call RuntimeParameters_get("diff_useQohmEdgeMethod", diff_useQOhmEdgeMethod)
   call RuntimeParameters_get("diff_staggeredUpdate", diff_staggeredUpdate)
   call RuntimeParameters_get("diff_magThetaImplct", theta)
   call RuntimeParameters_get("diff_useEdgeDerivsMag", edgeCentered)
   call RuntimeParameters_get("diff_splitMagZ", sepMagZ)

   sepMagz = sepMagz .and. NDIM < 3
   diff_splitMagZ = sepMagZ

   ! setup the parabolic problem parameters for the HYPRE solve
   magzOnly = magzOnly .and. (diff_geometry == CYLINDRICAL)
   diff_magzOnly = magzOnly
#if NDIM >1
   call RuntimeParameters_get("killdivb",  killdivb) 
   killdivb = killdivb .and. (.not. magzOnly)
#else
   killdivb = .false.
#endif
   ! killdivb = .false.


   if (magzOnly) then
      nvars = 1
      diff_magzVar = 1
   else
      nvars = MDIM
      diff_magzVar = KAXIS
   end if

   if (sepMagZ) then
      diff_magzVar = 1
      nvars = 2

      diff_magZ   = Grid_initParabolicProblem(1, IMAGZ)
      diff_magZ%GridTypes(:) = CENTER
      if (harmonic) diff_magZ%avgMethod = HARMONIC_MEAN
      diff_magZ%theta = theta
      diff_magZ%useEdgeCenteredCrossDerivs = .false.

      diff_magZ%iFlux(1:diff_magZ%nvars) = FLLM_VAR
      diff_magZ%Flux( 1:diff_magZ%nvars) = 1.
      diff_magZ%mode = FL_NONE
   endif

   diff_mag = Grid_initParabolicProblem(nvars, IMAG)
   diff_mag%GridTypes(:) = CENTER
   if (harmonic) diff_mag%avgMethod = HARMONIC_MEAN
   diff_mag%theta = theta
   diff_mag%useEdgeCenteredCrossDerivs = edgeCentered
   diff_mag%useEdgeCenteredCrossDerivs = .not. magzOnly .and. diff_mag%useEdgeCenteredCrossDerivs

   if (nvars > 1) then
      diff_mag%iVar(IAXIS) = MAGX_VAR
      diff_mag%iVar(JAXIS) = MAGY_VAR
   end if
   if (sepMagZ) then
      diff_magZ%iVar(diff_magzVar) = MAGZ_VAR
   else
      diff_mag%iVar(diff_magzVar) = MAGZ_VAR
   endif

   diff_mag%iFlux(1:diff_mag%nvars) = FLLM_VAR
   diff_mag%Flux( 1:diff_mag%nvars) = 1.
   diff_mag%mode = FL_NONE

   do var = 1, nVars
      do dim = 1, NDIM
         var2 = var
         dim2 = dim
         diff_mag%iFactorB(var, var2, dim, dim2) = RES2_VAR
         diff_mag%FactorB(var, var2, dim, dim2) = diff_mag%FactorB(var, var2, dim, dim2) + 1.
      end do
   end do
   if (sepMagZ) then
      var = 1
      do dim = 1, NDIM
         var2 = var
         dim2 = dim
         diff_magZ%iFactorB(var, var2, dim, dim2) = RES2_VAR
         diff_magZ%FactorB(var, var2, dim, dim2) = diff_magZ%FactorB(var, var2, dim, dim2) + 1.
      end do
   endif

   if (.not. magzOnly) then
      do var = 1, NDIM
         do dim = 1, NDIM
            dim2 = var
            var2 = dim
            diff_mag%iFactorB(var, var2, dim, dim2) = RES2_VAR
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
               ! if (dim2 == dim) cycle
               diff_mag%iFactorB(var,var2,dim,dim2) = RES2_VAR
               diff_mag%FactorB(var,var2,dim,dim2) = diff_mag%FactorB(var,var2,dim,dim2) + 1
            enddo
         enddo

         if (diff_geometry == CYLINDRICAL) then
            diff_mag%iFactorE(IAXIS,IAXIS,IAXIS) = RES2_VAR
            diff_mag%FactorE(IAXIS,IAXIS,IAXIS) = diff_mag%FactorE(IAXIS,IAXIS,IAXIS) - 1

            diff_mag%iFactorF(IAXIS,IAXIS,IAXIS) = RES2_VAR
            diff_mag%FactorF(IAXIS,IAXIS,IAXIS) = diff_mag%FactorE(IAXIS,IAXIS,IAXIS) + 1
         endif
      endif
#endif
   end if

   if (diff_geometry == CYLINDRICAL) then
      if (sepMagZ) then
         if (diff_magUseAngularField) then
            diff_magZ%iFactorE(diff_magzVar, diff_magzVar, 1) = RES2_VAR
            diff_magZ%FactorE (diff_magzVar, diff_magzVar, 1) = 2.
         else
            !! use V-factors d_r(\eta/r * (r*B_phi))
            diff_magZ%iFactorB(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 0
            diff_magZ%FactorB (diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 0.
            diff_magZ%iFactorV(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = RES2_VAR
            diff_magZ%FactorV (diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 1.
         end if
      else
         if (diff_magUseAngularField) then
            diff_mag%iFactorE(diff_magzVar, diff_magzVar, 1) = RES2_VAR
            diff_mag%FactorE(diff_magzVar, diff_magzVar, 1) = 2.
         else
            !! use V-factors d_r(\eta/r * (r*B_phi))
            diff_mag%iFactorB(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 0
            diff_mag%FactorB (diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 0.
            diff_mag%iFactorV(diff_magzVar,diff_magzVar,IAXIS,IAXIS) = RES2_VAR
            diff_mag%FactorV (diff_magzVar,diff_magzVar,IAXIS,IAXIS) = 1.
         end if
      endif
   end if

   ! setting iFactorA = 0 like this doesn't map unk onto FactorA
   diff_mag%iFactorA = 0
   diff_mag%FactorA(1:nvars) = 1.
   if (sepMagZ) then
      diff_magZ%iFactorA = 0
      diff_magZ%FactorA(:) = 1.
   endif

   call Grid_getDomainBC(domainBC)
   if (sepMagZ) then
      if (.not. magzOnly) call setBC(diff_mag%bcTypes, domainBC, diff_mag%nvars, .false.)
      call setBC(diff_magZ%bcTypes, domainBC, diff_magZ%nvars, .true.)
   else
      call setBC(diff_mag%bcTypes, domainBC, diff_mag%nvars, .true.)
   endif
   call Grid_initParabolicProblemSolver(diff_mag)
   if (sepMagZ) call Grid_initParabolicProblemSolver(diff_magZ)

   contains
      subroutine setBC(bcTypes, domainBC, nvars, useAngularField)
            implicit none

            integer, dimension(:,:,:), intent(out) :: bcTypes
            integer, dimension(2,MDIM) , intent(in) :: domainBC
            integer, intent(in) :: nvars
            logical, optional, intent(in) :: useAngularField

            logical :: angField = .false.

            if (present(useAngularField)) angField = useAngularField

            do dim = 1, NDIM
               do edge = 1, 2
                  select case (domainBC(edge, dim))
                  case (PERIODIC)
                     bcTypes(dim, :, edge) = GRID_PDE_BND_PERIODIC
                  case (OUTFLOW)
                     ! I have no idea what this should be in conserveAngField...
                     bcTypes(dim, :, edge) = GRID_PDE_BND_NEUMANN
                  case (AXISYMMETRIC)
                     if (edge == 1 .and. dim == 1) then
                        if (nvars > 1) then
                           bcTypes(dim, IAXIS, edge) = GRID_PDE_BND_DIRICHLET
                           bcTypes(dim, JAXIS, edge) = GRID_PDE_BND_NEUMANN
                        end if
                        if (angField ) then
                           if (diff_magUseAngularField) then
                              bcTypes(dim, diff_magzVar, edge) = GRID_PDE_BND_NEUMANN
                           else
                              bcTypes(dim, diff_magzVar, edge) = GRID_PDE_BND_DIRICHLET
                           end if
                        endif
                     else
                        call Driver_abortFlash("Axisymmetric inner boundary should only be used for xl boundary")
                     end if
                     !TODO: add a case for the CIRCUIT BC
                  case (CIRCUIT)
                     if (diff_geometry == CYLINDRICAL) then
                        if (edge == 2 .and. dim == 1) then
                           if (nvars > 1) then
                              bcTypes(dim, IAXIS, edge) = GRID_PDE_BND_NEUMANN
                              bcTypes(dim, JAXIS, edge) = GRID_PDE_BND_NEUMANN
                           end if
                           bcTypes(dim, diff_magzVar, edge) = GRID_PDE_BND_DIRICHLET
                        else
                           call Driver_abortFlash("Circuit outer boundary should only be used for xr boundary")
                        end if
                     else
                        bcTypes(dim,:,edge) = GRID_PDE_BND_DIRICHLET_GHOST
                     end if
                  case (USER_DEFINED)
                     ! by default this is a zero value dirichlet, but this could be set to a non-zero value elsewhere
                     bcTypes(dim, :, edge) = GRID_PDE_BND_DIRICHLET
                  case (REFLECTING)
                     bcTypes(dim, :, edge) = GRID_PDE_BND_NEUMANN     !Zero slope for non-normal components
                     if (nvars > 1) bcTypes(dim, dim, edge) = GRID_PDE_BND_DIRICHLET !Zero value for normal component of velocity
                  end select
               end do
            end do
      end subroutine setBC
end subroutine diff_magInit
