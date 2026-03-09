!!****f* source/Grid/GridSolvers/HYPRE/Unified/Grid_initParabolicProblemSolver
!!
!! NAME
!!
!! Grid_initParabolicProblemSolver
!!
!! SYNOPSIS
!!
!! call Grid_initParabolicProblemSolver(type(parabolicProblemParms)(IN) :: problem)
!!
!! DESCRIPTION
!!
!!  Initialize grid level data structures for a grid solver, typically HYPRE, for solving a generalized diffusion problem 
!!
!! ARGUMENTS
!!
!!   problem : defines a diffusion problem from the parabolicProblemParms interface
!!
!! NOTES
!!   
!!***

subroutine Grid_initParabolicProblemSolver(problem)
#include "constants.h"
#include "Flash.h"
#include "UHYPRE.h"


  use Grid_parabolicProblem
  use gr_uhypreData,     ONLY : HypreSolution,  gr_hypreSolutions, uniquemap, remap
  use gr_uhypreParamesh
  implicit none
  type(parabolicProblemParms), intent(in) :: problem
  integer :: offset, nvars, var, var2, i
  type(HypreSolution), pointer :: solution
  integer :: ierr
  integer :: dim, dim2, crossDim
  integer :: nFaceVars, nEdgeVars
  integer :: fpv

  solution => gr_hypreSolutions(problem%iSolution)
  nvars=size(problem%iVar)
  solution%MC%nDim=size(problem%FactorB,3)
  solution%nvars = nvars
  solution%mC%nvars=nvars
  solution%mc%useEdgeCenteredCrossDerivs=problem%useEdgeCenteredCrossDerivs


  ! Copy problem parameters to solutions MC object
  allocate(solution%MC%iFactorB, source=problem%iFactorB)
  allocate(solution%MC%iFactorC, source=problem%iFactorC)
  allocate(solution%MC%iFactorE, source=problem%iFactorE)
  allocate(solution%MC%iFactorF, source=problem%iFactorF)
  allocate(solution%MC%iFactorG, source=problem%iFactorG)
  allocate(solution%MC%iFactorV, source=problem%iFactorV)

  call initmatrixcoeffs(solution%mC, problem%GridTypes)  
  allocate(Solution%stencil(Solution%nvars))



  ! There will be transport coefficients that we will need to calculate at cell faces and edges
  ! and we will need to manage storage associated with each unique one
  ! So we calculate mappings of unique values of the location of the transport coeffs in solnvec needed
  ! for each face/edge

  allocate(Solution%FaceMap(NDIM))
  allocate(solution%EdgeMap(3))


  ! Now loop over each direction and calculate what transport coeffs are needed at each face - and adjust indices in iFactorB etc... appropriately 
  ! so they match the location in the corresponding storage
  do dim=1,NDIM
     if (Solution%mC%useEdgeCenteredCrossDerivs) then
        Solution%FaceMap(dim)=uniqueMap((/solution%MC%iFactorB(:,:,dim,dim),solution%MC%iFactorV(:,:,dim,dim),&
                                          solution%MC%iFactorE(:,:,dim)/))
        call remap(solution%MC%iFactorB(:,:,dim,dim), Solution%FaceMap(dim)) !Adjust indices to match how they will appear in the FaceWeights
        call remap(solution%MC%iFactorV(:,:,dim,dim), Solution%FaceMap(dim))
        call remap(solution%MC%iFactorE(:,:,dim), Solution%FaceMap(dim))
     else
        Solution%FaceMap(dim)=uniqueMap((/solution%MC%iFactorB(:,:,dim,:), solution%MC%iFactorV(:,:,dim,:),&
                                          solution%MC%iFactorE(:,:,dim)/))
        call remap(solution%MC%iFactorB(:,:,dim,:), Solution%FaceMap(dim))
        call remap(solution%MC%iFactorV(:,:,dim,:), Solution%FaceMap(dim))
        call remap(solution%MC%iFactorE(:,:,dim), Solution%FaceMap(dim))
     end if
  end do

#if NDIM >= 2
  ! Now loop over each direction and calculate what transport coeffs are needed at each edge and adjust indices in iFactorB etc... appropriately
  ! so they match the location in the corresponding storage
  if (solution%mC%useEdgeCenteredCrossDerivs) then
     do dim=1,NDIM
        do dim2=dim+1,NDIM
           crossDim=6-dim-dim2
           Solution%EdgeMap(crossDim)=uniqueMap((/solution%MC%iFactorB(:,:,dim,dim2), &
                                                  solution%MC%iFactorB(:,:,dim2,dim),solution%MC%iFactorV(:,:,dim,dim2), &
                                                  solution%MC%iFactorV(:,:,dim2,dim)/))
           call remap(solution%MC%iFactorB(:,:,dim,dim2), Solution%EdgeMap(crossDim))
           call remap(solution%MC%iFactorB(:,:,dim2,dim), Solution%EdgeMap(crossDim))
           call remap(solution%MC%iFactorV(:,:,dim,dim2), Solution%EdgeMap(crossDim))
           call remap(solution%MC%iFactorV(:,:,dim2,dim), Solution%EdgeMap(crossDim))
        end do
     end do
  end if
#endif




  Solution%FMap=uniqueMap((/solution%MC%iFactorF(:,:,:)/))
  call remap(Solution%MC%iFactorF, Solution%FMap)

  Solution%GMap=uniqueMap((/solution%MC%iFactorG(:,:)/))
  call remap(Solution%MC%iFactorG, Solution%Gmap)



#ifdef FLASH_GRID_PARAMESH
! Check that flux and edge arrays are large enough to support current solver
  nFaceVars=maxval(Solution%FaceMap(:)%nvals)
  nEdgeVars=maxval(Solution%EdgeMap(:)%nvals)
  fpv=2**(NDIM-1)

  if (NFLUXES < fpv*nFaceVars) then
     !Since we are storing face centered variables for each index in iFactorBMap - we have to have 2**(nDim-1) slots for the values at each subface.
     call Driver_abortFlash("ERROR (gr_uhypreExchangeFacB):  NFLUXES is not large enough. &
          &It needs to be at least 2**(NDIM-1) for paramesh implementation")
  end if
  
  if (NEDGES < fpv*nEdgeVars) then
     !Since we are storing face centered variables for each index in iFactorBMap - we have to have 2**(nDim-1) slots for the values at each subface.
     call Driver_abortFlash("ERROR (gr_uhypreExchangeFacB):  NEDGES is not large enough. &
          &It needs to be at least 2**(NDIM-1) for paramesh implementation")
  end if
#endif





  !!-----------------------------------------------------------------------
  !!     14. Step done for pure convinience, by assigning specific numerical
  !!         values to offsets, we can easily refer to them later (as when
  !!         needed). In the single-variable case, var is just 0 for our problem.
  !!----------------------------------------------------------------------
  do var=1,Solution%nVars
     call HYPRE_SStructStencilCreate(Solution%MC%nDim, sum(Solution%MC%stencil(var,:)%nStencils), Solution%stencil(var), ierr)
     offset=0
     do var2=1,Solution%nVars
        do i=1,Solution%MC%stencil(var,var2)%nStencils     
           call HYPRE_SStructStencilSetEntry(Solution%stencil(var), offset + i-1,&
                Solution%MC%stencil(var,var2)%offsets(i,:), var2-1, ierr)
        end do
        offset=offset+Solution%MC%stencil(var,var2)%nStencils
     end do
  end do

  allocate(Solution%HypreVarTypes(Solution%nvars))
  do i=1,Solution%nvars
     select case(Problem%GridTypes(i))
     case(CENTER)
        Solution%HypreVarTypes(i)=HYPRE_SSTRUCT_VARIABLE_CELL
     case(FACEX)
        Solution%HypreVarTypes(i)=HYPRE_SSTRUCT_VARIABLE_XFACE
     case(FACEY)
        Solution%HypreVarTypes(i)=HYPRE_SSTRUCT_VARIABLE_YFACE
     case(FACEZ)
        Solution%HypreVarTypes(i)=HYPRE_SSTRUCT_VARIABLE_ZFACE
     end select
  end do

end subroutine Grid_initParabolicProblemSolver

