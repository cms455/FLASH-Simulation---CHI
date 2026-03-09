!!****if* source/Grid/GridSolvers/HYPRE/gr_uhypreData
!!
!! NAME
!!
!!  gr_uhypreData
!!
!! SYNOPSIS
!!  use gr_uhypreData
!!
!! DESCRIPTION
!!
!!  Defines and stores local data for the HYPRE implementation
!!
!!  
!!***

#include "Flash.h"

Module gr_uhypreData 
  use gr_uhypreParamesh
  use gr_interfaceTypeDecl, ONLY: AllBlockRegions_t
  
  implicit none

#include "Flash.h"


  integer, parameter :: HYPRETYPE=SELECTED_INT_KIND(16)
  integer, parameter :: gr_hypreMaxCoeffs=3 !Maximum number of independent transport coefficients to use in a single solve
  integer, parameter :: gr_hypreNoFloor=0, gr_hypreScalarFloor=1,gr_hypreVectorFloor=2

  type indexmapdef
     integer :: nvals=0
     integer, dimension(:), allocatable :: vals !This is assumed to be monotonic
  end type indexmapdef

  type HypreSolution
     ! The following variables should be set by the various physics routines
     integer :: solverType = -1
     integer :: precondType = -1
     real    :: CfTol
     real :: relTol = 0.0
     real :: absTol = 0.0
     real :: autoAbsTolFact = 0.0
     real :: absTolEff = 0.0
     integer :: minIter = 0
     integer :: maxIter = 1000
     integer :: infoLevel = 0
     logical :: printSolveInfo = .false.
     logical :: use2Norm=.false.
     integer :: floorType=gr_hypreNoFloor
     logical :: RecomputeResidual
     integer :: RecomputeResidualP
     integer :: slopeLimType
     logical :: RelChange
     real :: floor
     integer :: nVars
     type(MatrixCoeffs) :: MC ! contains general information about the type of derivatives needed and the default stencil to use
     ! These are internal variables
     integer(kind=HYPRETYPE) :: solver = 0
     integer(kind=HYPRETYPE) :: precond = 0
     integer(kind=HYPRETYPE) :: grid = 0
     integer(kind=HYPRETYPE) :: graph = 0
     integer(kind=HYPRETYPE) :: matA = 0
     integer(kind=HYPRETYPE) :: vecB = 0
     integer(kind=HYPRETYPE) :: vecX = 0
     integer(kind=HYPRETYPE), dimension(:), allocatable :: stencil
     integer, dimension(:,:,:), allocatable :: blockBounds ! Bounds for each local block
     integer, dimension(:,:,:,:), allocatable :: neghLevels !Array of neighbor levels for each block
     logical, dimension(:,:,:), allocatable :: lExternal
     integer, dimension(:), allocatable :: part !Part for each block
     integer, dimension(:,:), allocatable :: periodic_offset
     integer :: refineMin
     integer :: refineMax
     integer :: nParts
     logical :: gridIsSetup=.false.
     integer, dimension(:), allocatable :: HypreVarTypes
     type(indexmapdef), dimension(:), allocatable :: FaceMap ! Indices in iFactorB needed for each derivative at faces !Used for B, V, and E
     type(indexmapdef), dimension(:), allocatable :: EdgeMap ! Indices in iFactorB needed for each derivative at edges !Used for B and V cross derivs
     type(indexmapdef) :: FMap    ! Indices in iFactorF needed for cell centered derivs
     type(indexmapdef) :: GMap    ! Indices in iFactorG needed for cell centered values

  end type HypreSolution


  type(HypreSolution), dimension(NUMSYS), target :: gr_hypreSolutions


! To be deprecated
! AR: updated with latest things to be deprecated from flash4 branch
  integer, parameter :: range=SELECTED_INT_KIND(16)

  integer,save  :: gr_uhypreSolverType
  integer,save  :: gr_hyprePcType 
  real,   save  :: gr_hypreRelTol
  real,   save  :: gr_hypreRelTolMag
  real,   save  :: gr_hypreAbsTol
  real,   save  :: gr_hypreCfTol
  integer,save  :: gr_hypreMinIter
  integer,save  :: gr_hypreMaxIter
  integer,save  :: gr_hypreMaxIterMag
  integer,save  :: gr_hypreInfoLevel
  logical, save :: gr_hyprePrintSolveInfo
  
  integer (KIND=range), save :: gr_uhypreSolver
  integer (KIND=range), save :: gr_hyprePC
  integer (KIND=range), save :: gr_hypreGrid
  integer (KIND=range), save :: gr_hypreGraph
  integer (KIND=range), save :: gr_hypreMatA
  integer (KIND=range), save :: gr_hypreVecB
  integer (KIND=range), save :: gr_hypreVecX
  
  integer (KIND=range), save, ALLOCATABLE :: gr_hypreStencils(:)

  integer, allocatable, save ::  gr_hypreLower(:,:)
  integer, allocatable, save ::  gr_hypreUpper(:,:)
  integer, allocatable, save ::  gr_hypreNeghLevels(:,:,:,:) 
  integer, save :: gr_hypreNParts
  integer, save :: gr_hypreNVars  
  logical, save :: gr_hypreGridIsSetUp
  logical, save :: gr_hypreGridIsForAniso
  logical, save :: gr_hypreGridIsForMag
  logical, save :: gr_hypreSolnIsDelta = .FALSE.
  logical, save :: gr_hypreMagHarmonicAvg
  
  integer, save :: gr_hypreRefineMIN
  integer, save :: gr_hypreRefineMAX

  real,    save :: gr_asol, gr_speedlt 

  logical, save :: gr_hypreUseFloor
  real,    save :: gr_hypreFloor
  logical, save :: gr_hypreUseMagFloor
  real,    save :: gr_hypreMagFloor
  logical, save :: gr_hypreUse2Norm
  logical, save :: gr_hypreRecomputeResidual
  integer, save :: gr_hypreRecomputeResidualP
  logical, save :: gr_hypreRelChange
  real,    save :: gr_uhypreSolverAutoAbsTolFact
  
  real,    save :: gr_uhypreSolverAbsTolEff

  type (AllBlockRegions_t), allocatable, save :: gr_hypreSurrBlkSum(:)

  integer, save :: gr_hypreNStep = -1

  integer, save :: gr_hypreSlopeLimType
 
  integer, save :: gr_hypreResistivityForm


  interface remap
     module procedure remap1D, remap2D, remap3D, remap4D
  end interface remap

contains
  subroutine remap1D(x,m)
    integer, dimension(:), intent(inout) :: x
    type(indexmapdef), intent(in) :: m
    integer :: i
    do i=1,m%nvals
       where(x == m%vals(i)) x = i
    end do
  end subroutine remap1D


  subroutine remap2D(x,m)
    integer, dimension(:,:), intent(inout) :: x
    type(indexmapdef), intent(in) :: m
    integer :: i
    do i=1,m%nvals
       where(x == m%vals(i)) x = i
    end do
  end subroutine remap2D

  subroutine remap3D(x,m)
    integer, dimension(:,:,:), intent(inout) :: x
    type(indexmapdef), intent(in) :: m
    integer :: i
    do i=1,m%nvals
       where(x == m%vals(i)) x = i
    end do
  end subroutine remap3D

  subroutine remap4D(x,m)
    integer, dimension(:,:,:,:), intent(inout) :: x
    type(indexmapdef), intent(in) :: m
    integer :: i
    do i=1,m%nvals
       where(x == m%vals(i)) x = i
    end do
  end subroutine remap4D
  
       



    function uniquemap(x) result (s)
      integer, dimension(:), target :: x
      type(indexmapdef) :: s
      integer :: nunique, min_val, max_val, nvals
      integer, dimension(:), allocatable :: uniqvals
      nvals=size(x)
      allocate(uniqvals(nvals))
      nunique=0
      min_val=0 ! We don't want to include 0's
      max_val=maxval(x)
      do while (min_val < max_val)
         nunique=nunique+1
         min_val=minval(x,mask=x>min_val)
         uniqvals(nunique)=min_val
      end do
      s%nvals=nunique
      allocate(s%vals(nunique), source=uniqvals(1:nunique))
    end function uniquemap


end Module gr_uhypreData

  
