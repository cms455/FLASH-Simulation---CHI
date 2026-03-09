
!> This module contains routines and data structures to map potential paramesh coarse/fine neighbor configurations to matrix coefficients for linear system solves
!! The paramesh configuration is determined by the neighbor level mask (-1 for coarse neighbors, 0 for the same level neighbor, and 1 for fine neighbors) in a 3x3x3 array (in 3D) 
!! as well as the zones offset within the parent cell (ie whether the global index is even or odd).  The code currently assumes that any zone sharing an edge will be at most 1 level different
!!
!! The initialize subroutine calculates the possible unique paramesh configurations (taking symmetries into account) and for each, determines the necessary coefficients to
!! best approximate various directional derivatives at the faces between the central zone and any coarse/fine neighbors.  It does this by first determining which neighboring zones share an edge
!! with a given face - and then uses a least squares approach to determine the best weights.  For perpendicular derivatives between zones on the same level - it just does a simple difference
!! 
!! The get_graph_entries returns a list of graph entries suitable for use with Hypre
!!
!! The get_matrix_values routine returns the weights (ie matrix coefficients) for solving  $\displaystyle \sum_{d=1}^D \sum_{e=1}^2 \sum_{f=1}^{F_{de}} \left[\mu A\right]_{def} \left(-1\right)^e s_{dijk} \partial_j v_k$
!! where $\left \mu A\right]_{def}$ is in Bfact(d,e,f) and $s_{dijk}$ is in Afact(d,j,i,k)
!!
!! There are lots of symmetries to exploit (the coefficients are unchagned if we reorder the dimensions - or flip the coordinate system along x, y, z etc...)
!! So we can restrict ourselves to configurations that obey certain orderings - and then apply transformations as needed
!!
!! nstencils refers to neighboring zones on the same level
!! ngraphs refers to neighbors not on the same level
!! nneighbors refers to all zones that are used in calculating derivatives

module gr_uhypreParamesh
  use gr_uhypreLinearLeastSquares
  use Grid_interface,   ONLY : GRID_PDE_BND_NEUMANN, GRID_PDE_BND_DIRICHLET, GRID_PDE_BND_INTERNAL, GRID_PDE_BND_DIRICHLET_GHOST,&
                               GRID_PDE_BND_NEUMANN_GHOST
#include "Flash.h"
#include "constants.h"

  implicit none




  ! Stores weights and indices for various derivatives and cell face
  type weightsetdef
     real, dimension(:), allocatable :: weights ! neighbor weights to use for current derivative and subface location
     integer, dimension(:), allocatable :: indices ! neighbor indices to use for current derivative and subface location
  end type weightsetdef


  ! Used to store derivatives at a subedge
  type subedgedef
     type(weightsetdef) :: weightset !0:nDim for all possible derivative directions
  end type subedgedef


  ! Used to store values along the edge of a face
  type edgedef
     integer :: nsubedges = 0
     type(subedgedef), dimension(:), allocatable :: subedge ! nDim x # of subedges so to store weights etc... for all possible derivative directions
  end type edgedef

  ! Subcomponent of a face
  type subfacedef
     type(edgedef), dimension(:,:), allocatable :: edge 
     type(weightsetdef), dimension(:), allocatable :: weightset ! 0:nDim for all possible derivative directions     
  end type subfacedef

  ! Used to store components of a cell face (including multiple fine neighbor face information)
  type facedef
     integer :: nsubfaces = 0
     type(subfacedef), dimension(:), allocatable :: subface ! nDim x # of subfaces so to store weights etc... for all possible derivative directions
  end type facedef

  ! Stores information on what stencil/graph indices span boundaries for use in updating boundary conditions
  type boundarymapdef
     integer :: nPairs
     integer, dimension(:), allocatable :: exterior ! Neighbor indices corresponding to zones exterior to the chosen boundary
     integer, dimension(:), allocatable :: interior ! Neighbor indices corresponding to zones interior to the chosen boundary
     integer, dimension(:), allocatable :: parts    ! Part for interior/exterior pairs - needed for calculating terms for Neumann boundary conditions
  end type boundarymapdef

  ! Contains all indices needed to couple two classes of stencil components (center, xface, yface, zface)
  type graphdef
     integer :: ngraphs                                 ! Number of non-stencil neighbor zones
     integer, dimension(:), allocatable :: ipart        ! relative part offset for each graph entry
     integer, dimension(:,:), allocatable :: ipos       ! relative offset indices for each graph entry
  end type graphdef

  ! Contains config for a pair of variables
  type subconfigdef
     type(graphdef) :: graph                                         ! Contains list of graph entries for each var-var pair
     type(facedef), dimension(:,:), allocatable  :: face             ! Contains an entry for the face of each cell for each var-var pair
     type(weightsetdef), dimension(:), allocatable :: center         ! Contains weights and indices for derivatives at the zone center for each var-var pair
     type(boundarymapdef), dimension(:), allocatable :: boundarymap  ! Stores information on what stencil/graph indices span each of the lower boundaries
  end type subconfigdef

  ! Stores everything needed to calculate matrix coefficients and graph entries given a config of refine/coarse neighbors, and a choice of stencil type
  type configdef
     type(subconfigdef), dimension(:,:), allocatable :: subconfig  ! Contains config parameters for every pair of variables
  end type configdef

  ! Stores everything related to the regular fixed grid stencil used as the basis for building out graph entries
  type stencildef
     integer :: nStencils ! Number of stencil entries
     integer, dimension(:,:), allocatable :: offsets !index offset for each stencil component
     integer, dimension(:,:,:), allocatable :: iStencilND ! Spatial map (inverse of offsets array)
     integer, dimension(:), allocatable :: iStencilMask !Array containing the order in which stencil entries appear in the multidimensional layout
  end type stencildef


  ! Stores everything needed for solving derivatives for the given dimension
  type MatrixCoeffs
     integer :: nDim                 ! Number of dimensions
     integer :: nvars
     integer :: type                 ! Whether or not we need to calculate laplacians or include cross derivatives
     integer :: nconfigs      ! Number of possible neighbor level configs
     integer :: maxgraphs            ! Maximum number of non-stencil neighbors possible
     integer :: maxNeighbors         ! Maximum number of neighbors possible
     integer :: maxStencils          ! Maximum number of stencils
     integer :: signatureSize        ! Size of neighbor level signature
     integer, dimension(-1:1,-1:1,-1:1,-1:1,-1:1,-1:1) :: iSignature3D
     integer, dimension(-1:1,-1:1,-1:1) :: iSignature2D
     integer, dimension(-1:1) :: iSignature1D
     integer :: nAllStencils
     logical :: multiVarCoupling
     logical :: UseEdgeCenteredCrossDerivs=.false.
     integer, dimension(:), allocatable :: nStencils          ! Size of stencil for each variable
     integer, dimension(:,:), allocatable :: signature        ! Stores all of the neighbor level signatures
     type(configdef), allocatable, dimension(:) :: config ! Array of all possible configs to pre-caculate derivatives
     type(stencildef), dimension(:,:), allocatable :: stencil     ! Since default stencil entries need to be first - we need to know the default fixed grid stencil.
     integer, dimension(:,:,:,:), allocatable :: iFactorB    ! Indices in iFactorBMapVisc for transport coefficients
     integer, dimension(:,:,:),   allocatable :: iFactorE    ! Indices in solnvec to map to
     integer, dimension(:,:,:),   allocatable :: iFactorF    ! (nvars, nvars, nDIM)       - local derivatives 
     integer, dimension(:,:),     allocatable :: iFactorG    ! (nvars, nvars)             - local coupling involving factors of 1/r due to geometric source terms    
     integer, dimension(:,:,:,:), allocatable :: iFactorV    ! Indices in iFactorBMapVisc for transport coefficients
     integer, dimension(:,:),     allocatable :: iFactorC    ! (nvars, nvars)             - local coupling          
  end type MatrixCoeffs

  interface flip
     module procedure flip1d, flip2d, flip3d
  end interface flip

  public initMatrixCoeffs, getGraphEntries, getMatrixValues, testall, MatrixCoeffs
  
  private

contains


  !> This initializes the module global variables
  !! config, iStencilND, and offsets
  subroutine initMatrixCoeffs(MC, GridTypes)
    type(MatrixCoeffs), intent(inout) :: MC

    ! The following input arrays are used to determine what the stencil should look like between each pair of variables
    ! Anything that is non-zero is considered a needed coupling
    integer, dimension(:)       :: GridTypes ! (nvars)                    - Are variables zonal or face centered

    ! Local variables
    integer :: i,j
    integer :: var, var2, nvars, iconfig
    integer :: nDim
    integer :: type, dim, dim2
    logical, dimension(3,3,3) :: lneeded
    integer, dimension(3) :: iq

    nDim=MC%nDim
    nvars=MC%nvars
    select case(nDim)
    case(1)
       MC%nconfigs=3
       MC%signatureSize=1
       MC%maxNeighbors=5
    case(2)
       MC%nconfigs=15
       MC%signatureSize=3
       MC%maxNeighbors=30
    case(3)
       MC%nconfigs=163
       MC%signatureSize=6
       MC%maxNeighbors=50
    end select
        
!    MC%type=CROSSDERIVS
!    MC%useEdgeCenteredCrossDerivs=.true.
    allocate(MC%config(MC%nConfigs))
    allocate(MC%signature(MC%nConfigs, MC%signatureSize))
    allocate(MC%stencil(nvars,nvars))    
    allocate(MC%nstencils(nvars))
    MC%nstencils(:)=0
    call initSignatures(MC)
    do var=1,nvars
       do var2=1,nvars
          lneeded=.false.
          iq=(/2,2,2/)
          if (MC%iFactorG(var,var2) /= 0 .or. MC%iFactorC(var,var2) /= 0) lneeded(iq(1),iq(2),iq(3)) = .true.
          do dim=1,nDim
             do dim2=1,nDim
                if (dim == dim2) then
                   if (MC%iFactorB(var,var2,dim,dim2)/= 0 .or. MC%iFactorE(var,var2,dim)/=0 .or. MC%iFactorF(var,var2,dim)/=0 &
                         .or. MC%iFactorV(var,var2,dim,dim2)/=0)  then
                      ! We need the line in the dim direction
                      do i=1,3
                         iq(dim)=i
                         lneeded(iq(1),iq(2),iq(3))=.true.
                      end do
                      iq(dim)=2
                   end if
                else
                   if (MC%iFactorB(var,var2,dim,dim2) /= 0 .or. MC%iFactorV(var,var2,dim,dim2) /= 0) then
                      ! We need the whole dim/dim2 plane
                      do i=1,3
                         do j=1,3
                            iq(dim)=i
                            iq(dim2)=j
                            lneeded(iq(1),iq(2),iq(3))=.true.
                         end do
                      end do
                   end if
                   iq(dim)=2
                   iq(dim2)=2
                end if
             end do
          end do
          call initStencil(MC%stencil(var,var2), MC%nDim, lneeded)
          !write(*,*) 'Stencil for ', var, var2, mc%stencil(var,var2)%nstencils
          mc%nstencils(var)=mc%nstencils(var)+mc%stencil(var,var2)%nstencils
       end do
    end do
    mc%maxStencils=maxval(mc%nstencils)  !Total size of stencils across all variables
    call initConfigs(MC, GridTypes)        
    do iconfig=1,MC%nconfigs
       do var=1,nvars
          do var2=1,nvars
             MC%maxGraphs=max(MC%maxGraphs,MC%config(iconfig)%subconfig(var,var2)%graph%ngraphs)
          end do
       end do
    end do
    

    MC%multiVarCoupling = sum((/(mc%stencil(i,i)%nstencils,i=1,nvars)/)) /= sum(mc%stencil(:,:)%nstencils)

    MC%UseEdgeCenteredCrossDerivs=MC%UseEdgeCenteredCrossDerivs .and. sum((/(mc%stencil(i,i)%nstencils,i=1,nvars)/)) &
                                                                       /= sum(mc%stencil(:,:)%nstencils)
  end subroutine initMatrixCoeffs

  subroutine destroyMatrixCoeffs(MC)
    type(MatrixCoeffs), intent(inout) :: MC
    integer :: var, var2
    call destroyConfigs(MC)
    do var=1,MC%nvars
       do var2=1,MC%nvars
          call destroyStencil(MC%stencil(var,var2))
       end do
    end do
    call destroySignatures(MC%signature)
    deallocate(MC%signature)
    deallocate(MC%config)
  end subroutine destroyMatrixCoeffs

  !> This routine calculates all combination of neighbor masks assuming that the center zone is in the lower corner of a parent cell.
  !! If the zone is not in the lower corner of a parent cell - we can just flip the grid in x, y, or z, to make it so.
  !!
  !! This guarantees that in 1D, the neighbor level array should look like the following
  !!
  !! |  X  |  0  |  0  |
  !! 
  !! and the possibilities are determined by a single unique value for X (which can be -1, 0, or 1).  Note we are restricting ourselves to
  !! paramesh grids that do not have level jumps of 2 across faces - or edges (corners in 2D) - though in principle this is something that could be 
  !! relaxed if needed
  !!
  !! And in 2D we have
  !!
  !! |  X  |  0  |  0  |
  !! |  X  |  0  |  0  |
  !! |  XY |  Y  |  Y  |
  !!
  !! and the possibilities are determined by 3 unique values for X, Y, and XY which we will require to take on values -1, 0, or 1.
  !! While XY could be 2 or -2 without violating face level jumps of 1, we will assume that edge neighbors also are restricted to level jumps of 1.
  !!
  !! And in 3D we have
  !!    * Front Layer *    ||     * Middle Layer *    ||    * Back Layer *
  !! |  ZX |  Z  |  Z  |   ||   |  X  |  0  |  0  |   ||  |  X  |  0  |  0  | 
  !! |  ZX |  Z  |  Z  |   ||   |  X  |  0  |  0  |   ||  |  X  |  0  |  0  |    
  !! | XYZ |  YZ |  YZ |   ||   |  XY |  Y  |  Y  |   ||  |  XY |  Y  |  Y  | 
  !!
  !! We never will couple to the diagonal zones in 3D since we are choosing to restrict our stencils for derivatives - to involve only zones that share an edge 
  !! with the face where we are calculating the derivative - which means they must also share an edge with the central zone.  So we don't care about XYZ and there are no restrictions
  !! on level difference at true corners (ie in 3D)
  !!
  !!    * Front Layer *    ||     * Middle Layer *    ||    * Back Layer *
  !! |  -  |  Z  |  -  |   ||   |  X  |  0  |  0  |   ||  |  -  |  0  |  -  | 
  !! |  ZX |  Z  |  Z  |   ||   |  X  |  0  |  0  |   ||  |  X  |  0  |  0  |    
  !! |  -  |  YZ |  -  |   ||   |  XY |  Y  |  Y  |   ||  |  -  |  Y  |  -  | 
  !!
  !! so the possibilities are determined by 6 unique values for X, Y, Z, XY, YZ, and ZX
  !! which we will assume can only take on values -1, 0, or 1.
  !! We can also exploit symmetry to shuffle dimensions so that X <= Y <= Z and if possible - use XY <= YZ <= ZX to break any 'ties' between X, Y, and Z.

  subroutine initSignatures(MC)
    type(matrixCoeffs), intent(inout) :: MC
    integer :: x, y, z, xy, yz, zx ! indices to hold possible neighbor level values
    integer :: nconfig ! Counter for number of configs found
    
    nconfig = 0 ! Initialize counter
    select case(MC%nDim)
    case(1)
       do x=-1, 1
          nconfig=nconfig+1
          MC%signature(nconfig,:)=(/x/)
          MC%iSignature1D(x)=nconfig
       end do
    case(2)
       do x = -1, 1
          do y = -1, 1
!             if (x > y) cycle !We can use symmetry to restrict cases where x <= y
             if (abs(x-y) > 1) cycle !x and y share an edge, so must be within 1 level of each other
             do xy = -1, 1
                if (abs(xy - x) > 1 .or. abs(xy - y) > 1) cycle !xy and x share a face and must be within 1 level of each other.  The same for xy and y.
                nconfig=nconfig+1
                MC%signature(nconfig,:)=(/x,y,xy/)             
                MC%iSignature2D(x,y,xy)=nconfig
             end do
          end do
       end do
    case(3)
       do x = -1, 1
          do y = -1, 1 !We can use symmetry to restrict cases where x <= y
             if (abs(x-y) > 1) cycle !x and y share an edge
             do z = -1, 1 !We can use symmetry to restrict cases where y <= z
                if (abs(y-z) > 1 .or. abs(x-z) > 1) cycle ! y and z share an edge (as do x and z).
                do xy = -1, 1
                   if (abs(xy-x) > 1 .or. abs(xy-y) > 1) cycle !xy shares a face with x and y                 
                   do yz = -1, 1
                      if (abs(yz - y) > 1 .or. abs(yz - z) > 1) cycle !yz shares a face with y and z
                      do zx = -1, 1
                         if (abs(zx - z) > 1 .or. abs(zx - x) > 1) cycle !zx whares a face with z and x
                         
                         ! Now check if x y and z are all equal and we do not have xy <= yz <= zx                     
!                         if (x == y .and. y == z .and. (xy > yz .or. xy > zx .or. yz > zx)) cycle
 !                        if (x == y .and. yz > zx) cycle !We could swap x and y and get yz <= zx
  !                       if (y == z .and. xy > zx) cycle !We could swap y and z and get xy <= zx
                         ! Note we don't need to consider the special case x == z 
                         ! since we already have x <= y <= z and that would imply x == y == z which was already checked
                         
                         ! If we've made it here - then we have a unique config after taking into account all of the symmetries.
                         nconfig=nconfig+1
                         MC%signature(nconfig,:)=(/x,y,z,xy,yz,zx/)
                         MC%iSignature3D(x,y,z,xy,yz,zx)=nconfig
                      end do
                   end do
                end do
             end do
          end do
       end do
    end select
  end subroutine initSignatures

  subroutine destroySignatures(signature)
    integer, intent(inout), dimension(:,:) :: signature
    !Nothing to deallocate here
  end subroutine destroySignatures





  !> This routine initializes the global offset array that maps the stencil locations for regular meshes
  !!
  !! == 1D == iStencilMask          = 2 1 3
  !!          iStencil1D(packed)    = 2 1 3  
  !!
  !! iStencilND
  !! | 2 | 1 | 3 |
  !! 
  !! == 2D ==  iStencilMask         = 5 4 6 2 8 1 7 3 9
  !!           iStencil1D(packed)   = 6 4 8 2 1 3 7 5 9
  !!
  !! iStencilND
  !! | 7 | 5 | 9 |
  !! | 2 | 1 | 3 |
  !! | 6 | 4 | 8 |
  !! 
  !!
  !! == 3D == iStencilMask          =  10 9 11 7 13 3 17 6 12 8 14 2 16 4 18 1 15 5 19
  !!          iStencil1D(packed)    =  16 12 6 14 18 8 4 11 2 1 3 9 5 10 17 13 7 15 19
  !!
  !! iStencilND
  !! | -- | 19 | -- |
  !! | 13 |  7 | 15 |
  !! | -- | 17 | -- |
  !!
  !! |  9 |  5 | 10 |
  !! |  2 |  1 |  3 |
  !! |  8 |  4 | 11 |
  !!
  !! | -- | 18 | -- |
  !! | 12 |  6 | 14 |
  !! | -- | 16 | -- |
  subroutine initStencil(s, nDim, lneeded)
    type(stencildef), intent(inout) :: s
    integer, intent(in) :: nDim
    logical, dimension(:,:,:), intent(in) :: lneeded
    integer :: n, nx
    integer, dimension(nDim) :: offset
    integer :: dim, dim2, edge, edge2
    integer :: i
    integer, dimension(3**nDim) :: iStencil1D
    integer, dimension(3,2) :: mb
    integer, dimension(3) :: iq

    mb=0
    mb(1:nDim,1)=-1
    mb(1:nDim,2)=+1
    s%nStencils=count(lneeded)
    allocate(s%offsets(s%nStencils, nDim))
    allocate(s%iStencilND(mb(1,1):mb(1,2), mb(2,1):mb(2,2), mb(3,1):mb(3,2)))
    allocate(s%iStencilmask(s%nStencils))


    s%iStencilND=0
    
    
    n = 0 !Initialize counter
    ! Add self                
    offset=0
    iq=2
    if (lneeded(iq(1),iq(2),iq(3))) call addstencil(offset, n, s%offsets, s%iStencilND)
       

    ! Add face neighbors
    do dim=1, nDim
       do edge=-1, 1, 2
          offset(dim)=edge
          iq(dim)=2+edge
          if (lneeded(iq(1),iq(2),iq(3))) call addstencil(offset, n, s%offsets, s%iStencilND)
       end do
       offset(dim)=0
       iq(dim)=2
    end do
          

    ! Add face neighbors' neighbors
    do dim=1, nDim            
       do dim2 = dim+1, nDim ! Avoid double counting
          do edge=-1, 1, 2
             offset(dim)=edge
             iq(dim)=2+edge
             do edge2=-1, 1, 2                        
                offset(dim2)=edge2
                iq(dim2)=2+edge2
                if (lneeded(iq(1),iq(2),iq(3))) call addstencil(offset, n, s%offsets, s%iStencilND)
             end do
             offset(dim2)=0
             iq(dim2)=2
          end do
       end do
       offset(dim)=0
       iq(dim)=2
    end do
    
    iStencil1D=reshape(s%iStencilND,(/size(s%iStencilND)/)) ! Flatten iStencilND array
    s%istencilmask(pack(iStencil1D, iStencil1D /= 0)) = (/(i,i=1,s%nStencils)/) !Remove zeros from iStencil1D - and calculate the inverse mapping
  end subroutine initStencil



  subroutine destroyStencil(s)
    type(stencildef), intent(inout) :: s
    deallocate(s%iStencilmask)
    deallocate(s%iStencilND)
    deallocate(s%offsets)
  end subroutine destroyStencil

  !> This routine goes through all possible configs and calculates 
  !! graph entries and weights needed to approximate derivatives at each neighboring face
  !! It uses a discrete minigrid with spacing .25 dx so that finer zone centers have integer locations
  !! The origin of the minigrid is at the lower corner of the center zone (marked with an O)
  !! The central zone is 4 minizones across and it's center (marked with an C) is at (2,2) 
  !!
  !!    |----|----|----|----|
  !!    |    |    |    |    |
  !!    |    |    |    |    |
  !!    |----|----|----|----|
  !!    |    |    |    |    |
  !!    |    |    |    |    |
  !!    |----|----C----|----|
  !!    |    |    |    |    |
  !!    |    |    |    |    |
  !!    |----|----|----|----|
  !!    |    |    |    |    |
  !!    |    |    |    |    |
  !!    O----|----|----|----|
  !!(0,0) <- origin
  !!  
  subroutine initConfigs(MC, GridTypes)
    type(MatrixCoeffs), intent(inout) :: MC
    integer, dimension(:)       :: GridTypes ! (nvars)                    - Are variables zonal or face centered
  
    integer, dimension(MC%maxNeighbors) :: ipart !Array to store parts (levels) of graph (and stencil) entries
    integer, dimension(MC%maxNeighbors,3,2) :: iposbounds !Array to store bounding boxes of graph (and stencil) entries on meta-grid
    integer, dimension(MC%maxNeighbors,MC%nDim) :: ipos !Array to store indices of graph (and stencil) entries
    integer, dimension(MC%maxNeighbors) :: indexmap
    integer :: nneighbors ! Number of graph (and stencil) entries
    integer :: nconfig, i, j ! Loop counters
    integer, dimension(:,:,:), pointer :: nlvls
    
    integer, dimension(3,1,1), target :: nlvls1D !Neighbor level mask
    integer, dimension(3,3,1), target :: nlvls2D !Neighbor level mask
    integer, dimension(3,3,3), target :: nlvls3D !Neighbor level mask
    integer, dimension(3,2) :: iq
    integer, dimension(3) :: ip
    integer :: var,var2,nvars
    logical, dimension(MC%maxNeighbors) :: graphmask
    integer :: dim, dim2, iedge,nDim, kdim, iedge2, isubedge
    integer :: nneighbors_actual
    integer :: nstencils, ngraphs
    integer :: ncross

    nDim=MC%nDim
    if (nDim == 1) then
       nlvls=>nlvls1D
    elseif (nDim == 2) then
       nlvls=>nlvls2D
    elseif (nDim == 3) then
       nlvls=>nlvls3D
    end if
    nvars=MC%nvars

    ncross=nDim-1
    iq=0
    iq(1:nDim,1)=0
    iq(1:nDim,2)=4
    ! Loop over all possible configs and calculate solutions
    do nconfig = 1, MC%nconfigs    
       call genNeighborLevels(MC%signature(nconfig,:), nlvls, nDim)       ! Get neighbor level mask from signature
       associate(config=>mc%config(nconfig))
         allocate(config%subconfig(nvars,nvars))
         
         do var = 1, nvars
            do var2 = 1, nvars
               associate(subconfig=>config%subconfig(var,var2))

                 nstencils= mC%stencil(var,var2)%nstencils
                 call getGraph(nneighbors, ipart, iposbounds, nlvls, nDim, mC%stencil(var,var2))                       ! Determine all possible graph (and stencil) entries from neighbor level mask
                 allocate(subconfig%face(nDim,2))
                 call initFaces(nneighbors, iposbounds, nlvls, subconfig%face, nDim) ! Determine all possible faces (and solve for stencils for each derivative at each face)
                 allocate(subconfig%center(0:nDim))
                 call initWeightSet(nneighbors, iposbounds, subconfig%center, iq, nDim, overlapDim=2)
                 ipos=0
                 do i=1,nDim
                    ! The meta-grid has resolution of .25 * dx and the origin is at the lower corner of the main center zone.          
                    ipos(1:nneighbors,i)=iposbounds(1:nneighbors,i,1)*(2.0**ipart(1:nneighbors))/4        ! Calculate indices of graph (and stencil) entries on their respective meshes
                 end do
                 ! Need to trim unused graph entries based on iFactorB etc... and face weights
                 graphmask=.false.
                 graphmask(1:nstencils)=.true. !Include stencils always
                 
                 do dim=1,nDim
                    do iedge=1,2
                       associate(face=>subconfig%face(dim,iedge))
                         do i=1,face%nsubfaces
                            associate(subface=>face%subface(i))
                              do dim2=1,nDim                                 
                                 if (MC%iFactorB(var,var2,dim,dim2) /= 0 .or. MC%iFactorV(var,var2,dim,dim2) /= 0) then
                                    if (dim == dim2 .or. .not. MC%useEdgeCenteredCrossDerivs) then
                                       associate(weightset=>subface%weightset(dim2))
                                         graphmask(weightset%indices) = graphmask(weightset%indices) .or. weightset%weights /= 0.0
                                       end associate
                                    else
                                       kdim=modulo(dim2-dim-1,nDim)+1
                                       do iedge2=1,2                                 
                                          associate(edge=>subface%edge(kdim,iedge2))
                                            do isubedge=1,edge%nsubedges
                                               associate(subedge=>edge%subedge(isubedge))
                                                 associate(weightset=>subedge%weightset)
                                                   graphmask(weightset%indices) =&
                                                         graphmask(weightset%indices) .or. weightset%weights /= 0.0
                                                 end associate
                                               end associate
                                            end do
                                          end associate
                                       end do
                                    end if
                                 end if
                              end do
                              if(MC%iFactorE(var,var2,dim) /= 0.0) then                         
                                 associate(weightset=>subface%weightset(0))
                                   graphmask(weightset%indices) = graphmask(weightset%indices) .or. weightset%weights /= 0.0
                                 end associate
                              end if
                            end associate
                         end do
                       end associate
                    end do

                    if (MC%iFactorF(var,var2,dim) /= 0.0) then
                       associate(weightset=>subconfig%center(dim))
                         graphmask(weightset%indices) = graphmask(weightset%indices) .or. weightset%weights /= 0.0                   
                       end associate
                    end if
                 end do

             
                 if (MC%iFactorG(var,var2) /= 0.0) then
                    associate(weightset=>subconfig%center(0))
                      graphmask(weightset%indices) = graphmask(weightset%indices) .or. weightset%weights /= 0.0                   
                    end associate
                 end if
                 
                 
                 
                 !At this point we can filter out any graph entries that are not needed for any derivatives
                 nneighbors_actual=count(graphmask)
                 do dim=1,nDim
                    ipos(1:nneighbors_actual,dim)=pack(ipos(1:nneighbors,dim),graphmask(1:nneighbors))
                 end do
                 ipart(1:nneighbors_actual)=pack(ipart(1:nneighbors), graphmask(1:nneighbors))
                 
                 
                 indexmap=0
                 ! First create array that maps old indices to new indices (newindex=indexmap(oldindex))
                 indexmap(pack((/(i,i=1,nneighbors)/),graphmask(1:nneighbors)))=(/(i,i=1,nneighbors_actual)/)

                 nneighbors=nneighbors_actual
                 do dim=1,nDim
                    do iedge=1,2
                       associate(face=>subconfig%face(dim,iedge))
                         do i=1,face%nsubfaces
                            associate(subface=>face%subface(i))
                              do j=0,nDim
                                 associate(weightset=>subface%weightset(j))
                                   weightset%indices=indexmap(weightset%indices)                                   
                                 end associate
                              end do
                              if (mc%useEdgeCenteredCrossDerivs) then
                                 do kdim=1,nCross                                    
                                    do iedge2=1,2
                                       associate(edge=>subface%edge(kdim,iedge2))
                                         do isubedge=1,edge%nsubedges
                                            associate(subedge=>edge%subedge(isubedge))
                                              associate(weightset=>subedge%weightset)
                                                weightset%indices=indexmap(weightset%indices)
                                              end associate
                                            end associate
                                         end do
                                       end associate
                                    end do
                                 end do
                              end if
                            end associate
                         end do
                       end associate
                    end do
                 end do
                 
                 do dim=0,nDim
                    associate(weightset=>subconfig%center(dim))
                      weightset%indices=indexmap(weightset%indices)
                    end associate
                 end do
                 
                 ngraphs=nneighbors-nstencils            
                
                 ! Now we need to setup and save the graph entries
                 associate(graph=>subconfig%graph)

                   allocate(graph%ipos(ngraphs, nDim))
                   allocate(graph%ipart(ngraphs))                      
                   graph%ipos=ipos(nstencils+1:nstencils+ngraphs,1:nDim)
                   graph%ipart=ipart(nstencils+1:nstencils+ngraphs)

                   graph%ngraphs=ngraphs
                 end associate
                 
                 allocate(subconfig%boundarymap(nDim))
                 call initBoundaryMaps(nneighbors, nlvls, ipos, ipart, subconfig%boundarymap, nDim) ! Determine stencil indices to alter at physical boundaries
                 if (all(nlvls==0) .and. ngraphs > 0) then
                    write(*,*) 'Error - fixed grid has graph entries'
                    stop
                 end if
               end associate
            end do
         end do
       end associate

    end do
    
  end subroutine initConfigs


  subroutine destroyConfigs(MC)
    type(MatrixCoeffs), intent(inout) :: MC
    integer :: i,var,var2, j
    do i=1,MC%nconfigs
       associate(config=>MC%config(i))
         do var=1,MC%nvars
            do var2=1,MC%nvars
               associate(subconfig=>config%subconfig(var,var2))
                 call destroyBoundaryMaps(subconfig%boundarymap)
                 deallocate(subconfig%boundaryMap)
                 call destroyFaces(subconfig%face)
                 deallocate(subconfig%face)
                 call destroyWeightSet(subconfig%center)
                 deallocate(subconfig%center)
               end associate
            end do
         end do
         deallocate(config%subconfig)
       end associate
    end do
  end subroutine destroyConfigs
  
  !> Generates stencil/weight indices for interior/exterior pairs for use at domain boundaries  
  !! We only need to consider lower boundaries - and if we are at a domain boundary, the neighbor level
  !! should be the same on either side of the boundary.  This means that any stencil/graph entry that could
  !! be in a boundary - will have a mirror stencil/graph entry inside
  subroutine initBoundaryMaps(nneighbors, nlvls, ipos, ipart, boundarymap, nDim)
    integer, intent(in) :: nneighbors
    integer, dimension(:,:,:), intent(in) :: nlvls
    integer, dimension(:,:), intent(in) :: ipos
    integer, dimension(:), intent(in) :: ipart
    type(boundarymapdef), dimension(:), intent(inout) :: boundarymap
    integer, intent(in) :: nDim

    integer, dimension(nneighbors) :: interior, exterior, levels, parts
    integer :: dim
    integer, dimension(3,2) :: ip, iq !Bounding boxes for 'interior' vs 'exterior' entries in nlvls array
    integer, dimension(nDim) :: ipospair !Index that interior mirror should have
    integer :: npairs
    integer :: i, j
    logical :: lboundary
    integer :: crossdim
    ! Initialize bounding boxes to cover the entire nlvl array
    ip=1
    iq=1
    ip(1:nDim,2)=3
    iq(1:nDim,2)=3

    do dim=1,nDim
       lboundary=.true.
       interior=0  !Initialize these to zero so we can detect if an interior mirror was found
       exterior=0  !Not technically necessary       
       do crossdim=1,nDim
          iq(1:nDim,:)=2
          ip(1:nDim,:)=2
          ip(dim,:)=2 !Flatten the bounding box in the 'dim' dimension to be in the middle plane
          iq(dim,:)=1 !Flatten the bounding box in the 'dim' dimension to be in the lower plane          
          if (crossdim /= dim) then !Expand in other dimensions (one at a time) to check all edges used in cross-derivatives but avoid checking corners in 3D
             iq(crossdim,:)=(/1,3/)
             ip(crossdim,:)=(/1,3/)
             lboundary=lboundary .and. all(nlvls(ip(1,1):ip(1,2), ip(2,1):ip(2,2), ip(3,1):ip(3,2)) ==&
                  nlvls(iq(1,1):iq(1,2),iq(2,1):iq(2,2), iq(3,1):iq(3,2)))
          end if
          lboundary=lboundary .and. all(nlvls(ip(1,1):ip(1,2), ip(2,1):ip(2,2), ip(3,1):ip(3,2)) == &
               nlvls(iq(1,1):iq(1,2),iq(2,1):iq(2,2), iq(3,1):iq(3,2)))

       end do
       if (lboundary) then
          npairs=0 !Initialize counter
          do i=1,nneighbors !Loop over all graph entries to find ones that could be outside of domain boundary
             if (ipos(i,dim)==-1) then !Found one
                if (nDim==3 .and. all(abs(ipos(i,:))==1)) cycle !We don't have to worry about corner zones
                npairs=npairs+1
                exterior(npairs)=i     ! Store stencil/graph index
                ipospair(1:nDim)=ipos(i,1:nDim) !Interior mirror should have the same indices - except
                ipospair(dim)=0                 !in the dimension we are currently checking
                do j=1,nneighbors !Search through entries for matching ipos
                   if (ipart(j) == ipart(i)) then !Should be on the same level
                      if (all(ipos(j,1:nDim)==ipospair)) then !And have the right index
                         interior(npairs)=j                         
                         parts(npairs)=ipart(j)
                         exit
                      end if
                   end if
                end do
                if (interior(npairs)==0) then !We did not find a matching partner - indicating a logic error in this algorithm
                   call Driver_abortFlash('Something went wrong finding an interior partner')
                end if
             end if
          end do
          boundarymap(dim)%npairs=npairs
          allocate(boundarymap(dim)%interior(npairs))
          allocate(boundarymap(dim)%exterior(npairs))
          allocate(boundarymap(dim)%parts(npairs))
          boundarymap(dim)%interior=interior(1:npairs)
          boundarymap(dim)%exterior=exterior(1:npairs)
          boundarymap(dim)%parts=parts(1:npairs)
       else
          boundarymap(dim)%npairs=0
       end if
       ! Reset bounding boxes to cover entire nlvl array
       ip(dim,:)=(/1,3/)
       iq(dim,:)=(/1,3/)
    end do
  end subroutine initBoundaryMaps


  subroutine destroyBoundaryMaps(boundarymap)
    type(boundarymapdef), intent(inout), dimension(:) :: boundarymap
    integer :: i
    do i=1,size(boundarymap)
       if (boundarymap(i)%npairs > 0) then
          deallocate(boundarymap(i)%interior)
          deallocate(boundarymap(i)%exterior)
          deallocate(boundarymap(i)%parts)
       end if
    end do
  end subroutine destroyBoundaryMaps
    
  !> This is a helper routine for setup_stencil_offsets
  !! This increments the counter n, stores offset in the module offsets array
  !! and updates the module iStencilND array as well.
  subroutine addStencil(offset, n, offsets, iStencilND)
    integer, intent(inout), dimension(:,:) :: offsets
    integer, intent(inout) :: n
    integer, intent(in), dimension(:) :: offset
    integer, intent(inout), allocatable, dimension(:,:,:) :: iStencilND  ! This needs to be declared allocatable so that the correct lower bounds are passed (F2003)
    integer, dimension(3) :: ip
    n=n+1 ! Increment counter
    offsets(n,:)=offset ! Update global offsets array
    ! Update spatial stencil lookup array iStencilND
    ip = 0
    ip(1:size(offset)) = offset ! iStencilND is 1 indexed (even though offsets go from -1 to 1)
    iStencilND(ip(1),ip(2),ip(3)) = n ! Store stencil # at corresponding spatial position

  end subroutine addStencil


  !> This routine generates a neighbor level mask given a paramesh neighbor signature.
  subroutine genNeighborLevels(signature, nlvls, nDim)
    integer, dimension(:), intent(in) :: signature
    integer, dimension(:,:,:), intent(out) :: nlvls        
    integer, intent(in) :: nDim

    if (nDim == 1) then
       nlvls(1,1,1) = signature(1) ! x
       nlvls(2:3,1,1) = 0 ! sibling zones
    elseif (nDim == 2) then
       nlvls(1,2:3,1) = signature(1) !x
       nlvls(2:3,1,1) = signature(2) !y
       nlvls(1,1,1) = signature(3) !xy
       nlvls(2:3,2:3,1) = 0 ! sibling zones
    else
       nlvls(1,2:3,2:3) = signature(1) !x
       nlvls(2:3,1,2:3) = signature(2) !y
       nlvls(2:3,2:3,1) = signature(3) !z
       nlvls(1,1,2:3) = signature(4) !xy
       nlvls(2:3,1,1) = signature(5) !yz
       nlvls(1,2:3,1) = signature(6) !zx            
       nlvls(2:3,2:3,2:3) = 0 ! sibling zones
    end if
  end subroutine genNeighborLevels


  !> This routine identifies all neighboring zones that share an edge with the center zone
  !! It does the calculations using the bounding boxes on the minigrid
  subroutine getGraph(nneighbors, ipart, ipos, nlvls, nDim, stencil)
    integer, intent(out) :: nneighbors
    integer, intent(out), dimension(:) :: ipart !maxgraphs
    integer, intent(out), dimension(:,:,:) :: ipos !(maxNeighbors,3,2) !Bounding box of all graphs on discrete grid
    integer, intent(in), dimension(:,:,:) :: nlvls
    integer, intent(in) :: nDim
    type(stencildef), intent(in) :: stencil
    integer :: i, j, k, imax, jmax, kmax, dx
    integer :: ii, jj, kk, iimax, jjmax, kkmax, ddx
    integer, dimension(3) :: ip, iip
    integer, dimension(3,2) :: iq

    nneighbors=0 ! Initialize graph counter

    ! Determine loop bounds based on dimensionality
    imax = 3
    jmax = 1
    kmax = 1
    iimax = 2
    jjmax = 1
    kkmax = 1      
    if (nDim >= 2) then
       jmax=3 
       jjmax=2 !Number of fine zones to sub-cycle over in y direction
       if (nDim == 3) then
          kmax=3
          kkmax=2 !Number of fine zones to sub-cycle over in z direction
       end if
    end if


    ! Add graph entries for stencils first

    ipos=0

    ! Now add all the stencil entries (even if they may not actually exist in the grid)

    ! But put the positions very far away so they won't overlap with any faces and be used in weights etc...
    ipart(1:stencil%nStencils)=0
    ipos(1:stencil%nStencils,:,:)=-1000 !The base zone has a size of 4 - so this is plenty far enough away 
    nneighbors=stencil%nStencils

    ! Loop over nlvl array and for each one - determine whether a zone with the given level and offset - would share an edge
    iq=0
    do i=1,imax
       do j=1,jmax
          do k=1,kmax               
             ip=(/i,j,k/)
             ip(1:nDim)=ip(1:nDim)-2 ! Get relati1ve zone coordinates from position in nlvl array.  (We are only going to use ip(1:nDim))
             ip(nDim+1:)=0
             select case (nlvls(i,j,k))
             case(-1) !Coarser parent cell
                dx=8
                iq(1:nDim,1)=ip(1:nDim)*dx
                iq(1:nDim,2)=iq(1:nDim,1)+dx                  
                call addgraph(nneighbors, ipart, ipos, -1, iq, nDim)
             case(0) !Neighbor on same level
                dx=4
                iq(1:nDim,1)=ip(1:nDim)*dx
                iq(1:nDim,2)=iq(1:nDim,1)+dx               
                if (stencil%iStencilND(ip(1),ip(2),ip(3)) == 0) then ! Zone not in stencil already - so add as a graph term even though on same level
                   call addgraph(nneighbors, ipart, ipos, 0, iq, nDim)
                else !add it (by making the position accurate) in the right slot
                   ipart(stencil%iStencilND(ip(1),ip(2),ip(3)))=0
                   ipos(stencil%iStencilND(ip(1),ip(2),ip(3)),:,:)=iq                  
                end if
             case(1) !Finer child cell
                dx=4 !Start with parent zone - and then subcycle for all fine zones
                do ii=1,iimax
                   do jj=1,jjmax
                      do kk=1,kkmax
                         ddx=2
                         iip=(/ii,jj,kk/) - 1
                         iq(1:nDim,1)=ip(1:nDim)*dx + iip(1:nDim)*ddx
                         iq(1:nDim,2)=iq(1:nDim,1)+ddx
                         call addgraph(nneighbors, ipart, ipos, 1, iq, nDim)
                      end do
                   end do
                end do
             end select
          end do
       end do
    end do
  end subroutine getGraph


  !> This checks whether a zone with bounding box iq shares an edge with the center zone
  ! To share an edge, the overlap region must be at least one-dimensional (having at least 1 non-zero extent with the remaining being zero)
  subroutine addgraph(nneighbors, parts, ipos, level, iq, nDim)
    integer, intent(inout) :: nneighbors
    integer, dimension(:), intent(inout) :: parts !(maxneighbors)
    integer, dimension(:,:,:), intent(inout) :: ipos !(maxneighbors,3,2)
    integer, intent(in) :: level ! Zone level
    integer, dimension(3,2), intent(in) :: iq ! Bounding box in meta-grid
    integer, intent(in) :: nDim

    integer, dimension(3,2) :: mb ! Bounds of center zone
    integer, dimension(3,2) :: mc ! Overlap region
    integer, dimension(3) :: dx ! Size of overlap region
    integer :: n, m
    logical :: isconnected

    ! Get bounds of center zone
    mb=0
    mb(1:nDim,2)=4
    mc(1:nDim,1)=max(mb(1:nDim,1), iq(1:nDim,1)) !Get lower corner of overlap region
    mc(1:nDIm,2)=min(mB(1:nDim,2), iq(1:nDim,2)) !Get upper corner of overlap region
    dx(1:nDim)=mc(1:nDim,2)-mc(1:nDim,1) !Get size of overlap region
    dx(nDim+1:3)=1 ! Unit overlap extent in higher dimensions

    n = count(dx >= 0) !Number of dimensions in which regions are adjacent
    m = count(dx > 0) !Number of dimensions in which regions overlap

    !isconnected = m >= 1 .and. n == 3 ! To share an edge - there must be at least 1 dimension of finite overlap - with the remaining having 0 extent (but not negative)
    ! Switched this to 0 to pick up corners that might be needed for edge derivatives
    isconnected = m >= 0 .and. n == 3 ! To share an edge - there must be at least 1 dimension of finite overlap - with the remaining having 0 extent (but not negative)

    if (isconnected) then !Add it to the list
       nneighbors=nneighbors+1
       parts(nneighbors)=level
       ipos(nneighbors,:,:)=iq
    end if

  end subroutine addgraph


  !> This subroutine determines how many subfaces coincide with each center zone face and
  !! loops over them setting up each subface
  subroutine initFaces(nneighbors, ipos, nlvls, face, nDim)
    integer, intent(in) :: nneighbors
    integer, dimension(:,:,:), intent(in) :: ipos
    integer, dimension(:,:,:), intent(in) :: nlvls
    type(facedef), dimension(nDim,2), intent(inout) :: face
    integer, intent(in) :: nDim

    integer, dimension(3) :: ip
    integer, dimension(3,2) :: iq, ie
    integer :: dim, k, jdim, kdim, dim2, kedge
    integer :: edge, edge2
    integer, parameter :: overlapDim=1 !Minimum dimension of overlap region for zones to be included in calculation (1 = share an edge)
    integer :: ncross !Number of cross derivatives
    integer, dimension(2,2) :: edgelvls
    ip=1
    ip(1:nDim)=2
    ncross=nDim-1
    do dim=1,nDim
       do edge=1,2
          iq(1:nDim,1)=0 !Start with bounding box of center zone in discrete grid at 1/4 resolution
          iq(1:nDim,2)=4
          ip(dim)=2+(-1)**edge !offset to neighbor          
          iq(dim,:)=2+2*(-1)**edge !collapse bounding box to face center          

          if (nDim == 3 .and. nlvls(ip(1),ip(2),ip(3)) < 1) then
             ! We could have a level 0 face with level 1 edges
             ! Check for refinement levels of face edges 
             do dim2=1,nCross
                kdim=mod(dim+dim2-1,nDim)+1
                do kedge=1,2
                   ie(1:nDim,1:2)=2
                   ie(dim,edge)=ie(dim,edge)+(-1)**edge
                   ie(kdim,kedge)=ie(kdim,kedge)+(-1)**kedge                  
                   edgelvls(dim2,kedge)=maxval(nlvls(ie(1,1):ie(1,2), ie(2,1):ie(2,2), ie(3,1):ie(3,2)))
                end do
             end do
          else
             ! In 2D - edges are only in z direction and can't be refined
             ! And if the face is refined - the edges won't be further refined
             edgelvls=0
          end if


          select case (nlvls(ip(1),ip(2),ip(3)))
          case(-1:0) ! If neighbor zone is a parent or sibling - then just 1 face to consider here
             face(dim,edge)%nsubfaces=1
             allocate(face(dim,edge)%subface(face(dim,edge)%nsubfaces))                        

             call initSubFace(nneighbors, ipos, face(dim,edge)%subface(1), iq, nDim, overlapDim, dim, edgelvls, 4)
             
          case(1) ! Need to consider potentially multiple faces with finer mesh neighbors
             if (nDim == 1) then !Still just one face

                face(dim,edge)%nsubfaces=1
                allocate(face(dim,edge)%subface(face(dim,edge)%nsubfaces))
                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(1), iq, nDim, overlapDim, dim, edgelvls, 2)

             elseif (nDim == 2) then !2 faces (edges)

                face(dim,edge)%nsubfaces=2
                allocate(face(dim,edge)%subface(face(dim,edge)%nsubfaces))        
                jdim=modulo(dim,nDim)+1
                iq(jdim,2)=2 !Shrink j direction by 2
                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(1), iq, nDim, overlapDim, dim, edgelvls, 2)
                
                iq(jdim,:)=iq(jdim,:)+2
                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(2), iq, nDim, overlapDim, dim, edgelvls, 2)

             elseif (nDim==3) then !4 faces

                face(dim,edge)%nsubfaces=4
                allocate(face(dim,edge)%subface(face(dim,edge)%nsubfaces))        
                jdim=modulo(dim,nDim)+1 !Dimensions are ordered cyclically here.  This will be important when we map from standard orientation to actual orientation
                kdim=modulo(dim+1,nDim)+1 
                iq(jdim,2)=2
                iq(kdim,2)=2

                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(1), iq, nDim, overlapDim, dim, edgelvls, 2)
                iq(jdim,:)=iq(jdim,:)+2
                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(2), iq, nDim, overlapDim, dim, edgelvls, 2)
                iq(jdim,:)=iq(jdim,:)-2
                iq(kdim,:)=iq(kdim,:)+2
                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(3), iq, nDim, overlapDim, dim, edgelvls, 2)
                iq(jdim,:)=iq(jdim,:)+2
                call initSubFace(nneighbors, ipos, face(dim,edge)%subface(4), iq, nDim, overlapDim, dim, edgelvls, 2)
             end if
          end select
       end do
    end do
  end subroutine initFaces

  subroutine destroyFaces(face)
    type(facedef), dimension(:,:), intent(inout) :: face
    integer :: dim, edge, i, j, kdim, edge2
    do dim=1,size(face, 1)
       do edge=1,2
          do i=1,face(dim,edge)%nsubfaces
             call destroySubFace(face(dim,edge)%subface(i))
          end do
          deallocate(face(dim,edge)%subface)
       end do
    end do
  end subroutine destroyFaces


  subroutine initSubFace(nneighbors, ipos, subface, iposface, nDim, overlapDim, dim, edgelvls, facesize)
    integer, intent(in) :: nneighbors !Number of graph entries to consider
    integer, dimension(:,:,:), intent(in) :: ipos !Bounding box of all graph values
    type(subfacedef), intent(inout) :: subface !Used to store weights/indices for each directional derivative
    integer, dimension(3,2), intent(in) :: iposface !Bounding box of face under consideration
    integer, intent(in) :: nDim
    integer, intent(in) :: overlapDim
    integer, intent(in) :: dim
    integer, dimension(2,2), intent(in) :: edgelvls
    integer, intent(in) :: facesize
    integer, dimension(3,2) :: iposedge
    integer :: nCross
    integer :: dim2, kdim, edge, dim3, i
    type(weightsetdef), dimension(0:3) :: weightset
    nCross=nDim-1
    allocate(subface%weightset(0:nDim))
    call initWeightSet(nneighbors, ipos, subface%weightset, iposface, nDim, overlapDim)

    allocate(subface%edge(nCross,2))
    do dim2=1,nCross
       kdim=mod(dim+dim2-1,nDim)+1
       dim3=6-dim-kdim !mod(dim+dim2,nDim)+1 !in 2D, dim3 will just be dim - but won't be used
       do edge=1,2
          iposedge=iposface
          iposedge(kdim,:)=iposface(kdim,edge)
          if (nDim == 3 .and. edgelvls(dim2,edge) == 1) then
!             This all needs to be tested
             subface%edge(dim2,edge)%nsubedges=2
             allocate(subface%edge(dim2,edge)%subedge(2))
             iposedge(dim3,2)=iposedge(dim3,2)-facesize/2
             call initweightset(nneighbors,ipos, weightset, iposedge, nDim, overlapDim)
             subface%edge(dim2,edge)%subedge(1)%weightset=weightset(kdim)
             call destroyweightset(weightset)

             iposedge(dim3,:)=iposedge(dim3,:)+facesize/2
             call initweightset(nneighbors,ipos,weightset, iposedge, nDim, overlapDim)
             subface%edge(dim2,edge)%subedge(2)%weightset=weightset(kdim)
             call destroyweightset(weightset)
          else
             subface%edge(dim2,edge)%nsubedges=1
             allocate(subface%edge(dim2,edge)%subedge(1))
             call initweightset(nneighbors,ipos,weightset, iposedge, nDim, overlapDim)
             subface%edge(dim2,edge)%subedge(1)%weightset=weightset(kdim)
             call destroyweightset(weightset)
          end if
       end do
    end do

  end subroutine initSubFace


  !> This routine takes a set of bounding boxes for neighboring zones - as well as a bounding box
  !! for the current subface - and determines which neighboring zones are 'adjacent' to the subface
  !! To be adjacent, the overlap region of the zone with the face must be 1 or 2 (or I suppose 3) dimensional (and it must have zero size in the remaining directions)  
  subroutine initWeightSet(nneighbors, ipos, weightset, iposface, nDim, overlapDim)
    integer, intent(in) :: nneighbors !Number of graph entries to consider
    integer, dimension(:,:,:), intent(in) :: ipos !Bounding box of all graph values
    type(weightsetdef), dimension(0:), intent(inout) :: weightset !Used to store weights/indices for each directional derivative
    integer, dimension(3,2), intent(in) :: iposface !Bounding box of face under consideration
    integer, intent(in) :: nDim
    integer, intent(in) :: overlapDim
    integer, dimension(nneighbors) :: indices
    integer :: nneighborsface
    real, dimension(nneighbors, nDim) :: x
    real, dimension(0:nDim, nneighbors) :: w
    integer, dimension(nneighbors) :: neighborquality
    integer :: i,j
    integer, dimension(nDim,2) :: mc
    integer, dimension(3) :: dx
    integer :: n, m
    logical :: isconnected
    real, parameter :: dx_meta=.25
    integer :: nkeep
    nneighborsface=0

    do i=1,nneighbors
       mc(1:nDim,1)=max(ipos(i,1:nDim,1), iposface(1:nDim,1))
       mc(1:nDim,2)=min(ipos(i,1:nDim,2), iposface(1:nDim,2))
       dx(1:nDim)=mc(1:nDIm,2)-mc(1:nDim,1)
       dx(nDim+1:3)=1 ! Unit overlap extent in higher dimensions
       n = count(dx >= 0) !Number of dimensions in which regions are adjacent
       m = count(dx > 0)  !Number of dimensions in which regions overlap       
       
       isconnected = n == 3 ! To share an edge - there must be at least 1 dimension of overlap - with the remaining either overlapping or adjacent

       if (isconnected) then ! Add it to the list
          nneighborsface=nneighborsface+1          
          indices(nneighborsface)=i
          x(nneighborsface, 1:nDim)=dx_meta*(.5*(ipos(i,1:nDim,1)+ipos(i,1:nDim,2)) - .5*(iposface(1:nDim,1)+iposface(1:nDim,2))) !times 4 to back to resolution of center zone
          neighborquality(nneighborsface)=m
       end if
    end do   

    ! Allocate and store graph entries and calculate weights for this subface
    call getFaceWeights(x(1:nneighborsface,:), neighborquality(1:nneighborsface), w(:, 1:nneighborsface), nDim)
   
    do i=0,nDim
       nkeep=count(w(i,1:nneighborsface) /= 0.0)
       allocate(weightset(i)%indices(nkeep))
       allocate(weightset(i)%weights(nkeep))
       weightset(i)%indices=pack(indices(1:nneighborsface), w(i,1:nneighborsface)/=0.0)
       weightset(i)%weights=pack(w(i,1:nneighborsface), w(i,1:nneighborsface)/=0.0)
    end do

    
  end subroutine initWeightSet

  subroutine destroySubFace(subface)
    type(subfacedef), intent(inout) :: subface
    call destroyWeightSet(subface%weightset)
    deallocate(subface%weightset)
  end subroutine destroySubFace
  
  subroutine destroyWeightSet(weightset)
    type(weightsetdef), dimension(:) :: weightset
    integer :: i
    do i=lbound(weightset,1),ubound(weightset,1)
       if (allocated(weightset(i)%indices)) then    
          deallocate(weightset(i)%indices)
          deallocate(weightset(i)%weights)
       end if
    end do
  end subroutine destroyWeightSet

  !> This subroutine determines weights to use given zone positions to best approximate various derivatives at a face.
  !! It solves for the desired 0th or 1st derivative - while trying to minimize the higher order derivatives
  !! using a constrained least squares approach
  subroutine getFaceWeights(x, q, w, nDim)
    real, intent(in), dimension(:,:) :: x !positions to consider (nneighbors, ndim)
    integer, intent(in), dimension(:) :: q !neighbor quality !Share a volume [3], share a face [2], share an edge [1], share a vertex [0]
    real, intent(out), dimension(0:,:) :: w ! weights for each dimension
    
    integer, intent(in) :: nDim
    integer :: i, n, npts, quality
    real, dimension(:,:), allocatable :: M
    real, dimension(:), allocatable :: B, wpack
    logical, dimension(:), allocatable :: mask

    integer :: err
    integer :: maxderivs
    logical, dimension(0:nDim) :: lsolved

    select case(nDim)
    case(1)
       maxderivs=3
    case(2)
       maxderivs=6
    case(3)
       maxderivs=10
    end select
    npts=size(x,1)
    allocate(M(maxderivs, npts), mask(npts))
    allocate(B(maxderivs))
    allocate(wpack(npts))
    B=0
    lsolved=.false. ! Flag each derivative as not yet being solved
    w=0
    do quality=3,0,-1 !Loop over quality trying to find solutions to derivs that use the maximal quality of neighbors (highest dimension overlap)
       mask = q >= quality
       n=count(mask)
       if (n == 0) cycle 
       if (all(lsolved)) cycle
       if (nDim == 1) then
          M(1,1:n)=1
          M(2,1:n)=pack(x(:,1),mask)
          M(3,1:n)=pack(x(:,1)*x(:,1)/2,mask)
       elseif (nDim == 2) then
          M(1,1:n)=1
          M(2,1:n)=pack(x(:,1),mask)
          M(3,1:n)=pack(x(:,2),mask)
          M(4,1:n)=pack(x(:,1)*x(:,1)/2,mask)
          M(5,1:n)=pack(x(:,2)*x(:,2)/2,mask)
          M(6,1:n)=pack(x(:,1)*x(:,2),mask)
       else
          M(1,1:n)=1
          M(2,1:n)=pack(x(:,1),mask)
          M(3,1:n)=pack(x(:,2),mask)
          M(4,1:n)=pack(x(:,3),mask)
          M(5,1:n)=pack(x(:,1)*x(:,1)/2,mask)
          M(6,1:n)=pack(x(:,2)*x(:,2)/2,mask)
          M(7,1:n)=pack(x(:,3)*x(:,3)/2,mask)
          M(8,1:n)=pack(x(:,1)*x(:,2),mask)
          M(9,1:n)=pack(x(:,2)*x(:,3),mask)
          M(10,1:n)=pack(x(:,3)*x(:,1),mask)
       end if
       ! Loop over dimensions solving for coefficients for each
       do i=0,nDim

          if (lsolved(i)) cycle !We already solved for this derivative using better quality neighbors          

          B(i+1)=1
          if (n>nDim+1) then !More pts then derivatives so use constrained least squares
             call linsqln(real(M(nDim+2:,1:n)), real(B(nDim+2:)), real(M(1:nDim+1,1:n)), real(B(1:nDim+1)), wpack(1:n), err)
             if (err == 0) then
                if (maxval(abs(matmul(M(1:nDim+1,1:n),wpack(1:n)) - B(1:nDim+1))) < 1e-6) then
                   lsolved(i)=.true.
                end if
             end if
          end if
          if (.not. lsolved(i)) then !no extra pts or unable to solve using constrained least squares for some reason (likely because the neighbors are degenerate)
             call leastsquares(M(1:nDim+1,1:n), B(1:nDim+1),wpack(1:n),err)
             if (err == 0) then
                if (maxval(abs(matmul(M(1:nDim+1,1:n),wpack(1:n)) - B(1:nDim+1))) < 1e-6) then
                   lsolved(i)=.true.
                end if
             end if
          end if
          if (lsolved(i)) then
             where(abs(wpack(1:n)) <= 1e-6) wpack(1:n)=0
             w(i,1:npts)=unpack(wpack(1:n),mask,w(i,1:npts))
          end if
          B(i+1)=0
       end do
    end do
    if (.not. all(lsolved)) then
       write(*,*) 'Failed to find coefficients for all derivatives'
       write(*,*) lsolved
       write(*,*) npts
       write(*,*) x
    end if
    
  end subroutine getFaceWeights



  !> This routine takes a nlvls array and the current zone offset within the parent cell and finds the correct config
  !! It returns '0' if there is no matching config
  subroutine getSetup(MC, nlvls, ioff, iconfig)
    type(MatrixCoeffs), intent(in) :: MC
    integer, dimension(:,:,:), intent(in) :: nlvls
    integer, dimension(:), intent(in) :: ioff
    integer, intent(inout) :: iconfig

    integer, dimension(size(nlvls,1), size(nlvls,2),size(nlvls,3)) :: nlvls2
    integer, dimension(MC%signatureSize) :: signature, sigtemp
    integer :: i
        
    ! First flip nlvls
    ! then sort to determine the dimordering
    nlvls2=flip(nlvls, ioff)
    iconfig=0
    if (mC%nDim == 1) then
       signature(1)=nlvls2(1,1,1)  
       if (.not. all(nlvls2(2:3,1,1)==0)) return !sanity check
    elseif (mC%nDim == 2) then
       signature = (/nlvls2(1,2,1), nlvls2(2,1,1), nlvls2(1,1,1)/)   
       if (.not. all(nlvls2(1,2:3,1) == signature(1))) return
       if (.not. all(nlvls2(1,2:3,1) == signature(1))) return
       if (.not. all(nlvls2(2:3,2:3,1) == 0)) return
    else
       signature = (/nlvls2(1,2,2), nlvls2(2,1,2), nlvls2(2,2,1), nlvls2(1,1,2), nlvls2(2,1,1), nlvls2(1,2,1)/)
       if (.not. all(nlvls2(1,2:3,2:3) == signature(1))) return !sanity check
       if (.not. all(nlvls2(2:3,1,2:3) == signature(2))) return !sanity check
       if (.not. all(nlvls2(2:3,2:3,1) == signature(3))) return !sanity check
       if (.not. all(nlvls2(1,1,2:3) == signature(4))) return !sanity check
       if (.not. all(nlvls2(2:3,1,1) == signature(5))) return !sanity check
       if (.not. all(nlvls2(1,2:3,1) == signature(6))) return !sanity check
       if (.not. all(nlvls2(2:3,2:3,2:3) == 0)) return !sanity check    end if
       
    end if
    if (iconfig > 1 .and. iconfig < MC%nconfigs) then !Check to see if user provided iconfig is right
       if (all(signature == MC%signature(iconfig,:))) then
          return
       end if
    end if
    
    if (MC%nDim==1) then
       iconfig=MC%iSignature1D(signature(1))
    elseif (MC%nDim == 2) then
       iconfig=MC%iSignature2D(signature(1), signature(2),signature(3))
    else
       iconfig=MC%iSignature3D(signature(1), signature(2),signature(3),signature(4),signature(5),signature(6))
    end if

    if (iconfig == 0) then
          write(*,*) nlvls2
          write(*,*) ioff
          write(*,*) nlvls
          call Driver_abortFlash('Unable to find a matching config')
    end if
  end subroutine getSetup


  !> This routine gets the relative indices and part for graph entries given
  !! the array of neighbor levels and the offset within the parent zone
  !! iconfig and dimorder can be returned to save time in getMatrixValues  
  subroutine getGraphEntries(MC, nlvls, ioff, ngraph, ipos, ipart, lExternal, iconfig)
    type(MatrixCoeffs), intent(in) :: MC
    integer, dimension(:,:,:), intent(in) :: nlvls
    integer, dimension(:), intent(in) :: ioff
    integer, dimension(:,:), intent(out) :: ngraph !(nvar,nvar)
    integer, dimension(:,:,:,:), intent(out) :: ipos ! (nvar,nvar,ngraphs,nDim)  !(MC%maxgraphs, nDim)
    integer, dimension(:,:,:), intent(out) :: ipart ! (nvar,nvar,ngraphs)  !(MC%maxgraphs)
    logical, dimension(:,:), intent(in) :: lExternal !So we don't make graph entries to regions outside of boundary.  It is up to the calling routine to periodic wrap indices if needed
    integer, intent(out), optional :: iconfig

    !logical, inte(in), dimension(1:nStencils) :: stencilmask ! Mask that flags each stencil entry as part of the official stencil - vs a graph entry
    logical, dimension(MC%maxNeighbors) :: linclude
    integer :: nexclude
    integer :: iconfig_
    integer :: i
    integer :: dim, edge
    logical :: lboundary
    integer :: nkeep
    integer :: nstencils
    integer :: nDim, nvars
    integer :: var,var2
    integer :: ngraphs
    if (present(iconfig)) iconfig_=iconfig
    call getSetup(MC, nlvls, ioff, iconfig_)
    ! Cycle the position (and we will reflect it later) for the actual graph connections
    
    nvars=mc%nvars
    nDim=mc%nDim
    do var=1,nvars
       do var2=1,nvars
          ngraphs=MC%config(iconfig_)%subconfig(var,var2)%graph%ngraphs
          
          ! Stencil locations are flipped and rotated - but the indices are unchanged    
          ipos(var,var2,1:ngraphs,1:MC%nDim)=MC%config(iconfig_)%subconfig(var,var2)%graph%ipos(:,1:MC%nDim)           
          ipart(var,var2,1:ngraphs)=MC%config(iconfig_)%subconfig(var,var2)%graph%ipart
          nstencils=MC%stencil(var,var2)%nstencils

          ! Now we need to filter out any graph entries that might be in a physical domain boundary 
          nexclude=0
          linclude=.true.
          lboundary=.false.
          ! Apply boundary conditions in the standard orientation    
          
          do dim=1,nDim
             do edge=1,2
                if (lExternal(dim,edge)) then
                   if (MC%config(iconfig_)%subconfig(var,var2)%boundaryMap(dim)%npairs > 0) then
                      linclude(MC%config(iconfig_)%subconfig(var,var2)%boundaryMap(dim)%exterior)=.false.                 
                      lboundary=.true.
                   end if
                end if
             end do
          end do          
    
          if (lboundary) then !repack to remove extras
             nkeep=count(linclude(nstencils+1:nstencils+ngraphs))
             if (nkeep > 0) then 
                do dim=1,MC%nDim
                   ipos(var,var2,1:nkeep,dim)=pack(ipos(var,var2,1:ngraphs,dim),linclude(nstencils+1:nstencils+ngraphs))
                end do
                ipart(var,var2,1:nkeep)=pack(ipart(var,var2,1:ngraphs), linclude(nstencils+1:nstencils+ngraphs))
                ngraphs=nkeep
             end  if
          end if    

          do i=1,MC%nDim
             if (ioff(i) == 1) then
                where(ipart(var,var2,1:ngraphs)==1)
                   ipos(var,var2,1:ngraphs,i)=1-ipos(var,var2,1:ngraphs,i)
                elsewhere
                   ipos(var,var2,1:ngraphs,i)=0-ipos(var,var2,1:ngraphs,i)
                end where
             end if
          end do
          ngraph(var,var2)=ngraphs

       end do
    end do



  end subroutine getGraphEntries



  !> This subroutine gets the matrix values given the array of neighbor levels, 
  !! the offset within the parent zone, a list of A factors and B factors and 
  !! an array of boundary conditions
  !! 
  !! If we take the volume integral of A_ijk d/dx_i = (eta B_ijkl} d/dx_j v_k we get
  !! Sum A_ijk B_i d/dx_j v_k
  !! If iconfig and dimorder are provided, a call to getSetup can be skipped
  !! The weights array is ordered with all of the stencil entries connecting to each var - followed by the graph entries for each var

#ifdef GRID_GEOM_CYLINDRICAL
  subroutine getMatrixValues(nlvls, ioff, MC, problem, bctypes, bcvalues, del, weights, rhs, ngraphs,  BWeights, &
       EWeights, FWeights, Gweights, Vweights, BEdgeWeights, VEdgeWeights, valuesGC)
#else
  subroutine getMatrixValues(nlvls, ioff, MC, problem, bctypes, bcvalues, del,&
                             weights, rhs, ngraphs,  BWeights, BEdgeWeights, valuesGC)
#endif



    use Grid_parabolicProblem, ONLY: parabolicProblemParms
    integer, dimension(:,:,:), intent(in) :: nlvls
    integer, dimension(:), intent(in) :: ioff
    type(MatrixCoeffs), intent(IN) :: MC
    type(parabolicProblemParms), intent(in) :: problem
    integer, dimension(:, :,:), intent(in) :: bctypes !Boundary conditions to apply (ndim,nvar,2)
    real, dimension(:,:,:), intent(in) :: bcvalues
    real, dimension(:,:,:), intent(in) :: valuesGC
    real, dimension(:), intent(in) :: del !Dx in each dimension
    real, dimension(:,:,:), intent(out) :: weights ! Weights to use for each variable component
    real, dimension(:), intent(out) :: rhs
    integer, dimension(:,:), intent(out) :: ngraphs
    real, dimension(:,:,:,:), intent(in) :: Bweights     !subface, icoeff, edge, dim
    real, dimension(:,:,:,:,:,:), optional, intent(in) :: BEdgeweights !subface, icoeff, edge, dim, edge2, dim2
#ifdef GRID_GEOM_CYLINDRICAL
    real, dimension(:,:,:,:), intent(in) :: Eweights !subface, icoeff, dim, edge
    real, dimension(:,:,:,:), intent(in) :: Vweights !subface, icoeff, dim, edge
    real, dimension(:),       intent(in) :: FWeights !icoeff
    real, dimension(:),       intent(in) :: GWeights !icoeff
    real, dimension(:,:,:,:,:,:), optional, intent(in) :: VEdgeweights !subface, icoeff, edge, dim, edge2, dim2
#endif

    real, dimension(size(weights,1), size(Weights,2),size(weights,3)) :: weights_



    real, dimension(size(valuesGC,1)) :: ghostValues
    integer, dimension(mc%maxStencils) :: stencilmap
    integer :: dim, iedge, redge, dim2, i, ri, var, var2, dim3, edge2, redge2
    integer, dimension(MC%nDim,2) :: edgeorders
    integer, dimension(MC%nDim,2,2**(MC%nDim-1)) :: faceorders
    integer, dimension(3) :: iq
    integer, dimension(2,2) :: faceorders2D
    integer, dimension(3,2) :: flevel
    integer :: nvar
    integer, dimension(3**MC%nDim) :: iStencil1D
    integer, dimension(:,:,:), pointer :: iStencilND
    integer :: nstencils
    integer :: nneighbor
    logical, dimension(size(weights,1), size(weights,2),size(Weights,3)) :: isactual
    integer :: ngraphs_actual, nneighbor_actual, nDim, ngraph
    integer, dimension(3,2) :: mb
    integer :: kdim, rkdim, iedge2, rj, j
    integer :: iconfig


    nvar=MC%nvars
    nDim=MC%nDIM

    isactual=.true.

    ! Check that this is right and get the dimorder to switch between the actual and the standard orientation
    call getSetup(MC, nlvls, ioff, iconfig)

    if (iconfig == 0) then
       write(*,*) 'Error finding config for '
       write(*,*) 'nlvls = ', nlvls
       write(*,*) 'ioff = ', ioff
       call Driver_abortFlash('Unable to find a matching config')
    end if

    do i=1,MC%nDim
       ! This needs to be reworked for AMR
       if (ioff(i)==1) then
          edgeorders(i,:)=(/2,1/) !Mapping between actual edge and standard edge is swapped
       else
          edgeorders(i,:)=(/1,2/)
       end if
    end do


    iq=1
    iq(1:MC%nDim)=2
    do dim=1,MC%nDim
       do iedge=1,2
          iq(dim)=2+(-1)**iedge
          flevel(dim,iedge)=nlvls(iq(1),iq(2),iq(3))
          if (nlvls(iq(1),iq(2),iq(3)) < 1 .or. MC%nDim == 1) then !Only a single face at the boundary
             faceorders(dim,iedge,1)=1
          else
             select case(MC%nDim)
             case(2) !There are two 'faces' that may need to be swapped depending on whether transverse direction is flipped
                dim2=mod(dim,MC%nDim)+1
                if (ioff(dim2) == 1) then
                   faceorders(dim,iedge,1:2)=(/2,1/)
                else
                   faceorders(dim,iedge,1:2)=(/1,2/)
                end if
             case(3)
                faceorders2D=reshape((/1,2,3,4/),(/2,2/))
                dim2=mod(dim,MC%nDim)+1
                dim3=mod(dim+1,MC%nDim)+1                
                faceorders2D=flip(faceorders2D, ioff((/dim2,dim3/)))
                faceorders(dim,iedge,:)=reshape(faceorders2D,(/2**(MC%nDim-1)/))
             end select
          end if
       end do
       iq(dim)=2
    end do



    mb=0
    mb(1:nDim,1)=-1
    mb(1:nDim,2)=+1
    allocate(iStencilND(mb(1,1):mb(1,2), mb(2,1):mb(2,2), mb(3,1):mb(3,2)))

    ! Now we can calculate the weights in the standard orientation
    weights_=0
    rhs=0
    associate(config=>mc%config(iconfig))

      do var=1,nVar
         do var2=1,nvar
            associate(subconfig=>config%subconfig(var,var2))

              ! We have to update the stencil mapping for the current ioff
              ! Graph entries have already been moved
              do dim=1,MC%nDim !Loop over actual dimensions in our problem
                 do iedge=1,2 !Loop over actual edges
                    redge=edgeorders(dim,iedge) !Get corresponding virtual edge - order will be flipped if corresponding real dimension is flipped
                    associate(face=>subconfig%face(dim,redge))
                      
                      do i=1,face%nsubfaces !Loop over virtual subfaces (actual and virtual should agree on this number)
                         ! B terms (edge centered derivatives included in the flux terms)
                         ri = faceorders(dim,iedge,i) !Need to map from actual subface to virtual subface             
                         associate(subface=>face%subface(ri))
                           
                           do dim2=1,MC%nDim !direction of actual cross derivatives
                              
                              if (problem%FactorB(var,var2,dim,dim2) /= 0.0) then ! This is to save time
                                 if (dim /= dim2 .and. MC%useEdgeCenteredCrossDerivs) then
                                    rkdim=modulo(dim2-dim,nDim)
                                    
                                    do iedge2=1,2
                                       redge2=edgeorders(dim2,iedge2)
                                       associate(edge=>subface%edge(rkdim,redge2))
                                         do j=1,edge%nsubedges
                                            if (nDim == 3) then
                                               dim3=6-dim-dim2
                                               rj=j !subeedgeorders(dim3,j)
                                            else
                                               rj=j
                                            end if
                                            associate(weightset=>edge%subedge(rj)%weightset)
                                              weights_(weightset%indices,var2,var)=weights_(weightset%indices,var2,var)+ &
                                                   BEdgeWeights(j,MC%iFactorB(var,var2,dim,dim2),iedge,dim,iedge2,dim2)*&
                                                   problem%FactorB(var,var2,dim,dim2) * &
                                                   (-1)**ioff(dim2)/del(dim2)* & !because my virtual grid is flipped in dim2 so my derivatives are the wrong way
                                                   (-1)**iedge*weightset%weights !Because of the volume integral                                                                            

                                            end associate
                                         end do
                                       end associate
                                    end do
                                 else
                                    associate(weightset=>subface%weightset(dim2))
                                      weights_(weightset%indices,var2,var)=weights_(weightset%indices,var2,var)+ &
                                           BWeights(i,MC%iFactorB(var,var2,dim,dim2),iedge,dim)*problem%FactorB(var,var2,dim,dim2)&
                                           *(-1)**ioff(dim2)/del(dim2)* & !because my virtual grid is flipped in dim2 so my derivatives are the wrong way
                                           (-1)**iedge*weightset%weights !Because of the volume integral                              
                                    end associate
                                 end if
                              end if


#ifdef GRID_GEOM_CYLINDRICAL                                                   
                              if (problem%FactorV(var,var2,dim,dim2) /= 0.0) then ! This is to save time
                                 if (dim /= dim2 .and. MC%useEdgeCenteredCrossDerivs) then
                                    rkdim=modulo(dim2-dim,nDim)
                                    
                                    do iedge2=1,2
                                       redge2=edgeorders(dim2,iedge2)
                                       associate(edge=>subface%edge(rkdim,redge2))
                                         do j=1,edge%nsubedges
                                            if (nDim == 3) then
                                               dim3=6-dim-dim2
                                               rj=j !subeedgeorders(dim3,j)
                                            else
                                               rj=j
                                            end if
                                            associate(weightset=>edge%subedge(rj)%weightset)
                                              weights_(weightset%indices,var2,var)=weights_(weightset%indices,var2,var)+ &
                                                   VEdgeWeights(j,MC%iFactorV(var,var2,dim,dim2),iedge,dim,iedge2,dim2)*&
                                                   problem%FactorV(var,var2,dim,dim2) * &
                                                   (-1)**ioff(dim2)/del(dim2)* & !because my virtual grid is flipped in dim2 so my derivatives are the wrong way
                                                   (-1)**iedge*weightset%weights !Because of the volume integral                              
                                            end associate
                                         end do
                                       end associate
                                    end do
                                 else
                                    associate(weightset=>subface%weightset(dim2))
                                      weights_(weightset%indices,var2,var)=weights_(weightset%indices,var2,var)+ &
                                           VWeights(i,MC%iFactorV(var,var2,dim,dim2),iedge,dim)*problem%FactorV(var,var2,dim,dim2)*&
                                           (-1)**ioff(dim2)/del(dim2)* & !because my virtual grid is flipped in dim2 so my derivatives are the wrong way
                                           (-1)**iedge*weightset%weights !Because of the volume integral                              
                                    end associate
                                 end if
                              end if
#endif
                           end do

#ifdef GRID_GEOM_CYLINDRICAL
                           ! E terms (edge centered values included in flux terms)
                           if (problem%FactorE(var,var2,dim) /= 0.0) then
                              associate(weightset=>subface%weightset(0))
                                weights_(weightset%indices,var2,var) = weights_(weightset%indices,var2,var) + &
                                     EWeights(i,MC%iFactorE(var,var2,dim),iedge,dim)*problem%FactorE(var,var2,dim)*&
                                     (-1d0)**iedge*weightset%weights !Because of the volume integral
                              end associate
                           end if
#endif
                         end associate
                      end do
                    end associate

#ifdef GRID_GEOM_CYLINDRICAL
                    ! F terms (zone centered derivatives - instead of face centered)
                    if (problem%FactorF(var,var2,dim) /= 0.0) then
                       associate(weightset=>subconfig%center(dim))
                         weights_(weightset%indices, var2, var) = weights_(weightset%indices, var2, var) + &
                              FWeights(MC%iFactorF(var,var2,dim))*problem%FactorF(var,var2,dim)*& 
                              (-1)**ioff(dim)/del(dim) * weightset%weights !Our virtual grid is flipped in the dim direction so derivatives have wrong sign
                       end associate
                    end if
#endif
                 end do
                 
              end do

#ifdef GRID_GEOM_CYLINDRICAL
              ! G terms (zone centered values)
              if (problem%FactorG(var,var2) /= 0.0) then
                 associate(weightset=>subconfig%center(0))
                   weights_(weightset%indices, var2, var)= weights_(weightset%indices, var2, var)+ &
                        GWeights(MC%iFactorG(var,var2))*problem%FactorG(var,var2)*weightset%weights !< This seems a little silly since the weights for the center zone value will be trivial
                 end associate
              end if
#endif                 

              ! Apply boundary conditions in the standard orientation
              ! have BC values in the actual orientation, need to shuffle it into the standard
              if (any(bcTypes < 0)) then
                 nstencils=MC%stencil(var,var2)%nStencils
                 iStencilND=MC%stencil(var,var2)%iStencilND !First make a copy of the iStencilND in the actual orientation

                 iStencilND=flip(iStencilND, ioff)  !Now we have the iStencilND in the standard orientation
                 iStencil1D=reshape(iStencilND,shape(iStencil1D)) !Now we can flatten it


                 stencilmap(1:nstencils)=pack(iStencil1D,iStencil1D /= 0) !and filter it
                 stencilmap(1:nstencils)=stencilmap(MC%stencil(var,var2)%iStencilMask) !And extract the corresponding entries in the actual orientation


                 ! weights(1:nstencils,var2,var)=weights_(stencilmap(1:nstencils),var2,var) !Stencil part
                 ghostValues(stencilmap(1:nstencils)) = valuesGC(1:nstencils,var2,var)
              endif
              do dim=1,MC%nDim
                 associate(boundarymap=>subconfig%boundaryMap(dim))
                   
                   do iedge=1,2
                      redge=edgeorders(dim,iedge) !Get corresponding virtual edge - order will be flipped if corresponding real dimension is flipped
                      
                      ! Check boundary condition for var2 at this dim, edge and adjust weights and rhs for all variables that couple to var2 accordingly
                      select case(bctypes(dim,var2,iedge))
                         
                      case(GRID_PDE_BND_DIRICHLET) 
                         !x_{n+1}=2*a - x_{n} => x_{n+1/2}= .5*(x_n + x_{n+1}} = a
                         
                         weights_(boundaryMap%interior,var2,var) =&
                               weights_(boundaryMap%interior,var2,var) - weights_(boundaryMap%exterior,var2,var)                     
                         rhs(var)=rhs(var)+2*sum(weights_(boundaryMap%exterior,var2,var))*bcvalues(dim, var2, iedge)
                         
                         !Zero out the matrix terms for the ghost zones
                         weights_(boundaryMap%exterior,var2,var)=0     
                         isactual(boundaryMap%exterior,var2,var)=.false.

                      case(GRID_PDE_BND_DIRICHLET_GHOST)
                         !x_{n+1}=a
                         weights_(boundaryMap%interior,var2,var) = weights_(boundaryMap%interior,var2,var) &
                                                                 - weights_(boundaryMap%exterior,var2,var)                     
                         rhs(var)=rhs(var) + dot_product(weights_(boundaryMap%exterior,var2,var), &
                                                                  ghostValues(boundaryMap%exterior))
                         !Zero out the matrix terms for the ghost zones
                         weights_(boundaryMap%exterior,var2,var)=0     
                         isactual(boundaryMap%exterior,var2,var)=.false.

                      case(GRID_PDE_BND_NEUMANN_GHOST)
                         !x_{n+1} = x_{n} + a dx
                         ! Shift weights that couple var1 to var2 in the ghost zones - to the var2 internal and then add the gradient * offset to the rhs
                         
                         weights_(boundaryMap%interior,var2,var) =&
                               weights_(boundaryMap%interior,var2,var) + weights_(boundaryMap%exterior,var2,var)
                         
                         !gradient of var2 at face corresponding to dim, edge is in ghostValues(iStencil,var2)
                         !Distance between grid points (on level 0) is given by dx*(-1)**iedge
                         !And the ipart array can be used to determine the distance between internal/external zones at boundary (.5)**ipart
                         
                         ! Need to get the distance from the boundary to determine the ghost value given the slope
                         ! We have the part number for non-stencil pieces only..  This is commented out which assumes only zero slope BC's
                         
                         rhs(var)=rhs(var)+dot_product(weights_(boundaryMap%exterior,var2,var)*(.5d0)**boundaryMap%parts , &
                                                       ghostValues(boundaryMap%exterior)*(-1)**iedge*del(dim))
                         
                         !Zero out the matrix terms for the ghost zones
                         weights_(boundaryMap%exterior,var2,var)=0                              
                         isactual(boundaryMap%exterior,var2,var)=.false.
                         
                      case(GRID_PDE_BND_NEUMANN) 
                         !x_{n+1} = x_{n} + a dx
                         ! Shift weights that couple var1 to var2 in the ghost zones - to the var2 internal and then add the gradient * offset to the rhs
                         
                         weights_(boundaryMap%interior,var2,var) =&
                               weights_(boundaryMap%interior,var2,var) + weights_(boundaryMap%exterior,var2,var)
                         
                         !gradient of var2 at face corresponding to dim, edge is in bcvalues(dim,var2,iedge)
                         !Distance between grid points (on level 0) is given by dx*(-1)**iedge
                         !And the ipart array can be used to determine the distance between internal/external zones at boundary (.5)**ipart
                         
                         ! Need to get the distance from the boundary to determine the ghost value given the slope
                         ! We have the part number for non-stencil pieces only..  This is commented out which assumes only zero slope BC's
                         
                         rhs(var)=rhs(var)+sum(weights_(boundaryMap%exterior,var2,var)*(.5d0)**boundaryMap%parts) * &
                              bcvalues(dim, var2, iedge)*(-1)**iedge*del(dim)
                         
                         !Zero out the matrix terms for the ghost zones
                         weights_(boundaryMap%exterior,var2,var)=0                              
                         isactual(boundaryMap%exterior,var2,var)=.false.
                      case(GRID_PDE_BND_INTERNAL) !Zero valued internal boundary
                         weights_(boundaryMap%interior,var2,var) =&
                               weights_(boundaryMap%interior,var2,var) - weights_(boundaryMap%exterior,var2,var) 
                         weights_(boundaryMap%exterior,var2,var)=0                              
                         ! We don't want to set isactual here since these internal boundary zones are still part of the AMR mesh
                         ! Also, it would normally be only set for stencil entries - and isactual is ignored for stencil entries anyways
                      end select
                   end do
                 end associate
              end do
            end associate
         end do
      end do

      ! Now do the stencil reshuffling from the standard orientation to the actual orientation
      ! Put the stencil entries for all of the vars first - then the graph entries
      do var=1,nVar
         do var2=1,nVar
            
            nstencils=MC%stencil(var,var2)%nStencils
            ngraph=MC%config(iconfig)%subconfig(var,var2)%graph%ngraphs 
            ngraphs_actual=count(isactual(nstencils+1:nstencils+ngraph,var2,var)) !Update number of actual graph entries (not counting ghost graph entries)
            
            iStencilND=MC%stencil(var,var2)%iStencilND !First make a copy of the iStencilND in the actual orientation
            
            iStencilND=flip(iStencilND, ioff)  !Now we have the iStencilND in the standard orientation
            iStencil1D=reshape(iStencilND,shape(iStencil1D)) !Now we can flatten it            
            
            stencilmap(1:nstencils)=pack(iStencil1D,iStencil1D /= 0) !and filter it
            stencilmap(1:nstencils)=stencilmap(MC%stencil(var,var2)%iStencilMask) !And extract the corresponding entries in the actual orientation
                       
            weights(1:nstencils,var2,var)=weights_(stencilmap(1:nstencils),var2,var) !Stencil part
            
            !Now we need to filter out any ghost graph entries since those were never created.  
            !Hypre will automatically ignore ghost stencil entries
            weights(nstencils+1:nstencils+ngraphs_actual,var2,var) = &
                 pack(weights_(nstencils+1:nstencils+ngraph,var2,var),isactual(nstencils+1:nstencils+ngraph,var2,var)) !Graph part
            
            ngraphs(var,var2)=ngraphs_actual !This is passed back out
         end do
      end do
    end associate
   
    deallocate(iStencilND) !First allocate and make a copy of the iStencilND in the actual orientation           
  end subroutine getMatrixValues




  !> Determine the correct dimension ordering to use so that the signature will match those generated for the unique configs
  !! In 2D, the signature s has the values at the lower x and y faces - as well as the lower xy corner.
  !! We only need to consider whether to swap x and y - if y < x.
  function sortorder2D(s) result(sortorder)
    integer, dimension(3), intent(in) :: s
    integer, dimension(2) :: sortorder  
    if (s(2) < s(1)) then
       sortorder=(/2,1/)
    else
       sortorder=(/1,2/)
    end if
  end function sortorder2D



  !> Determines the correct dimension ordering to use so that the signature will match those generated for the unique configs
  !! in 3D the signature 's' has the values at the lower x, y, and z faces - as well as the lower xy edge, yz edge, and zx edge.  
  !! If we consider the neighbor level mask to have values x, y, z, xy, yz, zx (at those locations respectively),
  !! Each of those can take on values -1, 0, or 1
  !! We need to find the unique ordering such that x <= y <= z
  !! and if possible to reorder xy, yz, and zx without changing the x y z ordering - such that xy <= yz <= zx, then do so
  !! And if x == y == z, then 
  !! There are 6 possible orderings of the edge neighbor levels
  !! xy <= yz <= zx (/1,2,3/)                 I
  !! xy <= zx <= yz (/2,1,3/) !swap y and x   II
  !! yz <= xy <= zx (/3,2,1/) !swap x and z   III
  !! yz <= zx <= xy (/2,3,1/) !x->y->z        IV
  !! zx <= xy <= yz (/3,2,1/) !x->z->y        V
  !! zx <= yz <= xy (/1,3,2/) !swap y and z   VI
  !! And if two of them are the same - then we could swap them (and position the third appropriately)
  !! There are now 12 possible cases
  !! x == y < z, then if yz <= zx (/1,2,3/) 
  !! x == y < z, then if yz >  zx (/2,1,3/) -> y x z yx xz zy
  !! z < x == y, then if yz <= zx (/3,2,1/) -> z y x zy yx xz
  !! z < x == y, then if yz >  zx (/3,1,2/) -> z x y zx xy yz
  !!
  !! y == z < x, then if zx <= xy (/2,3,1/) -> y z x yz zx xy
  !! y == z < x, then if zx >  xy (/3,2,1/) -> z y x zy yx xz
  !! x < y == z, then if zx <= xy (/1,3,2/) -> x z y xz zy yx
  !! x < y == z, then if zx >  xy (/1,2,3/) -> x y z xy yz zx
  !!
  !! x == z < y, then if xy <= yz (/3,1,2/) -> z x y zx xy yz
  !! x == z < y, then if xy >  yz (/1,3,2/) -> x z y xz zy yx
  !! y < x == z, then if xy <= yz (/2,1,3/) -> y x z yx xz zy
  !! y < x == z, then if xy >  yz (/2,3,1/) -> y x z yx xz zy

  function sortorder3D(s) result(sortorder)
    integer, dimension(6), intent(in) :: s !The signature array containing (x y z xy yz zx)
    integer, dimension(3) :: sortorder !The dimension ordering that will shuffle the signature to match those of the configs

    if (s(1) == s(2) .and. s(2) == s(3)) then !all the same                
       if (s(4) <= s(5)) then
          if (s(5) <= s(6)) then     ! case I
             sortorder=(/1,2,3/)            
          elseif (s(4) <= s(6)) then ! case II 
             sortorder=(/2,1,3/)
          else                       ! case V
             sortorder=(/3,1,2/)    
          end if
       else !s(5) < s(4)
          if (s(4) <= s(6)) then     ! case III 
             sortorder=(/3,2,1/)
          elseif (s(5) <= s(6)) then ! case IV
             sortorder=(/2,3,1/)    
          else                       ! case VI
             sortorder=(/1,3,2/)
          end if
       end if
    elseif (s(1) == s(2)) then ! determine whether 3 is first or last - and whether to swap 1 and 2
       if (s(3) > s(1)) then  ! 3 is last
          if (s(5) <= s(6)) then  
             sortorder=(/1,2,3/) 
          else
             sortorder=(/2,1,3/)
          end if
       else                   ! 3 is first
          if (s(5) <= s(6)) then                
             sortorder=(/3,2,1/) 
          else
             sortorder=(/3,1,2/)
          end if
       end if
    elseif (s(2) == s(3)) then ! determine whether 1 is first or last and whether to swap 2 and 3
       if (s(1) > s(2)) then  ! 1 is last
          if (s(6) <= s(4)) then
             sortorder=(/2,3,1/)
          else
             sortorder=(/3,2,1/)
          end if
       else                   ! 1 is first
          if (s(6) <= s(4)) then
             sortorder=(/1,3,2/)
          else
             sortorder=(/1,2,3/)
          end if
       end if
    elseif (s(1) == s(3)) then ! determine whether 2 is first or last and whether to swap 1 and 3
       if (s(1) < s(2)) then  ! 2 is last
          if (s(4) <= s(5)) then
             sortorder=(/3,1,2/)
          else
             sortorder=(/1,3,2/)
          end if
       else                   ! 2 is first
          if (s(4) <= s(5)) then
             sortorder=(/2,1,3/)
          else
             sortorder=(/2,3,1/)
          end if
       end if
    elseif ((s(1) < s(2)) .and. (s(2) < s(3))) then
       sortorder=(/1,2,3/)
    elseif((s(1) < s(3)) .and. (s(3) < s(2))) then
       sortorder=(/1,3,2/)
    elseif((s(2) < s(1)) .and. (s(1) < s(3))) then
       sortorder=(/2,1,3/)
    elseif((s(2) < s(3)) .and. (s(3) < s(1))) then
       sortorder=(/2,3,1/)
    elseif((s(3) < s(1)) .and. (s(1) < s(2))) then
       sortorder=(/3,1,2/)
    else
       sortorder=(/3,2,1/)
    end if

  end function sortorder3D


  ! This flips a 1D array x using the integer mask iflip
  function flip1D(x, iflip) result(flip)
    integer, intent(in), dimension(:) :: iflip ! Array of flip masks.  A value of 1 will cause the array to be flipped in the corresponding dimension
    integer, intent(in), dimension(:) :: x   ! Array to flip
    integer, dimension(size(x,1)) :: flip
    integer :: i 
    flip = x  
    if (iflip(i) == 1) then
       flip=flip((/(i,i=size(flip,1),1,-1)/))
    end if
  end function flip1D


  ! This flips a 2D array x using the integer mask iflip
  function flip2D(x, iflip) result(flip)
    integer, intent(in), dimension(:) :: iflip ! Array of flip masks.  A value of 1 will cause the array to be flipped in the corresponding dimension
    integer, intent(in), dimension(:,:) :: x   ! Array to flip
    integer, dimension(size(x,1), size(x,2)) :: flip
    integer :: i 
    flip = x  
    do i=1,2
       if (iflip(i) == 1) then
          select case(i)
          case(1)
             flip=flip((/(i,i=size(flip,1),1,-1)/),:)
          case(2)
             flip=flip(:,(/(i,i=size(flip,2),1,-1)/))           
          end select
       end if
    end do
  end function flip2D

  ! This flips a 3D array x using the integer mask iflip
  function flip3D(x, iflip) result(flip) 
    integer, intent(in), dimension(:) :: iflip  ! Array of flip masks.  A value of 1 will cause the array to be flipped in the corresponding dimension
    integer, intent(in), dimension(:,:,:) :: x  ! Array to flip
    integer, dimension(size(x,1), size(x,2), size(x,3)) :: flip
    integer :: i 
    flip = x  
    do i=1,size(iflip,1)
       if (iflip(i) == 1) then
          select case(i)
          case(1)
             flip=flip((/(i,i=size(flip,1),1,-1)/),:,:)
          case(2)
             flip=flip(:,(/(i,i=size(flip,2),1,-1)/),:)
          case(3)
             flip=flip(:,:,(/(i,i=size(flip,3),1,-1)/))
          end select
       end if
    end do
  end function flip3D


  !> Routine to test all possible configs and dim orders and ioffsets
  subroutine testall
    type(MatrixCoeffs) :: MC
    integer, parameter :: nvar=1
    integer :: i,j
    integer :: dim, edge, dim2, var
    integer, dimension(3) :: dimorder, ioff, dimorder2
    integer :: iconfig
    integer, dimension(:,:,:,:), allocatable :: ipos
    integer, dimension(:,:,:), allocatable :: ipart
    integer, dimension(:,:), allocatable :: ngraph
    real, dimension(:,:,:), allocatable :: weights
    real, dimension(:,:,:,:), allocatable ::  FactorB
    real, dimension(:,:,:), allocatable ::  FactorE, FactorF
    integer, dimension(:,:,:), allocatable ::  iFactorE, iFactorF
    integer, dimension(:,:), allocatable ::  iFactorC
    real, dimension(:,:), allocatable :: FactorG
    integer, dimension(:,:), allocatable :: iFactorG
    real, dimension(:,:,:,:), allocatable :: BWeights, Eweights
    real, dimension(:), allocatable :: FWeights, GWeights
    integer, dimension(:,:,:,:), allocatable :: iFactorB
    integer, dimension(:,:,:), allocatable :: iboundary
    real, dimension(:,:,:), allocatable :: bcvalues
    integer, dimension(:,:), allocatable :: nf
    real, dimension(:,:), allocatable :: x
    real, dimension(nvar) :: rhs
    integer :: nneighbor
    real, dimension(:), allocatable :: xface
    real, dimension(:), allocatable :: derivatives, targets
    real, dimension(2) :: maxerrors
    integer :: idimorder, iioff, ndimorder, nioff
    integer :: nerrors, nneighbors
    integer, dimension(:,:,:), allocatable :: nlvls
    integer :: nDim
    integer :: type
    logical, dimension(3,2) :: lExternal=.false.
    integer, dimension(3) :: GridTypes=CENTER
    do nDim=1,3
       MC%nDim=ndim
       do type=1,2 !Laplacian and Cross Derivatives          
          allocate(ipos(nvar,nvar,MC%maxNeighbors, nDim))
          allocate(ipart(nvar,nvar,MC%maxNeighbors))
          allocate(weights((MC%maxNeighbors), nvar,nvar))
          allocate(FactorB(nVar,nVar,nDim,nDim))
          allocate(iFactorB(nVar,nVar,nDim,nDim))
          allocate(iFactorC(nVar, nVar))
          allocate(FactorE(nVar, nVar, nDim))
          allocate(iFactorE(nVar,nVar,nDim))
          allocate(FactorF(nVar,nVar,nDim))
          allocate(iFactorF(nVar,nVar,nDim))
          allocate(FactorG(nVar,nVar))
          allocate(iFactorG(nVar,nVar))
          allocate(ngraph(nvar,nvar))

          allocate(FWeights(1))
          allocate(Gweights(1))

          
!          call initMatrixCoeffs(MC, iFactorB, iFactorC, iFactorE, iFactorF, iFactorG, GridTypes)


          allocate(BWeights(2**(nDim-1),1,2,nDim))
          allocate(EWeights(2**(nDim-1),1,2,nDim))
          allocate(iboundary(nDim, nvar,2))
          allocate(bcvalues(nDim, nvar,2))
          allocate(nf(nDim,2))
          allocate(x(MC%maxNeighbors, nDim))
          allocate(xface(nDim))
          if (nDim == 1) then
             allocate(derivatives(3), targets(3))
             allocate(nlvls(3,1,1))
          elseif (nDim == 2) then
             allocate(derivatives(6), targets(6))
             allocate(nlvls(3,3,1))
          else
             allocate(derivatives(10), targets(10))
             allocate(nlvls(3,3,3))
          end if

          iboundary=0
          FactorE=0
          EWeights=0
          FactorF=0
          FactorG=0


          maxerrors=0

          if (nDim == 1) then
             ndimorder=1
             nioff=2
          elseif (nDim == 2) then 
             ndimorder=2
             nioff=4
          else
             ndimorder=6
             nioff=8
          end if


          do j=1,MC%nconfigs
             nneighbors=0
             nerrors=0
             do idimorder=1,ndimorder

                select case (idimorder)
                case(1)
                   dimorder=(/1,2,3/)
                case(2)
                   dimorder=(/2,1,3/)
                case(3)
                   dimorder=(/1,3,2/)
                case(4)
                   dimorder=(/2,3,1/)
                case(5)
                   dimorder=(/3,1,2/)
                case(6)
                   dimorder=(/3,2,1/)
                end select

                do iioff=1,nioff
                   select case(iioff)
                   case(1)
                      ioff=(/0,0,0/)
                   case(2)
                      ioff=(/1,0,0/)
                   case(3)
                      ioff=(/0,1,0/)
                   case(4)
                      ioff=(/1,1,0/)
                   case(5)
                      ioff=(/0,0,1/)
                   case(6)
                      ioff=(/1,0,1/)
                   case(7)
                      ioff=(/0,1,1/)
                   case(8)
                      ioff=(/1,1,1/)
                   end select


                   call genNeighborLevels(MC%signature(j,:),nlvls, nDim)
                   nlvls=reshape(nlvls, shape(nlvls),(/0/), (/dimorder/))
                   nlvls=flip(nlvls, ioff)

                   call getSetup(MC,nlvls, ioff, iconfig) !, dimorder2)
                   if (iconfig /= j)  then
                      write(*,'(A,20I4)') 'unable to find config for ', j, idimorder, iioff, iconfig, MC%signature(j,:)
                      cycle
                   end if

                   
                   ! This ensures that nlvls is consistent with ioff
                   call getGraphEntries(MC,nlvls, ioff(1:nDim), ngraph, ipos, ipart, lExternal)
                   call getFaceB(nDim,nlvls, nf, BWeights(:,1,:,:))

                   x(1:MC%stencil(1,1)%nStencils,:)=MC%stencil(1,1)%offsets

                   do i=1,ngraph(1,1)
                      select case (ipart(1,1,i))
                      case(1)
                         x(MC%stencil(1,1)%nStencils+i,:)=(ipos(1,1,i,:)+.5)*.5-.5
                      case(0)
                         x(MC%stencil(1,1)%nStencils+i,:)=ipos(1,1,i,:)
                      case(-1)
                         x(MC%stencil(1,1)%nStencils+i,:)=(ipos(1,1,i,:)+.5 - ioff(1:nDim) / 2.0)*2.0 - .5
                      end select
                   end do


                   nneighbor=ngraph(1,1)+MC%stencil(1,1)%nStencils

                   iFactorB=1
                   var=1             
                   ! Now loop over and check that weights are consistent with choice of derivative
                   do dim=1,nDim
                      do dim2=1,nDim
                         FactorB=0
                         FactorB(var,:,dim,dim2)=1
                         do edge=1,2
                            do i=1,nf(dim,edge)
                               BWeights=0
                               BWeights(i,:,edge,dim)=1

                               call getFacePos(nDim,nlvls, Dim, edge, i, xface)

                               ! TODO update interface here
                               ! call getMatrixValues(MC,nlvls, ioff, FactorB, iFactorB, BWeights, FactorE, iFactorE, Eweights,&
                               !                      FactorF, iFactorF, Fweights, FactorG, iFactorG, Gweights, iboundary, bcvalues,&
                               !                      (/(1.0,i=1,nDim)/), weights(:,:,:), rhs, ngraph)

                               call calculateDerivatives(nDim, x(1:nneighbor,:) - &
                                                               spread(xface,1,nneighbor), weights(1:nneighbor,1,1), derivatives)
                               targets=0.0
                               targets(dim2+1)=(-1.0)**edge
                               maxerrors=max(maxerrors,(/maxval(abs(derivatives(1:nDim+1)-targets(1:nDim+1))), &
                                             maxval(abs(derivatives(:)-targets(:)))/))
                               if (maxval(abs(derivatives(1:nDim+1)-targets(1:nDim+1))) > 1e-4) then
                                  nerrors=nerrors+1
                               end if
                               nneighbors=nneighbors+1

                            end do
                         end do
                      end do
                   end do
                end do
             end do
             if (nerrors > 0) then
                if (nDim == 1) then
                   write(*,'(A,I3,A,1I3,A,I3,A,3I3)') 'Config ', j, ' with signature ', MC%signature(j,:),&
                         ' had ', nerrors, ' errors', nDim, type, nneighbors
                elseif (nDim == 2) then
                   write(*,'(A,I3,A,3I3,A,I3,A,3I3)') 'Config ', j, ' with signature ', MC%signature(j,:),&
                         ' had ', nerrors, ' errors', nDim, type, nneighbors
                elseif (nDim == 3) then
                   write(*,'(A,I3,A,6I3,A,I3,A,3I3)') 'Config ', j, ' with signature ', MC%signature(j,:),&
                         ' had ', nerrors, ' errors', nDim, type, nneighbors
                end if
             end if
          end do
          deallocate(ipos, ipart, weights, FactorB, iFactorB, BWeights, iboundary, bcvalues, nf, x, xface, derivatives,&
                     targets, nlvls)
          call destroyMatrixCoeffs(MC)
       end do

    end do
  end subroutine testall

  !> Routine used by testall that calculates the actual derivatives approximated by the various weights
  subroutine calculateDerivatives(nDim, x, weights, output)
    integer, intent(in) :: nDim
    real, intent(in), dimension(:,:) :: x !positions to consider (nneighbors, ndim)
    real, intent(in), dimension(:) :: weights ! weights for each dimension
    real, intent(out), dimension(:) :: output
    real, dimension(:,:), allocatable :: M
    real, dimension(:), allocatable :: B

    B=0
    if (NDIM == 1) then
       allocate(M(3,size(x,1)))
       allocate(B(3))
       M(1,:)=1
       M(2,:)=x(:,1)
       M(3,:)=x(:,1)*x(:,1)/2
    elseif (nDim == 2) then
       allocate(M(6,size(x,1)))
       allocate(B(6))
       M(1,:)=1
       M(2,:)=x(:,1)
       M(3,:)=x(:,2)
       M(4,:)=x(:,1)*x(:,1)/2
       M(5,:)=x(:,2)*x(:,2)/2
       M(6,:)=x(:,1)*x(:,2)
    else
       allocate(M(10,size(x,1)))
       allocate(B(10))
       M(1,:)=1
       M(2,:)=x(:,1)
       M(3,:)=x(:,2)
       M(4,:)=x(:,3)
       M(5,:)=x(:,1)*x(:,1)/2
       M(6,:)=x(:,2)*x(:,2)/2
       M(7,:)=x(:,3)*x(:,3)/2
       M(8,:)=x(:,1)*x(:,2)
       M(9,:)=x(:,2)*x(:,3)
       M(10,:)=x(:,3)*x(:,1)
    end if
    output=matmul(M,weights)

  end subroutine calculateDerivatives


  !> Routine that calculates Bfact using just the area of each subface
  !! Used by testall
  subroutine getFaceB(nDim,nlvls, nf, Bfact)
    integer, intent(in), dimension(:,:,:) :: nlvls
    integer, intent(out), dimension(:,:) :: nf
    real, intent(out), dimension(:,:,:) :: Bfact
    integer, intent(in) :: nDim
    integer :: dim, edge
    integer, dimension(3) :: iq
    iq=1
    iq(1:nDim)=2
    do dim=1,nDim
       do edge=1,2
          iq(dim)=2+(-1)**edge
          select case (nlvls(iq(1),iq(2),iq(3)))
          case(-1:0)
             nf(dim,edge)=1
             Bfact(1,edge,dim)=1
          case(1)
             nf(dim,edge)=2**(nDim-1)
             Bfact(1:nf(dim,edge),edge,dim)=1.0/nf(dim,edge)
          end select
       end do
       iq(dim)=2
    end do

  end subroutine getFaceB


  !> Routine that calculates the centroid of each subface
  !! Also used by testall to verify that derivatives are being
  !! approximated correctly
  subroutine getFacePos(nDim,nlvls, dim, edge, n, xface)
    integer, intent(in) :: nDim
    integer, intent(in), dimension(:,:,:) :: nlvls
    integer, intent(in) :: dim
    integer, intent(in) :: edge
    integer, intent(in) :: n
    real, dimension(:), intent(out) :: xface
    integer :: dim2, dim3
    integer, dimension(3) :: iq
    iq=1
    iq(1:nDim)=2
    iq(dim)=2+(-1)**edge
    xface=0
    xface(dim)=(-1)**edge*.5
    select case (nlvls(iq(1),iq(2),iq(3)))
    case(1)
       select case (nDim)
       case(2)
          dim2=mod(dim,nDim)+1;
          xface(dim2) =(-1)**n*.25;
       case(3)
          dim2=mod(dim,nDim)+1;
          dim3=mod(dim+1,nDim)+1;
          if (n == 1 .or. n == 3) then
             xface(dim2) =-.25;
          else
             xface(dim2) =+.25;
          end if
          if (n == 1 .or. n == 2) then
             xface(dim3)=-.25;
          else
             xface(dim3)=+.25;
          end if
       end select

    end select

  end subroutine getFacePos





end module gr_uhypreParamesh





