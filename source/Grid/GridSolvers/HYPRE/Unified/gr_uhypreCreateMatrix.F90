!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_uhypreCreateMatrix
!!
!!  NAME 
!!
!!   gr_uhypreCreateMatrix
!!
!!  SYNOPSIS
!!
!!   call gr_uhypreCreateMatrix(integer(IN)           :: problem%iVar,
!!                             integer(IN)           :: problem%iFactorB,
!!                             integer(IN)           :: problem%iproblem%FactorA,
!!                             integer(IN)           :: problem%bcTypes(6),
!!                             real(IN)              :: problem%bcValues(2,6),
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
!!          B = MX, where M is a matrix whose product with problem%iVar produces RHS B.
!!
!!      A*(df/dt) + C*f = div(B*grad(f)) + D
!!      f -> Variable to be diffused.
!!      C,D are optional factors (not implemented here, the caller should add them later.)
!!
!!
!! ARGUMENTS
!! 
!!   problem%iVar         : Variable on which the diffusion operation is performed (e.g., TEMP_VAR)
!!   problem%iFactorB     : a factors in the equation with spatial variation.
!!   problem%iFactorA     : a factors in the equation with spatial variation.
!!   problem%bcTypes      : Boundary condition types.  Should be chosen from the constants
!!                  GRID_PDE_BND_* defined in Grid_interface.F90, or the special value VACUUM
!!                  defined in constants.h.
!!                  Presently OUTFLOW and VACUUM are supported, DIRICHLET less well tested.
!!   problem%bcValues     : Values of problem%iVar,problem%iFactorB (!DEV: ??) on boundary (currently used for DIRICHLET and GIVENGRAD BCs).                        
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
!!   The gr_uhypreData module variable gr_hypreMatA holds the
!!   handle for the HYPRE Solver object.
!!
!! NOTES
!!
!!   This routine does not actually 'create' the matrix object in the sense of HYPRE.
!!   It expects a matrix object already created and initialized; that is done,
!!   together with initialization of the grid object, in gr_uhypreSetupGrid.
!!
!!   Currently, gr_uhypreCreateMatrixFcB is called from Grid_advanceDiffusion with
!!   JacobiMatrix==.FALSE. only when the implicitness parameter theta passed to
!!   Grid_advanceDiffusion is 0. (KW 2012-12-05, corrected 2014-12-05)
!!
!! SEE ALSO
!!
!!  Grid_interface
!!***

!!REORDER(4): solnVec

! subroutine gr_uhypreCreateMatrix(problem%iVar, nTransportCoeffs, problem%FactorB, problem%iFactorB, problem%iFactorBMap, problem%FactorE, problem%bcTypes, problem%bcValues, dt, theta, &
!                                 blockCount, blockList, Solution)
subroutine gr_uhypreCreateMatrix(problem, dt, theta, blockCount, blockList, Solution)
#include "Flash.h" 

  use Grid_parabolicProblem, ONLY: parabolicProblemParms, ARITHMETIC_MEAN, HARMONIC_MEAN, avgCoeffs
  use gr_hypreLocalInterface, ONLY: gr_hypreApplyBcToFace
  use gr_uhypreData,     ONLY : HypreSolution
  use Diffuse_data, ONLY: diff_geometry
   
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
       Grid_getBlkIndexLimits, Grid_fillGuardCells, Grid_getBlkBC, Grid_getDeltas, &
       Grid_getBlkCornerID, Grid_getCellCoords, Grid_getFluxData, Grid_getBlkData, Grid_getDeltas, Grid_getBlkRefineLevel
  use Timers_interface, ONLY : Timers_start, Timers_stop 
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
       GRID_PDE_BND_NEUMANN,   &
       GRID_PDE_BND_DIRICHLET, &
       GRID_PDE_BND_INTERNAL

  use gr_uhypreParamesh
#ifdef FLASH_GRID_PARAMESH
  use physicaldata, ONLY: flux_x, flux_y, flux_z, &
       bedge_facex_z, bedge_facex_y, bedge_facey_x, bedge_facey_z, bedge_facez_x, bedge_facez_y
#endif
  implicit none

#include "constants.h"
#include "Flash_mpi.h"
#include "HYPREf.h"    

  !!-----------------------------------------------------------------------
  !!         ARGUMENTS
  !!-----------------------------------------------------------------------
  type(parabolicProblemParms), intent(IN) :: problem
  real,    intent(IN) :: dt
  real,    intent(IN) :: theta !multiplier for gradient terms
  integer, intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  type(HypreSolution), intent(in) :: Solution
  real, dimension(size(problem%FactorE, 1), size(problem%FactorE, 2), size(problem%FactorE, 3)) :: FactorE_r

  !!-----------------------------------------------------------------------
  !!         LOCAL VARIABLES.
  !!-----------------------------------------------------------------------  
  integer :: ierr, pos(NDIM)
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits 
  integer :: datasize(MDIM), datasizeGC(MDIM)
  integer ::  mypart,mylevel
  integer ::  var, var2
  integer :: blockID
  integer ::  nentries
  integer :: i, j, k, ii, lb, m, dim, edge
  integer, parameter :: fpv = 2**(NDIM-1) !Fluxes per transport coefficient
  integer, dimension(3) :: iq, ip, ir
  real, allocatable :: BoxVal(:,:)
  real, allocatable :: RHSVal(:,:)
  integer :: nvars
  integer, dimension(3,2) :: mb, mn, mz, mc, md, me
  integer, dimension(3) :: mx, mxz
  integer, dimension(3,3,3,3,2) :: mbz, mnz
  integer :: izone, jzone, kzone
  integer :: fromPart
  integer, dimension(NDIM) :: fromIndex, ioff, offset
  integer :: istride, jstride, kstride
  real, allocatable, dimension(:,:) :: weights
  real, allocatable, dimension(:,:,:,:) :: cellBweights
  real, allocatable, dimension(:,:,:,:,:,:) :: cellBEdgeweights
  real, allocatable, dimension(:,:,:,:) :: cellVweights
  real, allocatable, dimension(:,:,:,:,:,:) :: cellVEdgeweights
  real, allocatable, dimension(:,:,:,:) :: cellEWeights
  real, allocatable, dimension(:) :: cellFWeights
  real, allocatable, dimension(:) :: cellGWeights
  real, allocatable, dimension(:,:,:) :: values
  real, allocatable, dimension(:,:,:) :: valuesGC
  real, allocatable, dimension(:) :: rhsvalues
  integer :: maxNeighbors
  logical, dimension(3,2) :: lExternal
  integer, dimension(3,2-K2D:2+K2D,2-K3D:2+K3D) :: nlvls
  real, dimension(MDIM) :: del
  integer, dimension(solution%mc%nvars, solution%mc%nvars) :: ngraphs
  integer :: nvalues
  integer, parameter, dimension(3) :: iaxis=(/IAXIS, JAXIS, KAXIS/)
  integer, parameter, dimension(3) :: iface=(/ILO_FACE, JLO_FACE, KLO_FACE/) 
  integer, dimension(size(problem%bcTypes,1), size(problem%bcTypes,2), size(problem%bcTypes,3)) :: bctypes_zone, bctypes_zone_save
  real, dimension(size(problem%bcValues,1), size(problem%bcValues,2), size(problem%bcValues,3)) :: bcvalues_zone, bcvalues_zone_save

  real, allocatable, dimension(:,:,:,:,:,:) :: BEdgeweights
  real, allocatable, dimension(:,:,:,:,:,:) :: Bweights
  real, allocatable, dimension(:,:,:) :: faceAreas
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec

  real, allocatable, dimension(:) :: xcoord, xcoordface
  real, allocatable :: cellVolumes(:,:,:)
  real, allocatable, dimension(:) :: graphVals
  integer :: sizeX
  integer, dimension(solution%mc%nvars) :: nstencils
  integer :: graph_offset, stencil_offset
  real :: dz !Used in cylindrical geometry
  integer :: kdim, nCross, dim2, edge2, dim3
  integer :: iStencil, nsten, idim
  real :: Bval
  real, dimension(:,:,:,:,:), pointer :: flux
  integer :: idx
  integer :: nEdges
  integer :: is
  integer :: maxFaceCoeffs, maxEdgeCoeffs
#ifndef FLASH_GRID_PARAMESH
  !these just exist as dummies to keep the neighbor check logic the same
  !they shouldn't ever get accessed when setup in UG
  real, allocatable, dimension(:,:,:,:,:), target :: flux_x, flux_y, flux_z, &
       bedge_facex_z, bedge_facex_y, bedge_facey_x, bedge_facey_z, bedge_facez_x, bedge_facez_y
#endif

  call Timers_start("gr_uhypreCreateMatrix")  
  maxFaceCoeffs = maxval(Solution%Facemap(:)%nvals)
  maxEdgeCoeffs = maxval(Solution%Edgemap(:)%nvals)
  nstencils=solution%mc%nstencils

  nCross=NDIM*(NDIM-1)/2 !Number of cross derivatives
  nEdges=nCross

  if (blockCount > 0) then

     nvars=Solution%nVars
     maxNeighbors=Solution%MC%maxNeighbors
     allocate(values(maxNeighbors, nvars, nvars))
     allocate(valuesGC(maxNeighbors, nvars, nvars))
     allocate(rhsvalues(nvars))
     allocate(cellBweights(fpv,maxFaceCoeffs,2,NDIM))
     allocate(cellBEdgeweights(fpv,maxEdgeCoeffs,2,NDIM,2,NDIM))
#ifdef GRID_GEOM_CYLINDRICAL
     allocate(cellVweights(fpv,maxFaceCoeffs,2,NDIM)); cellVweights = 0.
     allocate(cellVEdgeweights(fpv,maxEdgeCoeffs,2,NDIM,2,NDIM)); cellVEdgeweights = 0.
     allocate(cellEweights(fpv,maxFaceCoeffs,2,NDIM))
     allocate(cellFweights(Solution%Fmap%nvals))
     allocate(cellGweights(Solution%Gmap%nVals))
#endif
     allocate(graphVals(solution%mc%maxgraphs*nvars))
     


#ifdef FIXEDBLOCKSIZE
     call Grid_getBlkIndexLimits(blockList(1),blkLimits,blkLimitsGC)         
     datasizeGC(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1          
     datasize(1:MDIM)=blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1          

     allocate(BoxVal(Solution%MC%maxStencils*product(datasize), nvars))
     allocate(RHSVal(nvars*product(datasize), nvars))

     allocate(faceAreas(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS),   &
          blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS),   &
          blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))               

     if (solution%mc%useEdgeCenteredCrossDerivs) then
        allocate(BEdgeWeights(fpv, maxEdgeCoeffs, blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,   &
             blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+K2D,   &
             blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)+K3D, 1:nEdges))
     end if
     
     allocate(BWeights(fpv, maxFaceCoeffs, blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS),   &
          blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS),   &
          blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS), NDIM))

     if (diff_geometry == CYLINDRICAL) then
        sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
        allocate(xCoord(sizeX), XCoordFace(sizeX+1))
        allocate(cellVolumes(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
             blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))           

     end if


#endif     
     do lb=1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkPtr(blockID, solnVec)
        
        call Grid_getDeltas(blockID, del)
        if (diff_geometry == CYLINDRICAL) then
           if (NDIM==1) then           
              dz=1
           else
              dz=del(2)
           end if
        end if
              


#ifndef FIXEDBLOCKSIZE
        call Grid_getBlkIndexLimits(blockList(lb),blkLimits,blkLimitsGC)         
        datasizeGC(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1          
        datasize(1:MDIM)=blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM)+1          
        allocate(BoxVal(solution%mc%maxStencils*product(datasize), nvars))
        allocate(RHSVal(nvars*product(datasize), nvars))
        allocate(faceAreas(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS),   &
             blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS),   &
             blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))                    

        if (solution%mc%useEdgeCenteredCrossDerivs) then
           allocate(BEdgeWeights(fpv, maxEdgeCoeffs, blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,   &
                blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+K2D,   &
                blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)+K3D, 1:nEdges))
        end if
        
        allocate(BWeights(fpv, maxFaceCoeffs, blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,   &
             blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+K2D,   &
             blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)+K3D, NDIM))
        

        if (diff_geometry == CYLINDRICAL) then
           sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
           allocate(xCoord(sizeX), XCoordFace(sizeX+1))
           allocate(cellVolumes(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
                blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
                blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))        
        end if


#endif

        ! This assumes that calls to Grid_putFluxData and Grid_conserveFluxes have
        ! happened before.  Currently this is done in gr_uhypreExchangeFacB. KW 2012-12-04

        if (diff_geometry == CYLINDRICAL) then
           call Grid_getCellCoords(IAXIS,blockID,CENTER,.true.,xCoord,sizeX)
           call Grid_getCellCoords(IAXIS,blockID,FACES,.true.,xCoordFace,sizeX+1)
           call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR,          &
                blkLimitsGC(LOW,:), cellVolumes,datasizeGC)                               
        end if
        mc=transpose(blkLimits)
        mx=datasize
        bweights=0d0
        ! First we need to calculate face and edge centered transport coefficients
        do dim=1,NDIM
           select case(dim)
           case(1)
              flux=>flux_x
           case(2)
              flux=>flux_y
           case(3)
              flux=>flux_z
           end select
           iq=2
           mz=mc
           mz(dim,2)=mz(dim,2)+1 !Bounds for faces to calculate
           mb=mz     
           do edge=1,2 !Now check for finer neighbors
              mz=mc
              mz(dim,2)=mz(dim,2)+1 !Bounds for faces to calculate
              iq(dim)=2+(-1)**edge !Index in neghlevel array for neighboring block
              if (Solution%neghLevels(iq(1),iq(2),iq(3),lb) > Solution%neghLevels(2,2,2,lb))  then !Shift bounds so we don't overwrite external faces adjacent to finer neighbors                 
                 mz(dim,:)=mz(dim,edge) !Flatten region to boundary
                 select case(dim)
                 case(1)
                    BWeights(:,1:Solution%FaceMap(dim)%nvals,mz(1,1):mz(1,2), mz(2,1):mz(2,2), mz(3,1):mz(3,2), dim) = &
                         reshape(flux_x(1:Solution%FaceMap(dim)%nvals*fpv, edge:edge, mz(2,1):mz(2,2),mz(3,1):mz(3,2), blockID), &
                         (/fpv,Solution%FaceMap(dim)%nvals,1,mx(2),mx(3)/))

                 case(2)
                    BWeights(:,1:Solution%FaceMap(dim)%nvals,mz(1,1):mz(1,2), mz(2,1):mz(2,2), mz(3,1):mz(3,2), dim) = &
                         reshape(flux_y(1:Solution%FaceMap(dim)%nvals*fpv, mz(1,1):mz(1,2), edge:edge, mz(3,1):mz(3,2), blockID), &
                         (/fpv,Solution%FaceMap(dim)%nvals,mx(1),1,mx(3)/))
                 case(3)
                    BWeights(:,1:Solution%FaceMap(dim)%nvals,mz(1,1):mz(1,2), mz(2,1):mz(2,2), mz(3,1):mz(3,2), dim) = &
                         reshape(flux_z(1:Solution%FaceMap(dim)%nvals*fpv, mz(1,1):mz(1,2), mz(2,1):mz(2,2), edge:edge, blockID), &
                         (/fpv,Solution%FaceMap(dim)%nvals,mx(1),mx(2),1/))
                 end select
                 mb(dim,edge)=mb(dim,edge)-(-1)**edge !Shrink remaining bounds to calculate
              end if
           end do
           ! At this point mb has the limits of faces that need to be calculated           
           mz=mb
           mz(dim,:)=mz(dim,:)-1

           

           call Grid_getBlkData(blockID, CELL_FACEAREA, iface(dim), EXTERIOR, mb(:,1), faceAreas(mb(1,1):mb(1,2),&
                                mb(2,1):mb(2,2), mb(3,1):mb(3,2)), mb(:,2)-mb(:,1)+1)


           ! Now calculate remaining bweights using face weights and solnvec data (including ghost zones)
           do i=1,Solution%FaceMap(dim)%nvals
              idx=Solution%FaceMap(dim)%vals(i)
#ifdef BDRY_VAR
              where(solnVec(BDRY_VAR,mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2)) - &
                   solnVec(BDRY_VAR,mz(1,1):mz(1,2),mz(2,1):mz(2,2), mz(3,1):mz(3,2)) == -2d0)
                 Bweights(1,i,mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2),dim)= &
                      SolnVec(idx,mb(1,1):mb(1,2),mb(2,1):mb(2,2),mb(3,1):mb(3,2)) * &
                      faceAreas(mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2))                            
                 
              elsewhere(solnVec(BDRY_VAR,mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2)) - &
                   solnVec(BDRY_VAR,mz(1,1):mz(1,2),mz(2,1):mz(2,2), mz(3,1):mz(3,2)) == 2d0) 
                 Bweights(1,i,mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2),dim)= &
                      SolnVec(idx,mz(1,1):mz(1,2),mz(2,1):mz(2,2),mz(3,1):mz(3,2)) * &
                      faceAreas(mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2))                            
              elsewhere                                  
                 Bweights(1,i,mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2),dim)= avgCoeffs(&
                      SolnVec(idx,mz(1,1):mz(1,2),mz(2,1):mz(2,2),mz(3,1):mz(3,2)), &
                      SolnVec(idx,mb(1,1):mb(1,2),mb(2,1):mb(2,2),mb(3,1):mb(3,2)),problem%avgMethod) * &
                      faceAreas(mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2))                            
              end where
#else             
              Bweights(1,i,mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2),dim)= avgCoeffs(&
                   SolnVec(idx,mz(1,1):mz(1,2),mz(2,1):mz(2,2),mz(3,1):mz(3,2)), &
                   SolnVec(idx,mb(1,1):mb(1,2),mb(2,1):mb(2,2),mb(3,1):mb(3,2)),problem%avgMethod) * &
                   faceAreas(mb(1,1):mb(1,2),mb(2,1):mb(2,2), mb(3,1):mb(3,2))                                          
#endif
           end do
        end do

        if (solution%mc%useEdgeCenteredCrossDerivs) then                               
#if NDIM == 2
           do i=1,Solution%EdgeMap(3)%nvals
              idx=Solution%EdgeMap(3)%vals(i)
              BEdgeWeights(1,i,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2)+1, 1, 1)=avgCoeffs( &
                   SolnVec(idx,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2)+1, 1), &
                   SolnVec(idx,mc(1,1)-1:mc(1,2),mc(2,1):mc(2,2)+1, 1), &
                   SolnVec(idx,mc(1,1):mc(1,2)+1,mc(2,1)-1:mc(2,2), 1), &
                   SolnVec(idx,mc(1,1)-1:mc(1,2),mc(2,1)-1:mc(2,2), 1), &
                   problem%avgMethod)
           end do
           iq=2
           
        do dim=1,NDIM
           do edge=1,2

              iq(dim)=2+(-1)**edge !Index in neghlevel array for neighboring block
              if (Solution%neghLevels(iq(1),iq(2),iq(3),lb) > Solution%neghLevels(2,2,2,lb))  then !Shift bounds so we don't overwrite external faces adjacent to finer neighbors
                 is=mc(dim,edge)+edge-1
                 select case(dim)
                 case(1)
                    BEdgeWeights(:,1:Solution%EdgeMap(3)%nvals,is, mc(2,1):mc(2,2)+1, 1,1) = &
                         reshape(bedge_facex_z(1:fpv*Solution%EdgeMap(3)%nvals, edge, mc(2,1):mc(2,2)+1, 1, blockID), &
                         (/fpv, Solution%EdgeMap(3)%nvals,mx(2)+1/))
                    
                 case(2)
                    BEdgeWeights(:,1:Solution%EdgeMap(3)%nvals,mc(1,1):mc(1,2)+1, is, 1,1) = &
                         reshape(bedge_facey_z(1:fpv*Solution%EdgeMap(3)%nvals, mc(1,1):mc(1,2)+1, edge, 1, blockID), &
                         (/fpv, Solution%EdgeMap(3)%nvals,mx(1)+1/))
                 end select
              end if
           end do
           iq(dim)=2
        end do
#elif NDIM == 3
        do i=1,Solution%EdgeMap(1)%nvals
           idx=Solution%EdgeMap(1)%vals(i)
           BEdgeWeights(1,i,mc(1,1):mc(1,2),mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2)+1, 1)=avgCoeffs( &
                SolnVec(idx,mc(1,1):mc(1,2),mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2)+1), &
                SolnVec(idx,mc(1,1):mc(1,2),mc(2,1):mc(2,2)+1, mc(3,1)-1:mc(3,2)), &
                SolnVec(idx,mc(1,1):mc(1,2),mc(2,1)-1:mc(2,2), mc(3,1):mc(3,2)+1), &
                SolnVec(idx,mc(1,1):mc(1,2),mc(2,1)-1:mc(2,2), mc(3,1)-1:mc(3,2)), &
                problem%avgMethod)
        end do
        
        do i=1,Solution%EdgeMap(2)%nvals
           idx=Solution%EdgeMap(2)%vals(i)
           BEdgeWeights(1,i,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2), mc(3,1):mc(3,2)+1, 2)=avgCoeffs( &
                SolnVec(idx,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2), mc(3,1):mc(3,2)+1), &
                SolnVec(idx,mc(1,1)-1:mc(1,2),mc(2,1):mc(2,2), mc(3,1):mc(3,2)+1), &
                SolnVec(idx,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2), mc(3,1)-1:mc(3,2)), &
                SolnVec(idx,mc(1,1)-1:mc(1,2),mc(2,1):mc(2,2), mc(3,1)-1:mc(3,2)), &
                problem%avgMethod)
        end do
        
        do i=1,Solution%EdgeMap(3)%nvals
           idx=Solution%EdgeMap(3)%vals(i)
           BEdgeWeights(1,i,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2), 3)=avgCoeffs( &
                SolnVec(idx,mc(1,1):mc(1,2)+1,mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2)), &
                SolnVec(idx,mc(1,1)-1:mc(1,2),mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2)), &
                SolnVec(idx,mc(1,1):mc(1,2)+1,mc(2,1)-1:mc(2,2), mc(3,1):mc(3,2)), &
                SolnVec(idx,mc(1,1)-1:mc(1,2),mc(2,1)-1:mc(2,2), mc(3,1):mc(3,2)), &
                problem%avgMethod)
        end do
        

        iq=2

        do dim=1,NDIM
           do edge=1,2
              iq(dim)=2+(-1)**edge !Index in neghlevel array for neighboring block
              if (Solution%neghLevels(iq(1),iq(2),iq(3),lb) > Solution%neghLevels(2,2,2,lb))  then !Shift bounds so we don't overwrite external faces adjacent to finer neighbors
                 is=mc(dim,edge)+edge-1
                 select case(dim)
                 case(1)
                    BEdgeWeights(:,1:Solution%EdgeMap(2)%nvals, is, mc(2,1):mc(2,2), mc(3,1):mc(3,2)+1, 2) = &
                         reshape(bedge_facex_y(1:fpv*Solution%EdgeMap(2)%nvals, edge, mc(2,1):mc(2,2), mc(3,1):mc(3,2)+1, blockID),&
                         (/fpv, Solution%EdgeMap(2)%nvals,mx(2),mx(3)+1/))
                    BEdgeWeights(:,1:Solution%EdgeMap(3)%nvals, is, mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2), 3) = &
                         reshape(bedge_facex_z(1:fpv*Solution%EdgeMap(3)%nvals, edge, mc(2,1):mc(2,2)+1, mc(3,1):mc(3,2), blockID),&
                         (/fpv, Solution%EdgeMap(3)%nvals,mx(2)+1,mx(3)/))
                 case(2)
                    BEdgeWeights(:,1:Solution%EdgeMap(3)%nvals, mc(1,1):mc(1,2)+1, is, mc(3,1):mc(3,2), 3) = &
                         reshape(bedge_facey_z(1:fpv*Solution%EdgeMap(3)%nvals, mc(1,1):mc(1,2)+1, edge, mc(3,1):mc(3,2), blockID),&
                         (/fpv, Solution%EdgeMap(3)%nvals,mx(1)+1,mx(3)/))

                    BEdgeWeights(:,1:Solution%EdgeMap(1)%nvals, mc(1,1):mc(1,2), is, mc(3,1):mc(3,2)+1, 1) = &
                         reshape(bedge_facey_x(1:fpv*Solution%EdgeMap(1)%nvals, mc(1,1):mc(1,2), edge, mc(3,1):mc(3,2)+1, blockID),&
                         (/fpv, Solution%EdgeMap(1)%nvals,mx(1),mx(3)+1/))
                 case(3)
                    BEdgeWeights(:,1:Solution%EdgeMap(1)%nvals, mc(1,1):mc(1,2), mc(2,1):mc(2,2)+1, is, 1) = &
                         reshape(bedge_facez_x(1:fpv*Solution%EdgeMap(1)%nvals, mc(1,1):mc(1,2), mc(2,1):mc(2,2)+1, edge, blockID),&
                         (/fpv, Solution%EdgeMap(1)%nvals,mx(1),mx(2)+1/))

                    BEdgeWeights(:,1:Solution%EdgeMap(2)%nvals, mc(1,1):mc(1,2)+2, mc(2,1):mc(2,2), is, 2) = &
                         reshape(bedge_facez_y(1:fpv*Solution%EdgeMap(2)%nvals, mc(1,1):mc(1,2)+1, mc(2,1):mc(2,2), edge, blockID),&
                         (/fpv, Solution%EdgeMap(2)%nvals,mx(1)+1,mx(2)/))
                    
                 end select
              end if
           end do
           iq(dim)=2
        end do

#endif       
     end if
                         
        
        mb=transpose(blkLimits)
        offset(1:NDIM)=Solution%blockBounds(1:NDIM,1,lb)-mb(1:NDIM,1)        
        mx=mb(:,2)-mb(:,1)+1
            

        ! Now we have each blocks neighborlevel array, but we need to have a way to map out what the neighborlevel array looks like for each cell within the block.  
        ! One way to do this is to divide the cells in a block into different 'zones'.

        ! In 2D, we can divide a block into 9 different zones (that will potentially have different types of neighboring zones)
        ! The large inner zone (2,2) will be (nx-2) x (ny-2) 
        !|(1,1)||(2,1)|.....|(2,1)||(3,1)|
        !|=====||=====|=====|=====||=====|
        !|(1,2)||(2,2)|.....|(2,2)||(3,2)|
        !|  .  ||  .  |  .  |  .  ||  .  |
        !|  .  ||  .  |  .  |  .  ||  .  |
        !|  .  ||  .  |  .  |  .  ||  .  |
        !|(1,2)||(2,2)|.....|(2,2)||(3,2)|
        !|=====||=====|=====|=====||=====|
        !|(1,3)||(2,3)|.....|(2,3)||(3,3)|



        ! So first we can create array bounds for each zone (izone, jzone, kzone)
        mb(1:NDIM,1)=mb(1:NDIM,1)+1
        mb(1:NDIM,2)=mb(1:NDIM,2)-1
        mbz=spread(spread(spread(mb,1,3),1,3),1,3) !Start with everybody having the restricted grid
        mb(1:NDIM,1)=mb(1:NDIM,1)-1
        mb(1:NDIM,2)=mb(1:NDIM,2)+1        
        mbz(1,:,:,1,:)=mb(1,1) !Restrict i-index for any izone=1 to just the lower i-bound
        mbz(3,:,:,1,:)=mb(1,2) !Restrict i-index for any izone=3 to just the upper i-bound
        mbz(:,1,:,2,:)=mb(2,1) !etc...
        mbz(:,3,:,2,:)=mb(2,2)
        mbz(:,:,1,3,:)=mb(3,1)
        mbz(:,:,3,3,:)=mb(3,2)

        ! We also need to create arrays to determine which regions of the block neighbor's neighboir level array should not be applied to an individual cell's neighbor level array
        mnz(:,:,:,1:NDIM,1)=1 !Start with assuming that everything will be zeroed out 
        mnz(:,:,:,1:NDIM,2)=3
        mnz(:,:,:,NDIM+1:3,:)=2

        mnz(1,:,:,1,1)=2 !For izone=1, don't zero out left most neighbor levels (just 2:3)
        mnz(3,:,:,1,2)=2 !For izone=3, don't zero out right most neighbor levels (just 1:2
        mnz(:,1,:,2,1)=2 !etc ...
        mnz(:,3,:,2,2)=2
        mnz(:,:,1,3,1)=2
        mnz(:,:,3,3,2)=2


        ! Get the part of the current block
        fromPart=Solution%neghLevels(2,2,2,lb) - Solution%refineMin

        
        ! Loop over zones
        do izone=1,3           
           lExternal(1,:)=izone==(/1,3/) .and. Solution%lExternal(1,:,lb)            !Setup logical array to determine whether cells in this zone should inherit the block's external settings
           do jzone=2-K2D,2+K2D
              lExternal(2,:)=jzone==(/1,3/) .and. Solution%lExternal(2,:,lb)
              do kzone=2-K3D,2+K3D
                 lExternal(3,:)=kzone==(/1,3/) .and. Solution%lExternal(3,:,lb)                 

                 nlvls=Solution%neghlevels(:,:,:,lb)-Solution%neghLevels(2,2,2,lb) !Relative neighbor levels
                 if (izone > 1) nlvls(1,:,:)=nlvls(2,:,:)
                 if (izone < 3) nlvls(3,:,:)=nlvls(2,:,:)
#if NDIM >= 2
                 if (jzone > 1) nlvls(:,1,:)=nlvls(:,2,:)
                 if (jzone < 3) nlvls(:,3,:)=nlvls(:,2,:)
#if NDIM >= 3
                 if (kzone > 1) nlvls(:,:,1)=nlvls(:,:,2)
                 if (kzone < 3) nlvls(:,:,3)=nlvls(:,:,2)
#endif
#endif

                 bctypes_zone=-1
                 bcvalues_zone=problem%bcValues
                 DO dim=1,NDIM
                    do edge=1,2
                       if (lExternal(dim,edge)) bctypes_Zone(dim,:,edge)=problem%bcTypes(dim,:,edge)
                    end do
                 end DO


                 ! Now we need to loop over cells in the current zone to get/set graph entries
                 mz=mbz(izone,jzone,kzone,:,:) !Get the block bounds for current zone
                 mxz=mz(:,2)-mz(:,1)+1


                 ! Loop over cells within current zone of block
                 ! We want to calculate the stencil and graph entries at the same time
                 ! and we need to cache the stencil entries so we can use matrixsetboxvalues              
                 ! However, we also want to do a zone at time - so that we don't have to keep calculating nlvls, and iboundary 
                 ! 

                 istride=1
                 jstride=mx(1)-mxz(1) 
                 kstride=mx(1)*(mx(2)-mxz(2))

                 ii=(mz(3,1)-mb(3,1))*mx(1)*mx(2)+(mz(2,1)-mb(2,1))*mx(1)+(mz(1,1)-mb(1,1))-kstride-jstride-istride+1 !Starting point for mapping zones to box values
                 
                 do k=mz(3,1),mz(3,2)  
                    ii=ii+kstride
                    do j=mz(2,1),mz(2,2)
                       ii=ii+jstride
                       do i=mz(1,1),mz(1,2)
                          ii=ii+istride                        
                          iq=(/i,j,k/)
                          fromIndex(1:NDIM)=iq(1:NDIM)+offset(1:NDIM)
                          ioff=modulo(fromIndex-1,2) !Relative displacement to possible parent zone                                                    
                          ip=iq
#ifdef BDRY_VAR                           
                          bctypes_zone_save=bctypes_zone
                          bcvalues_zone_save=bcvalues_zone
                          if (Solnvec(BDRY_VAR, i,j,k) /= 1) then
                             do dim=1,NDIM
                                do edge=1,2
                                   ip(dim)=ip(dim)+(-1)**edge
                                   if (SolnVec(BDRY_VAR,ip(1),ip(2),ip(3)) == 1) then
                                      bctypes_zone(dim,:,edge)=GRID_PDE_BND_INTERNAL
                                      bcvalues_zone(dim,:,edge)=0
                                   end if
                                   ip(dim)=iq(dim)
                                end do
                             end do
                          end if
#endif

                          do dim=1,NDIM
                             do edge=1,2
                                ip(dim)=iq(dim)+edge-1
                                !Extract and repackage face integrated transport coeffs for current zone
                                cellBweights(:,1:Solution%FaceMap(dim)%nvals,edge,dim)=&
                                      Bweights(:,1:Solution%FaceMap(dim)%nvals,ip(1),ip(2),ip(3),dim)
                                ip(dim)=iq(dim)
                             end do
                          end do
                          
                          if (solution%mc%useEdgeCenteredCrossDerivs) then
                             if (NDIM == 2) then
                                do dim=1,NDIM !Loop over faces
                                   ip=iq !Start with index of zone center
                                   do edge=1,2 !Loop over faces in dimension dim
                                      ip(dim)=iq(dim)+edge-1 !Get index of face
                                      do kdim=1,NDIM-1 !dimension cyclic offset
                                         dim2=mod(dim+kdim-1,NDIM)+1 !This will always be the other direction (not dim)
                                         dim3=6-dim-dim2 !This will always be 3 in 2D

                                         do edge2=1,2 !Loop over edges along dim2
                                            ip(dim2)=iq(dim2)+edge2-1 !Get index of edge (corner)
                                            if (diff_geometry == CYLINDRICAL) then
                                               cellBEdgeWeights(:,1:Solution%EdgeMap(dim3)%nvals,edge,dim,edge2,dim2) =&
                                                     .5*BEdgeWeights(:,1:Solution%EdgeMap(dim3)%nvals,ip(1),ip(2),ip(3),1)*&
                                                      del(dim2)*2*PI*xcoordFace(ip(1))
                                            else
                                               cellBEdgeWeights(:,1:Solution%EdgeMap(dim3)%nvals,edge,dim,edge2,dim2) =&
                                                     .5*BEdgeWeights(:,1:Solution%EdgeMap(dim3)%nvals,ip(1),ip(2),ip(3),1)*del(dim2)
                                            end if
                                         end do
                                      end do
                                   end do
                                end do
                             else
                                do dim=1,NDIM
                                   ip=iq
                                   do edge=1,2
                                      ip(dim)=iq(dim)+edge-1
                                      do kdim=1,NDIM-1 !dimension cyclic offset                                         
                                         dim2=mod(dim+kdim-1,NDIM)+1                                                    
                                         dim3=6-dim-dim2
                                         do edge2=1,2
                                            ip(dim2)=iq(dim2)+edge2-1
                                            cellBEdgeWeights(:,1:Solution%EdgeMap(dim3)%nvals,edge,dim,edge2,dim2) =&
                                                  .5*BEdgeWeights(:,1:Solution%EdgeMap(dim3)%nvals,ip(1),ip(2),ip(3),dim3)*del(dim2)
                                         end do
                                         ip(dim2)=iq(dim2)
                                      end do
                                   end do
                                end do
                             end if
                          end if
                          
#ifdef GRID_GEOM_CYLINDRICAL
                          if (diff_geometry == CYLINDRICAL ) then
                             !cellEWeights=cellBWeights
                             
                             cellFWeights=solnvec(Solution%Fmap%vals,i,j,k)*cellvolumes(i,j,k)/(xcoord(i))
                             cellGWeights=solnvec(Solution%Gmap%vals,i,j,k)*cellvolumes(i,j,k)/(xcoord(i)**2)
                             

                             
                             ! Now the E weights are calculate at zone faces - so need to be careful about dividing by the right 'r'
                             ! Left faces
                             cellEWeights(:,:,1,1)=cellBWeights(:,:,1,1)/max(xCoordFace(i),1d-30)  
                             cellVWeights(:,:,1,1)=cellBWeights(:,:,1,1)*xCoord(i)**2/max(xCoordFace(i)**2,1d-30)  

                             if (xcoordface(i) == 0) then                                
                                ! Need to multiply transport coefficients by limit of area/r as r-> 0
                                cellEWeights(1,1:Solution%FaceMap(1)%nvals,1,1)=&
                                      Solnvec(Solution%FaceMap(1)%vals,i,j,k) * 2d0*PI*dz !faceareas(i+1,j,k)/xcoordface(i+1)                                                             
                                cellVWeights(1,1:Solution%FaceMap(1)%nvals,1,1)=&
                                      SolnVec(Solution%Facemap(1)%vals,i,j,k) * 2d0*cellvolumes(i,j,k)*xCoord(i) &
                                                                                 /(xCoord(i)**2 -abs(xCoord(i-1))*xCoord(i-1))
                             end if

                             ! Right faces
                             cellEWeights(:,:,2,1)=cellBWeights(:,:,2,1)/max(xCoordFace(i+1),1d-30)
                             cellVWeights(:,:,2,1)=cellBWeights(:,:,2,1)*xCoord(i)**2/max(xCoordFace(i+1)**2,1d-30)  
                             
                             ! yz faces
                             cellEWeights(:,:,:,2:)=cellBWeights(:,:,:,2:)/XCoord(i) !Assume neighbors are all on the same level (or parent level)

                             ! get the values on the stencil for use in setting boundary conditions
                             
#if NDIM >= 2                          
                             do edge=1,2
                                if (nlvls(2,2+(-1)**edge,2) == 1) then !Child below (or above)
                                   if (NDIM == 2) then
                                      cellEWeights(1,:,edge,2) = cellBWeights(1,:,edge,2)*2.0/(Xcoordface(i) + XCoord(i))
                                      cellEWeights(2,:,edge,2) = cellBWeights(2,:,edge,2)*2.0/(Xcoordface(i+1) + XCoord(i))
                                   else !NDIM==3...  Note that Z position changes fastest for subfaces at y boundaries - so X position changes slowest
                                      cellEWeights(1,:,edge,2) = cellBWeights(1,:,edge,2)*2.0/(Xcoordface(i) + XCoord(i))
                                      cellEWeights(2,:,edge,2) = cellBWeights(2,:,edge,2)*2.0/(Xcoordface(i) + XCoord(i))
                                      cellEWeights(3,:,edge,2) = cellBWeights(3,:,edge,2)*2.0/(Xcoordface(i+1) + XCoord(i))
                                      cellEWeights(4,:,edge,2) = cellBWeights(4,:,edge,2)*2.0/(Xcoordface(i+1) + XCoord(i))
                                   end if
                                end if
                                
#if NDIM == 3
                                if (nlvls(2,2,2+(-1)**edge) == 1) then !Child in +- z direction
                                   cellEWeights(1,:,edge,3) = cellBWeights(1,:,edge,3)*2.0/(Xcoordface(i) + XCoord(i))
                                   cellEWeights(2,:,edge,3) = cellBWeights(2,:,edge,3)*2.0/(Xcoordface(i+1) + XCoord(i))
                                   cellEWeights(3,:,edge,3) = cellBWeights(3,:,edge,3)*2.0/(Xcoordface(i) + XCoord(i))
                                   cellEWeights(4,:,edge,3) = cellBWeights(4,:,edge,3)*2.0/(Xcoordface(i+1) + XCoord(i))
                                end if
#endif
                             end do
#endif
                          else
                             cellEWeights=0d0        
                             cellFWeights=0d0
                             cellGWeights=0d0
                          end if

#endif

                          do var = 1, nvars
                             do var2 = 1, nvars
                                associate (stencil=>Solution%MC%stencil(var,var2))
                                   do nsten = 1, stencil%nStencils
                                      ir = 0
                                      do idim = 1, NDIM
                                         ir(idim) = stencil%offsets(nsten,idim)
                                      enddo
                                      valuesGC(nsten,var2,var) =&
                                            solnVec(problem%iVar(var2),i+ir(1) &
                                                                      ,j+ir(2) &
                                                                      ,k+ir(3))
                                   enddo
                                end associate
                             enddo
                          enddo


                          if (solution%MC%useEdgeCenteredCrossDerivs) then

                             call getMatrixValues(nlvls, ioff, Solution%MC, problem, &
                                  bctypes_zone, bcvalues_zone,  del, values, rhsvalues, ngraphs, &
                                  cellBweights, &
#ifdef GRID_GEOM_CYLINDRICAL
                                  cellEweights, &
                                  cellFweights, &
                                  cellGweights, &
                                  cellVweights, &
                                  cellBEdgeWeights,  &
                                  cellVEdgeWeights, &

#else
                                  cellBEdgeWeights,  &
#endif
                                  valuesGC=valuesGC)
                          else
                             call getMatrixValues( nlvls, ioff, Solution%MC, problem, &
                                  bctypes_zone, bcvalues_zone, del, values, rhsvalues, ngraphs, &
                                  cellBweights, &
#ifdef GRID_GEOM_CYLINDRICAL
                                  cellEweights, &
                                  cellFweights, &
                                  cellGweights, &
                                  cellVweights, &
#endif
                                  valuesGC=valuesGC)
                          end if
                             
                          

#ifdef BDRY_VAR
                          ! Check for internal boundaries and zero out values
                          ! Also reset bctypes_zone
                          
                          if (SolnVec(BDRY_VAR,iq(1),iq(2),iq(3)) == 1) then !Decouple boundary zones from other zones
                             values=0d0
                             rhsvalues=0d0
                          end if
                          bctypes_zone=bctypes_zone_save
                          bcvalues_zone=bcvalues_zone_save
#endif
                          
                          
                          ! Question is whether we pack var2 connections into a 1D array - or keep them all separate
                          !1:solution%mc%stencil(var,var2)%nstencils,var2,var indexes the stencil zones
                          
                          do var=1,nvars
                             stencil_offset=solution%mc%nstencils(var)*(ii-1)
                             graph_offset=0
                             do var2=1,nvars                                
                                BoxVal(stencil_offset+1:stencil_offset+solution%mc%stencil(var,var2)%nstencils, var) = &
                                      dt*theta*values(1:solution%mc%stencil(var,var2)%nstencils,var2,var)
                                stencil_offset=stencil_offset+solution%mc%stencil(var,var2)%nstencils
                                if (ngraphs(var,var2) > 0) then
                                   graphVals(graph_offset+1:graph_offset+ngraphs(var,var2)) = &
                                         values(solution%mc%stencil(var,var2)%                &
                                         nstencils+1:solution%mc%stencil(var,var2)%nstencils+ngraphs(var,var2),var2,var)
                                   graph_offset=graph_offset+ngraphs(var,var2)
                                end if
                             end do
                             
                             if (graph_offset > 0) then
                                call HYPRE_SStructMatrixSetValues(Solution%matA, fromPart, fromIndex, var-1, graph_offset,&
                                                                 (/(m,m=nstencils(var)+1-1, nStencils(var)+graph_offset-1)/),    &
                                                                 dt*theta*graphVals(1:graph_offset), ierr)
                                if (ierr .NE. 0) call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixSetValues!')
                             end if
                          end do
                          RhsVal(ii,:)=rhsvalues(1:nvars)*dt
                                                                            
                       end do
                    end do
                 end do
              end do
           end do
        end do
        do var=1,nvars
           call HYPRE_SStructMatrixSetBoxValues(Solution%matA, fromPart, Solution%blockBounds(:,1,lb),&
                                                Solution%blockBounds(:,2,lb), var-1, nstencils(var), &
                                                (/(m,m=0,nstencils(var)-1)/), BoxVal(1:nstencils(var)*product(datasize),var), ierr)

           if (ierr .NE. 0) then
              call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixSetBoxValues!')
           end if

           call HYPRE_SStructVectorSetBoxValues(Solution%vecB, fromPart, Solution%blockBounds(:,1,lb),&
                                                Solution%blockBounds(:,2,lb), var-1, RHSVal(:,var), ierr)
           if (ierr .NE. 0) then
              call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructVectorSetBoxValues!')
           end if
           
        end do

#ifndef FIXEDBLOCKSIZE
        deallocate(Boxval, RHSVal, faceAreas, BWeights)
        if (diff_geometry == CYLINDRICAL) deallocate(xCoord, xCoordFace, cellVolumes)
#endif
        call Grid_releaseBlkPtr(blockID, solnVec)

     end do

#ifdef FIXEDBLOCKSIZE
     deallocate(BoxVal, RHSVal, faceAreas, BWeights)
     if (diff_geometry == CYLINDRICAL) deallocate(xCoord, xCoordFace, cellVolumes)
#endif

     deallocate(values, valuesGC, rhsvalues, cellbweights, cellBEdgeWeights)
#ifdef GRID_GEOM_CYLINDRICAL
     deallocate(cellEweights, cellFweights, cellGweights, cellVweights, cellVEdgeWeights)
#endif

  end if


  !!-----------------------------------------------------------------------
  !!         THIS IS A GLOBAL CALL.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixAssemble(Solution%matA, ierr)
  if (ierr .NE. 0) then
     call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructMatrixAssemble!')
  end if

  call HYPRE_SStructVectorAssemble(Solution%vecB, ierr)  
  if (ierr .NE. 0) then
     call Driver_abortFlash('Got nonzero ierr from HYPRE_SStructVectorAssemble!')
  end if

  call Timers_stop("gr_uhypreCreateMatrix")

  return

contains

  subroutine getFaceCoeffs(left, right, face, harmonic)
      implicit none
      real, dimension(:,:,:), intent(IN ) :: left, right
      real, dimension(:,:,:), intent(OUT) :: face
      logical, intent(IN) :: harmonic

      if (harmonic) then
        face = 2.*left*right/(left + right)
      else
        face = 0.5*(left+right)
      endif
      return
  endsubroutine getFaceCoeffs
end subroutine gr_uhypreCreateMatrix
