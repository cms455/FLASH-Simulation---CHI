!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreSetupGrid
!!
!!  NAME
!!
!!   gr_hypreSetupGrid
!!
!!  SYNOPSIS
!!
!!  call gr_hypreSetupGrid(integer(IN)  :: blockCount,
!!                         integer(IN), dimension(blockCount) :: blockList,
!!                OPTIONAL,integer(IN)  :: nvars,
!!                OPTIONAL,logical(IN)  :: doAniso,
!!                OPTIONAL,logical(IN)  :: doMag)
!!
!!
!!  DESCRIPTION
!!   This routine sets up the HYPRE Grid (multiple calls in paramesh).
!!
!!
!! ARGUMENTS
!!   blockCount     : The number of blocks in the list.
!!   blockList      : The list of blocks on which the solution must be updated.
!!   nvars          : Number of variables, also number of equations, for a
!!                    system. Default is 1.
!!   doAniso        : Optional logical flag to setup grid for anisotropic diffusion
!!   doMag          : Optional logical flag to setup grid for magnetic diffusion
!!
!! SIDE EFFECTS
!!
!!  HYPRE objects for the handles gr_hypreMatA, gr_hypreVecB, and gr_hypreVecX
!!  are created and initialized. These will be accessible via the SStruct
!!  interface of HYPRE.
!!
!! NOTES
!!
!!   Uses HYPRE library.
!!
!!   Typically called from gr_hypreGridStatus, which detects when
!!   re-setup is necessary in a running simulation.
!!
!!   Arrays gr_hypreNeghLevels and gr_hypreSurrBlkSum are allocated and
!!   defined to stores the refinement levels of neighbor blocks and
!!   surrounding block summary info. Arrays gr_hypreLower and gr_hypreUpper
!!   store lower and upper indices for each direction for inner cells of
!!   each block. (These indices are specific to the HYPRE part to which
!!   a block belongs based on its refinement level.)
!!
!!   Some other global info is stored in module variables of gr_hypreData,
!!   like gr_hypreRefineMAX, gr_hypreRefineMIN, gr_hypreNParts, etc.
!!
!! SEE ALSO
!!
!!  gr_hypreGridStatus
!!
!!***

subroutine gr_hypreSetupGrid (blockCount, blockList, nvars, doAniso, doMag)

  use Grid_interface,   ONLY : Grid_getBlkIndexLimits, &
                               Grid_getBlkCornerID, Grid_getBlkRefineLevel, Grid_getDomainBC, &
                               Grid_getBlkNeighLevels

  use gr_hypreData,     ONLY : gr_hypreGridIsSetUp, gr_hypreGridIsForAniso, gr_hypreGridIsForMag,&
                               gr_hypreLower, gr_hypreUpper, gr_hypreVecX, &
                               gr_hypreVecB, gr_hypreMatA, gr_hypreGraph, gr_hypreStencils, gr_hypreNParts, &
                               gr_hypreNVars, gr_hypreGrid, gr_hypreRefineMIN, gr_hypreRefineMAX, gr_hypreNeghLevels, &
                               gr_hypreSolverType, gr_hypreSurrBlkSum

  use Grid_data,        ONLY : gr_meshComm, gr_meshMe, gr_nblockX, gr_nblockY, gr_nblockZ

  use Driver_interface, ONLY : Driver_abortFlash

  use Timers_interface, ONLY : Timers_start, Timers_stop

  use gr_hypreLocalInterface, ONLY: gr_hypreAddGraph, gr_hypreAddGraphTrans, gr_hypreAddGraphToEdge
!  use gr_interfaceTypeDecl
  use gr_interface,     ONLY : gr_findAllNeghID, gr_getBlkHandle
  use tree,             ONLY:  surr_blks, lrefine_max


#include "Flash_mpi_implicitNone.fh"

#include "UHYPRE.h"
#include "Flash.h"
#include "constants.h"
#include "HYPREf.h"

  integer,                      intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  integer,OPTIONAL,             intent(IN) :: nvars
  logical,OPTIONAL,             intent(IN) :: doAniso
  logical,OPTIONAL,             intent(IN) :: doMag

  integer, allocatable :: offsets(:,:)
  integer :: nentries
  integer :: datasize(MDIM)
  integer :: lb, blockID
  integer :: ilower(MDIM), iupper(MDIM), to_index(MDIM), from_index(MDIM)
  integer :: mylower(MDIM)
  integer :: stride (MDIM)
  integer :: part
  integer :: object_type
  integer :: ent, var, i,j,k, eachNegh, ii, jj, entBegin, entEnd
  integer :: ierr, numNegh
  integer :: dir
  integer, dimension(2,MDIM) :: blkLimitsGC, blkLimits, domainBC
  integer, dimension(MDIM) :: periodic
  integer, allocatable :: hyprePeriodic(:)
  integer :: lrefine(blockCount), gmax, gmin
  logical :: doAnisoLoc
  logical :: doMagLoc
  integer :: eqn

  integer, dimension(BLKNO:PROCNO) :: neghBlkProc
  integer ::neghBlk

  integer :: allCenters, iface
  integer :: graph2part, level
  integer :: iedge

  !!     This comes from 'sstruct_mv/HYPRE_sstruct_mv.h'

  integer,dimension(BLKNO:TYPENO) :: negh_prop

  integer, allocatable ::  myNeghLevels(:,:,:,:) 

  !! Do nothing, if grid already setup, just return.
  if (gr_hypreGridIsSetUp) return

  call Timers_start("gr_hypreSetupGrid")

  gr_hypreGridIsSetUp = .TRUE.

  if (gr_hypreSolverType == HYPRE_SPLIT) then
     object_type = HYPRE_SSTRUCT
  else
     object_type = HYPRE_PARCSR
  end if

  !! Determine if grid is for anisotropic or isotropic
  if (present(doAniso)) then
     doAnisoLoc = doAniso
  else
     doAnisoLoc = .false.
  end if

  !! Determine if grid is for magnetic diffusion
  if (present(doMag)) then
     doMagLoc = doMag
  else
     doMagLoc = .false.
  end if

  gr_hypreGridIsForAniso = doAnisoLoc ! ...and save the information
  gr_hypreGridIsForMag = doMagLoc     ! ...and save the information


  if (present(nvars)) then
     gr_hypreNVars  = nvars
  else
     gr_hypreNVars  = 1
  end if

  if (doAnisoLoc) then
     nentries = 2*NDIM*NDIM + 1   !! 9 or 19 (=27-8) for 2D or 3D, respectively
  else
     nentries = 2*NDIM + 1        !! 3, 5, or 7 for 1D, 2D, or 3D
  end if

  !! Fully-supported magnetic diffusion would require a larger stencil, but we are
  !! only supporting MAGZ diffusion for now
  if (doMagLoc) then
     nentries = (2*NDIM**2 + 1)*gr_hypreNVars  !! magnetic diffusion requires a larger
                                               !! stencil to get coupling correct
  end if

  allocate(offsets(nentries,NDIM))

  !! Lower and upper Corner ID of each local leaf block
  allocate (gr_hypreLower(blockCount, MDIM))
  allocate (gr_hypreUpper(blockCount, MDIM))

  !! Periodicity
  allocate (hyprePeriodic(MDIM))

  !! Stores the refinement level of neighbor along each direction.
  allocate (gr_hypreNeghLevels(blockCount, 1:RIGHT_EDGE, 1:RIGHT_EDGE, 1:RIGHT_EDGE))
  allocate (myNeghLevels(blockCount, -1:1, -K2D:K2D, -K3D:K3D))

  allocate (gr_hypreSurrBlkSum(blockCount))


  gr_hypreRefineMAX = 0
  gr_hypreRefineMIN = 9999

  datasize = 0
  !!-----------------------------------------------------------------------
  !!     1.  Store lower corner ID, upper corner ID of local leaf blocks
  !!     2.  Compute max/min refinement levels on all leaf blocks.
  !!     3.  Store stride of all local leaf blocks.
  !!-----------------------------------------------------------------------
  do lb=1, blockCount
     blockID = blockList(lb)
     call Grid_getBlkCornerID(blockId, ilower(1:MDIM), stride)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)

     ilower(1:MDIM) =  ceiling(real(ilower(1:MDIM)) / real(stride(1:MDIM)))
     datasize  (1:MDIM)= max(blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM), datasize(1:MDIM))
     iupper(1:MDIM) = ilower(1:MDIM) + datasize (1:MDIM)
   !   print *, datasize, lb


     do i=1, NDIM
        gr_hypreLower(lb,i) =  ilower(NDIM-i+1)
        gr_hypreUpper(lb,i) =  iupper(NDIM-i+1)
     end do

     call Grid_getBlkRefineLevel(blockList(lb),lrefine(lb))
     gr_hypreRefineMAX = max(lrefine(lb), gr_hypreRefineMAX)
     gr_hypreRefineMIN = min(lrefine(lb), gr_hypreRefineMIN)

  end do

  do i=NDIM+1, MDIM
     gr_hypreLower(:,i) = 1
     gr_hypreUpper(:,i) = 1

  end do



  !! The max/min refinement levels could reside in different blocks.
  call mpi_allreduce (gr_hypreRefineMAX, gmax, 1, FLASH_INTEGER ,MPI_MAX, gr_meshComm, ierr)
  call mpi_allreduce (gr_hypreRefineMIN, gmin, 1, FLASH_INTEGER ,MPI_MIN, gr_meshComm, ierr)

  gr_hypreRefineMAX = gmax
  gr_hypreRefineMIN = gmin


  !!-----------------------------------------------------------------------
  !!     4.  Store the periodicicity of the grid
  !!-----------------------------------------------------------------------
  call Grid_getDomainBC(domainBC)
  periodic(IAXIS) = NXB * gr_nblockX * 2 ** (gr_hypreRefineMIN - 1)
  periodic(JAXIS) = NYB * gr_nblockY * 2 ** (gr_hypreRefineMIN - 1)
  periodic(KAXIS) = NZB * gr_nblockZ * 2 ** (gr_hypreRefineMIN - 1)
  do dir=IAXIS,NDIM
     if (domainBC(LOW, dir) /= PERIODIC .or. domainBC(HIGH,dir) /= PERIODIC) then
        periodic(dir) = 0
     else
        call Driver_abortFlash&
          ('Implicit HYPRE solvers do not yet support periodic boundary conditions in AMR.')
     end if
  end do
  do i=1, NDIM
     hyprePeriodic(i) = periodic(NDIM-i+1)
  end do
  do i=NDIM+1, MDIM
     hyprePeriodic(i) = 1
  end do

  !!-----------------------------------------------------------------------
  !!     5.  All blocks (box) at a refinement level forms a part.
  !!         NOTE: Total parts in UG would be 1.
  !!     6.  Only one variable to solve.
  !!-----------------------------------------------------------------------
  gr_hypreNParts = gr_hypreRefineMAX - gr_hypreRefineMIN + 1 !!
  part   = 0   !! part iterator


  !!-----------------------------------------------------------------------
  !!     7.  Create a HYPRE grid object with computed number of
  !!         parts and given dimension.
  !!-----------------------------------------------------------------------

  call HYPRE_SStructGridCreate(gr_meshComm, NDIM, gr_hypreNParts, gr_hypreGrid, ierr)


  !!-----------------------------------------------------------------------
  !!     9.  Each leaf block in FLASH is a box object (defined by its
  !!         extents) in HYPRE. Add the leaf blocks to their respective parts
  !!         (refinement level in FLASH).
  !!-----------------------------------------------------------------------
  do lb=1, blockCount
     part = lrefine(lb) - gr_hypreRefineMIN
     call HYPRE_SStructGridSetExtents(gr_hypreGrid, part, gr_hypreLower(lb,1:NDIM), gr_hypreUpper(lb,1:NDIM),ierr)
  end do

  !!-----------------------------------------------------------------------
  !!     10. We are solving for cell centered variables,
  !!         let HYPRE know that. Also, set number of variables per part. It
  !!         is possible to have more then one variable per part with
  !!         different variable types. Also, set periodicicity of HYPRE grid.
  !!-----------------------------------------------------------------------

  do part = 0, gr_hypreNParts-1
     call HYPRE_SStructGridSetVariables(gr_hypreGrid, part, gr_hypreNVars, &
          (/(HYPRE_SSTRUCT_VARIABLE_CELL, var=1,gr_hypreNVars)/) ,ierr)
     call HYPRE_SStructGridSetPeriodic(gr_hypreGrid, part, hyprePeriodic(1:NDIM), ierr)
     do i=1, NDIM
        hyprePeriodic(i) = hyprePeriodic(i) * 2
     end do
  end do

  !!-----------------------------------------------------------------------
  !!     11. Assemble HYPRE grid (Global call within HYPRE).
  !!-----------------------------------------------------------------------
  call HYPRE_SStructGridAssemble(gr_hypreGrid, ierr)


  !!-----------------------------------------------------------------------
  !!     12. Define the discretization stencil, we use standard central
  !!         differencing for diffusion operator, hence we get 3,5,7 point
  !!         stencil for 1D, 2D and 3D respectively.
  !!         9 and 19 point stencils for anisotropic diffusion (2D and 3D).
  !!----------------------------------------------------------------------
  if (doAnisoLoc) then
     ! HYPRE for anisotropic diffusion only supports 2D and 3D.
     ! This is meant to be used with multidimensional MHD.
     if (NDIM == 1) then
        call Driver_abortFlash&
          ('The HYPRE GridSolver for anisotropic diffusion is only available for multidimensional setups')
     endif
  endif

  !!-----------------------------------------------------------------------
  !!     13. Offsets provide relative positions in Matrix, this saves us
  !!         the effort of computing exact positions on global matrix,
  !!         transformation of offsets to Matrix is done implicitly by HYPRE.
  !!         NOTE:  These offsets are different from the order in the HYPRE
  !!                manual: because we use FORTRAN arrays, the indices
  !!                are reversed.
  !!----------------------------------------------------------------------

#if NDIM == 1
  offsets(1,1) =  0
  offsets(2,1) =  -1
  offsets(3,1) =  +1
  if (doMagLoc) then
     do var = 1, gr_hypreNVars - 1
        ent = 3*var + 1
        offsets(ent:ent+2,1) = offsets(1:3,1)
     enddo
  endif
#endif

#if NDIM == 2
  !! Isotropic diffusion (isotropic thermal conduction, radiation diffusion, etc.)
  !! i,j
  offsets(1,1) =  0
  offsets(1,2) =  0

  !! i-1, j
  offsets(2,1) =  0
  offsets(2,2) =  -1

  !! i+1, j
  offsets(3,1) =  0
  offsets(3,2) =  1

  !! i, j-1
  offsets(4,1) =  -1
  offsets(4,2) =  0

  !! i, j+1
  offsets(5,1) =  1
  offsets(5,2) =  0

  if (doAnisoLoc .or. doMagLoc) then
     !! Anisotropic diffusion; used for anisotropic
     !! thermal conduction along B-field lines in MHD
     !! Add corners to stencil
     !! i-1,j-1
     offsets(6,1) = -1
     offsets(6,2) = -1

     !! i+1,j-1
     offsets(7,1) = -1
     offsets(7,2) =  1

     !! i-1,j+1
     offsets(8,1) =  1
     offsets(8,2) = -1

     !! i+1,j+1
     offsets(9,1) =  1
     offsets(9,2) =  1
  endif

  if (doMagLoc) then
     !! Stencil indices for magnetic diffusion can get confusing.
     !! The spatial dependency is just like anisotropic thermal diffusion,
     !! and the B-component dependencies are as follows:
     !! Bx: 1-9
     !! By: 10-18
     !! Bz: 19-27
     do var = 1, gr_hypreNVars - 1
        ent = 9*var + 1
        offsets(ent:ent+8,1) = offsets(1:9,1)
        offsets(ent:ent+8,2) = offsets(1:9,2)
     enddo
  endif
#endif

#if NDIM == 3
  !! Isotropic diffusion
  !! i,j,k
  offsets(1,1) =  0
  offsets(1,2) =  0
  offsets(1,3) =  0

  !! i-1,j,k
  offsets(2,1) =  0
  offsets(2,2) =  0
  offsets(2,3) =  -1

  !! i+1,j,k
  offsets(3,1) =  0
  offsets(3,2) =  0
  offsets(3,3) =  1

  !! i,j-1,k
  offsets(4,1) =  0
  offsets(4,2) =  -1
  offsets(4,3) =  0

  !! i,j+1,k
  offsets(5,1) =  0
  offsets(5,2) =  1
  offsets(5,3) =  0

  if (.not. (doAnisoLoc .or. doMagLoc)) then
     !! Isotropic diffusion (add k-direction)
     !! i,j,k-1
     offsets(6,1) =  -1
     offsets(6,2) =  0
     offsets(6,3) =  0

     !! i,j,k+1
     offsets(7,1) =  1
     offsets(7,2) =  0
     offsets(7,3) =  0
  endif

  if (doAnisoLoc .or. doMagLoc) then
     !! Anisotropic diffusion; used for anisotropic
     !! i-1,j-1,k
     offsets(6,1) =  0
     offsets(6,2) = -1
     offsets(6,3) = -1

     !! i+1,j-1,k
     offsets(7,1) =  0
     offsets(7,2) = -1
     offsets(7,3) =  1

     !! i-1,j+1,k
     offsets(8,1) =  0
     offsets(8,2) =  1
     offsets(8,3) = -1

     !! i+1,j+1,k
     offsets(9,1) =  0
     offsets(9,2) =  1
     offsets(9,3) =  1

     !! i,j,k-1
     offsets(10,1) = -1
     offsets(10,2) =  0
     offsets(10,3) =  0

     !! i,j,k+1
     offsets(11,1) =  1
     offsets(11,2) =  0
     offsets(11,3) =  0

     !! i-1,j,k-1
     offsets(12,1) = -1
     offsets(12,2) =  0
     offsets(12,3) = -1

     !! i-1,j,k+1
     offsets(13,1) =  1
     offsets(13,2) =  0
     offsets(13,3) = -1

     !! i+1,j,k-1
     offsets(14,1) = -1
     offsets(14,2) =  0
     offsets(14,3) =  1

     !! i+1,j,k+1
     offsets(15,1) =  1
     offsets(15,2) =  0
     offsets(15,3) =  1

     !! i,j-1,k-1
     offsets(16,1) = -1
     offsets(16,2) = -1
     offsets(16,3) =  0

     !! i,j+1,k-1
     offsets(17,1) = -1
     offsets(17,2) =  1
     offsets(17,3) =  0

     !! i,j-1,k+1
     offsets(18,1) =  1
     offsets(18,2) = -1
     offsets(18,3) =  0

     !! i,j+1,k+1
     offsets(19,1) =  1
     offsets(19,2) =  1
     offsets(19,3) =  0
  endif

  if (doMagLoc) then
     !! Stencil indices for magnetic diffusion can get confusing.
     !! The spatial dependency is just like anisotropic thermal diffusion,
     !! and the B-component dependencies are as follows:
     !! Bx: 1-19
     !! By: 20-38
     !! Bz: 39-57
     do var = 1, gr_hypreNVars - 1
        ent = 19*var + 1
        offsets(ent:ent+18,1) = offsets(1:19,1)
        offsets(ent:ent+18,2) = offsets(1:19,2)
        offsets(ent:ent+18,3) = offsets(1:19,3)
     enddo
  endif
#endif


  !!-----------------------------------------------------------------------
  !!     14. Step done for pure convinience, by assigning specific numerical
  !!         values to offsets, we can easily refer to them later (as when
  !!         needed). In the single-variable case, var is just 0 for our problem.
  !!----------------------------------------------------------------------

  allocate(gr_hypreStencils(0:0))
  call HYPRE_SStructStencilCreate(NDIM, nentries, gr_hypreStencils(0), ierr)

  if (doMagLoc) then
     do var = 0, gr_hypreNVars - 1
        entBegin = var*(2*NDIM**2 + 1) + 1
        entEnd = entBegin + 2*NDIM**2
        do ent = entBegin, entEnd
           call HYPRE_SStructStencilSetEntry(gr_hypreStencils(0), ent-1, offsets(ent,1:NDIM), var, ierr)
        enddo
     enddo
  else
     var    = 0   !! var iterator.
     do ent = 1, nentries
        call HYPRE_SStructStencilSetEntry(gr_hypreStencils(0), ent-1, offsets(ent,1:NDIM), var, ierr)
     enddo
  endif

  deallocate(offsets)


  !!-----------------------------------------------------------------------
  !!     15. Create Graph object, a graph object is a catch all, it is used
  !!         for building up relations across parts, i.e., at fine-coarse
  !!         boundaries, these cannot be handled using normal stenciled objects.
  !!         NOTE: Not needed in UG.
  !!----------------------------------------------------------------------

  call HYPRE_SStructGraphCreate(gr_meshComm, gr_hypreGrid, gr_hypreGraph, ierr)

  !!-----------------------------------------------------------------------
  !!     16. HYPRE provides a variety of storage formats. Specific formats
  !!         support specific solvers. HYPRE_PARCSR supports most of the
  !!         solvers, especially PCG/AMG which we are interested in using.
  !!----------------------------------------------------------------------

  call HYPRE_SStructGraphSetObjectType(gr_hypreGraph,object_type, ierr)


  !!-----------------------------------------------------------------------
  !!     17. Associate a stencil with each part/variable. We use the same
  !!         stencil for all parts.
  !!----------------------------------------------------------------------
  do part = 0, gr_hypreNParts-1
     if (doMagLoc) then
        do var = 0, gr_hypreNVars - 1
           call HYPRE_SStructGraphSetStencil(gr_hypreGraph, part, var, gr_hypreStencils(0), ierr)
        end do
     else
        var = 0
        call HYPRE_SStructGraphSetStencil(gr_hypreGraph, part, var, gr_hypreStencils(0), ierr)
     endif
  end do


  !!-----------------------------------------------------------------------
  !!     18. Creating graphs, done if and only if we are using PARAMESH
  !!         and gr_hypreNParts > 1. Which ensure we have a fine-coasrse
  !!         interface.
  !!----------------------------------------------------------------------


  gr_hypreNeghLevels = -1
  myNeghLevels = -1

  if (gr_hypreNParts > 1) then
     !!-----------------------------------------------------------------------
     !!     19. This entire step is devoted to computing the refinement
     !!         levels (i.e HYPRE part number) of our neighbors. The process is
     !!         a bit warped as we need off processor information.
     !!         NOTE: i)  A dependency on PARAMESH is built into the system, as a
     !!                    tradeoff we avoid off processor communication.
     !!               ii) Some block information might be cached by PARAMESH depending
     !!                   on last performed operation.
     !!               iii)We store this information locally.
     !!----------------------------------------------------------------------
#if (0)
     allCenters = 2**NDIM
     do lb=1, blockCount
         ! if (lb==66)then
         !    print *, 'this one'
         ! endif
        blockID = blockList(lb)
        call gr_findAllNeghID(blockID, gr_hypreSurrBlkSum(lb))
        do k = LEFT_EDGE , LEFT_EDGE+K3D*(RIGHT_EDGE-1)
           do j = LEFT_EDGE , LEFT_EDGE+K2D*(RIGHT_EDGE-1)
              do i = LEFT_EDGE , RIGHT_EDGE
                 if (allCenters /= i*j*k) then
                    numNegh = gr_hypreSurrBlkSum(lb) % regionInfo(i,j,k) % numNegh
                    do eachNegh = 1, numNegh
                       neghBlkProc(BLKNO:PROCNO) = gr_hypreSurrBlkSum(lb) % regionInfo(i,j,k) % details(BLKNO:PROCNO,eachNegh)
                       if (neghBlkProc (PROCNO) .EQ. gr_meshMe) then
                          call Grid_getBlkRefineLevel(neghBlkProc(BLKNO),level)
                       else
                          !! Search for cached blocks
                          neghBlk = -1
                          call gr_getBlkHandle(neghBlkProc(BLKNO), neghBlkProc(PROCNO), neghBlk)

                          if (neghBlk == -1) then !! information is not locally cached.
                             negh_prop(:) = surr_blks(:,i,j,k,blockID)
                             !! piece of code extracted from gr_findAllNeghID.F90
                             if (negh_prop(BLKNO) == NONEXISTENT) then
                                !(Assumes NONEXISTENT is equal to -1).
                                !! If this query returns NONEXISTENT, that means that the
                                !! the neighbor is at a lower resolution.
                                level = lrefine(lb) - 1
                             else if (negh_prop(TYPENO) == PARENT_BLK) then
                                !! PARENT_BLK indicates that there may be more than one
                                !! block in the neighborhood here, and they will be
                                !! at a higher resolution.
                                level = lrefine(lb) + 1
                             else if (negh_prop(TYPENO) == LEAF) then
                                !! This is the situation when the neighbor is at the
                                !! same level of resulution. There is only one neighbor
                                !! very simply found.
                                level = lrefine(lb)
                             else
                                call Driver_abortFlash("unable to find negh")
                             end if
                          else
                             !! information is locally cached.
                             call Grid_getBlkRefineLevel(neghBlk,level)
                          end if
                       end if
                       gr_hypreNeghLevels(lb,i,j,k) = level
                     ! if (lb==66)then
                     !    print *, 'this one'
                     ! endif
                    end do
                 end if
              end do
           end do
        end do
     end do
#endif

     !! Stores the refinement level of neighbor along each direction.
     do lb=1, blockCount
        blockID = blockList(lb)
        call gr_findAllNeghID(blockID, gr_hypreSurrBlkSum(lb))
        call Grid_getBlkNeighLevels(blockID,myNeghLevels(lb,:,:,:))
        gr_hypreNeghLevels(lb,1:RIGHT_EDGE,1:1+K2D*2,1:1+K3D*2) = myNeghLevels(lb,-1:1,-K2D:K2D,-K3D:K3D)
     end do

     !!-----------------------------------------------------------------------
     !!     20. Using the magic of HYPRE graph object each cell in the fine
     !!         coarse boundary or part boundary is associated with its neighbor.
     !!         NOTE: a)Building in a dependency on PARAMESH as Grid_getBlkCornerID
     !!                 can provide information on off-processor blocks.
     !!               b)The graph is done both ways from fine->coarse and
     !!                 coarse to fine.
     !!               c)The process is repeated one side at a time.
     !!----------------------------------------------------------------------

     do lb=1, blockCount

        blockID = blockList(lb)

        call Grid_getBlkCornerID(blockId, mylower(1:MDIM), stride)

        part = lrefine(lb) - gr_hypreRefineMIN

        !! BUGFIX 2013-01-07 - KW
        !! For a given cell, the order in which graph entries from that cell are added
        !! here must match the order in which they are given values!
        !! Cf. gr_hypreCreateMatrix.
      !   call gr_hypreAddGraph(66, 87, 1, 3, datasize, (/81,1,1/), (/2,2,2/))
      !   exit
        if (doMagLoc) then
           do eqn=0, gr_hypreNVars-1
              do iface = 1, 2*NDIM
                 call gr_hypreAddGraph (lb, blockID, part, iface, datasize, mylower,stride,eqn,gr_hypreNVars,doMagLoc)
              end do

#if NDIM >= 2
              do iface = 1, 2*NDIM
                 call gr_hypreAddGraphTrans (lb, blockID, part, iface, datasize, mylower,stride,eqn,gr_hypreNVars,doMagLoc)
              end do

              !! Add graph entries to edges where needed
              !! In 2D, edges become corners.
              do iedge = 1, 2*NDIM*(NDIM-1)
                 call gr_hypreAddGraphToEdge(lb,blockID,part,iedge,datasize,mylower,stride,eqn,gr_hypreNVars,doMagLoc)
              end do
#endif
           end do
        else
           do iface = 1, 2*NDIM
              call gr_hypreAddGraph (lb, blockID, part, iface, datasize, mylower,stride)
           end do

           !! Add graph entries to edges where needed (anisotropic only)
           !! In 2D, edges become corners.
           if (doAnisoLoc) then
              do iedge = 1, 2*NDIM*(NDIM-1)
                 call gr_hypreAddGraphToEdge (lb, blockID, part, iedge, datasize, mylower, stride)
              end do
           end if
        end if

!!$        call gr_hypreAddGraph (lb, blockID, part, ILO_FACE, datasize, mylower,stride)
!!$        call gr_hypreAddGraph (lb, blockID, part, IHI_FACE, datasize, mylower,stride)
!!$        call gr_hypreAddGraph (lb, blockID, part, JLO_FACE, datasize, mylower,stride)
!!$        call gr_hypreAddGraph (lb, blockID, part, JHI_FACE, datasize, mylower,stride)
!!$        call gr_hypreAddGraph (lb, blockID, part, KLO_FACE, datasize, mylower,stride)
!!$        call gr_hypreAddGraph (lb, blockID, part, KHI_FACE, datasize, mylower,stride)


     end do !! block loop
  else
     !! PARAMESH in UG mode
     gr_hypreNeghLevels = gr_hypreRefineMIN !! which is same as gr_lrefineMAX
  end if !! nparts > 1
  deallocate(myNeghLevels)


  !!-----------------------------------------------------------------------
  !!     21. Assemble the hYPRE graph object
  !!-----------------------------------------------------------------------
  call HYPRE_SStructGraphAssemble(gr_hypreGraph, ierr)

  !!-----------------------------------------------------------------------
  !!     22. Create empty matrix,vector objects.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixCreate(gr_meshComm, gr_hypreGraph, gr_hypreMatA, ierr)
  call HYPRE_SStructVectorCreate(gr_meshComm, gr_hypreGrid,  gr_hypreVecB, ierr)
  call HYPRE_SStructVectorCreate(gr_meshComm, gr_hypreGrid,  gr_hypreVecX, ierr)


  !!-----------------------------------------------------------------------
  !!     23. Set storage format type.
  !!         As stated before, this format supports PCG/AMG.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixSetObjectTyp(gr_hypreMatA, object_type, ierr)
  call HYPRE_SStructVectorSetObjectTyp(gr_hypreVecB, object_type, ierr)
  call HYPRE_SStructVectorSetObjectTyp(gr_hypreVecX, object_type, ierr)


  !!-----------------------------------------------------------------------
  !!     24. HYPRE allocates memory for objects.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixInitialize(gr_hypreMatA, ierr)
  call HYPRE_SStructVectorInitialize(gr_hypreVecB, ierr)
  call HYPRE_SStructVectorInitialize(gr_hypreVecX, ierr)

  call Timers_stop("gr_hypreSetupGrid")

  return

end subroutine gr_hypreSetupGrid
