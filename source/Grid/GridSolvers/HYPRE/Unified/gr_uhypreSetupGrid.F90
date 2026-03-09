!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_uhypreSetupGrid
!!
!!  NAME
!!
!!   gr_uhypreSetupGrid
!!
!!  SYNOPSIS
!!
!!  call gr_uhypreSetupGrid(integer(IN)  :: blockCount,
!!                         integer(IN), dimension(blockCount) :: blockList,
!!                OPTIONAL,integer(IN)  :: nvars,
!!                OPTIONAL,logical(IN)  :: doAniso)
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
!!   Typically called from gr_uhypreGridStatus, which detects when
!!   re-setup is necessary in a running simulation.
!!
!!   Arrays gr_hypreNeghLevels and gr_hypreSurrBlkSum are allocated and
!!   defined to stores the refinement levels of neighbor blocks and
!!   surrounding block summary info. Arrays gr_hypreLower and gr_hypreUpper
!!   store lower and upper indices for each direction for inner cells of
!!   each block. (These indices are specific to the HYPRE part to which
!!   a block belongs based on its refinement level.)
!!
!!   Some other global info is stored in module variables of gr_uhypreData,
!!   like gr_hypreRefineMAX, gr_hypreRefineMIN, gr_hypreNParts, etc.
!!
!! SEE ALSO
!!
!!  gr_uhypreGridStatus
!!
!!***

subroutine gr_uhypreSetupGrid (blockCount, blockList, Solution)

#include "Flash.h"
  use Grid_interface,   ONLY : Grid_getBlkIndexLimits, &
       Grid_getBlkCornerID, Grid_getBlkRefineLevel

  use gr_uhypreData,     ONLY : HypreSolution

  use Grid_data,        ONLY : gr_meshComm, gr_meshMe

  use Driver_interface, ONLY : Driver_abortFlash

  use Timers_interface, ONLY : Timers_start, Timers_stop

  use gr_interface,     ONLY : gr_findAllNeghID, gr_getBlkHandle
#ifdef FLASH_GRID_PARAMESH
  use tree,             ONLY:  surr_blks, lrefine_max
#endif

  use gr_interfaceTypeDecl, ONLY: AllBlockRegions_t

  use gr_uhypreParamesh
  implicit none

#include "constants.h"
#include "UHYPRE.h"
#include "HYPREf.h"
#include "Flash_mpi.h"

  integer,                      intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  type(HypreSolution), intent(inout) :: Solution

  integer, allocatable :: offsets(:,:)
  integer :: nentries
  integer :: datasize(MDIM)
  integer :: lb, blockID
  integer :: ilower(MDIM), iupper(MDIM), to_index(MDIM), from_index(MDIM)
  integer :: mylower(MDIM)
  integer :: stride (MDIM)
  integer :: part
  integer :: object_type
  integer :: ent, var, i,j,k, eachNegh, ii, jj,l,m, var2
  integer :: ierr, numNegh
  integer, dimension(2,MDIM) :: blkLimitsGC, blkLimits
  integer :: lrefine(blockCount), gmax, gmin
  logical :: doAnisoLoc
  logical :: doViscLoc

  integer, dimension(BLKNO:PROCNO) :: neghBlkProc
  integer ::neghBlk

  integer :: allCenters, iface
  integer :: graph2part, level
  integer :: iedge

  integer,dimension(BLKNO:TYPENO) :: negh_prop
  type (AllBlockRegions_t), allocatable :: SurrBlkSum(:)

  integer, dimension(3,3,3,3,2) :: mbz !box bounds by zone
  integer, dimension(3,3,3,3,2) :: mnz !region in neighbor level mask that can be ignored for each zone
  integer, dimension(3,2) :: mz
  integer, dimension(3,2) :: mn
  integer, dimension(3,2) :: mb

  integer :: nDim
  integer :: fromPart, toPart
  integer, dimension(3) :: fromIndex, toIndex

  integer :: izone, jzone, kzone
  logical :: lExternal(3,2)
  integer, dimension(3,2-K2D:2+K2D,2-K3D:2+K3D) :: nlvls
  integer, dimension(3) :: ioff
  integer, dimension(solution%mc%nvars, solution%mc%nvars) :: ngraph
  integer, dimension(:,:,:,:), allocatable :: ipos
  integer, dimension(:,:,:), allocatable :: ipart
  integer :: maxgraphs
  integer, dimension(MDIM) :: periodic_offset
  integer, dimension(2,MDIM) :: domainBC
  integer :: fromVar, toVar
  integer :: dim, edge
#ifndef FLASH_GRID_PARAMESH
  integer :: lrefine_max = 1
#endif
  integer :: offset, nvars
  !! Do nothing, if grid already setup, just return.

  call Timers_start("gr_uhypreSetupGrid")

  nDim=Solution%MC%nDim
  nvars=solution%nvars
  
  if (Solution%solverType == HYPRE_SPLIT) then     
     object_type = HYPRE_SSTRUCT
  else
     object_type = HYPRE_PARCSR
  end if
  


  !! Lower and upper Corner ID of each local leaf block
  allocate (Solution%blockBounds(MDIM,2,blockCount))

  !! Stores the refinement level of neighbor along each direction.
  allocate (Solution%neghLevels(1:3, 2-K2D:2+K2D, 2-K3D:2+K3D,blockCount))

  ! Stores the part number
  allocate(Solution%part(blockCount))

  ! Flag that determines whether block boundary coincides with domain boundary
  allocate(Solution%lExternal(MDIM,2,blockCount))
  


  Solution%refineMax = 0
  Solution%refineMin = 9999
  Solution%lExternal = .false.

  datasize = 0

  call Grid_getGlobalIndexLimits(periodic_offset) !Get global extent
  call Grid_getDomainBC(domainBC)

  !!-----------------------------------------------------------------------
  !!     1.  Store lower corner ID, upper corner ID of local leaf blocks
  !!     2.  Compute max/min refinement levels on all leaf blocks.
  !!     3.  Store stride of all local leaf blocks.
  !!-----------------------------------------------------------------------
  do lb=1, blockCount
     blockID = blockList(lb)
     call Grid_getBlkCornerID(blockId, ilower(1:MDIM), stride)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
     call Grid_getBlkRefineLevel(blockList(lb),lrefine(lb))
!     ilower(1:MDIM) =  ceiling(real(ilower(1:MDIM)) / real(stride(1:MDIM)))

     ilower(1:MDIM) = (ilower(1:MDIM)-1)/stride(1:MDIM) + 1 ! This seems a more efficient way to do this

     datasize  (1:MDIM)= max(blkLimits(HIGH,1:MDIM)-blkLimits(LOW,1:MDIM), datasize(1:MDIM)) !Not sure why we are taking the max over 
     iupper(1:MDIM) = ilower(1:MDIM) + datasize (1:MDIM)

     Solution%blockBounds(1:nDim,1,lb) =  ilower(1:nDim) !nDim-i+1) !< Why are the dimensions inverted here?
     Solution%blockBounds(1:nDim,2,lb) =  iupper(1:nDim) !nDim-i+1)
     Solution%lExternal(1:nDim,1,lb) = ilower(1:nDim) == 1 .and. domainBC(1,1:NDIM) /= PERIODIC
     Solution%lExternal(1:nDim,2,lb) = iupper(1:nDim) == periodic_offset(1:nDim)/2**(lrefine_max-1)*2**(lrefine(lb)-1) .and. &
                                       domainBC(2,1:NDIM) /= PERIODIC

     
     Solution%refineMax = max(lrefine(lb), Solution%refineMax)
     Solution%refineMin = min(lrefine(lb), Solution%refineMin)

  end do

  Solution%blockBounds(nDim+1:MDIM,:,:) = 1

  !! The max/min refinement levels could reside in different blocks.
  call mpi_allreduce (MPI_IN_PLACE, Solution%refineMax, 1, FLASH_INTEGER ,MPI_MAX, gr_meshComm, ierr)
  call mpi_allreduce (MPI_IN_PLACE, Solution%refineMin, 1, FLASH_INTEGER ,MPI_MIN, gr_meshComm, ierr)

  !!-----------------------------------------------------------------------
  !!     4.  All neighbors at same refinement level in UG.
  !!-----------------------------------------------------------------------



  !!-----------------------------------------------------------------------
  !!     5.  All blocks (box) at a refinement level forms a part.
  !!         NOTE: Total parts in UG would be 1.
  !!     6.  Only one variable to solve.
  !!-----------------------------------------------------------------------
  Solution%nParts = Solution%refineMax - Solution%refineMin + 1 !!
  !!-----------------------------------------------------------------------
  !!     7.  Create a HYPRE grid object with computed number of
  !!         parts and given dimension.
  !!-----------------------------------------------------------------------

  call HYPRE_SStructGridCreate(gr_meshComm, nDim, Solution%nParts, Solution%grid, ierr)


  !!-----------------------------------------------------------------------
  !!     9.  Each leaf block in FLASH is a box object (defined by its
  !!         extents) in HYPRE. Add the leaf blocks to their respective parts
  !!         (refinement level in FLASH).
  !!-----------------------------------------------------------------------
  do lb=1, blockCount
     Solution%part(lb)=lrefine(lb) - Solution%refineMin
     call HYPRE_SStructGridSetExtents(Solution%grid, Solution%part(lb), Solution%blockBounds(1:nDim,1,lb),&
                                      Solution%blockBounds(1:nDim,2,lb),ierr)
  end do

  !!-----------------------------------------------------------------------
  !!     10. We are solving for cell centered variables,
  !!         let HYPRE know that. Also, set number of variables per part. It
  !!         is possible to have more then one variable per part with
  !!         different variable types.
  !!-----------------------------------------------------------------------




  
  where(domainBC(LOW,1:NDIM) /= PERIODIC .or. domainBC(HIGH,1:nDIM) /= PERIODIC) periodic_offset(1:NDIM)=0
  
  ! Go from refine_max (corresponding to level of periodic_offset) to part 0 of solve
  periodic_offset=periodic_offset/2**(lrefine_max-Solution%refineMin) !
  allocate(solution%periodic_offset(nDim,0:Solution%nParts-1))



  do part = 0, Solution%nParts-1
     call HYPRE_SStructGridSetVariables(Solution%grid, part, Solution%nVars, (/(HYPRE_SSTRUCT_VARIABLE_CELL, &
                                        var=1,Solution%nVars)/) ,ierr)
     !!-----------------------------------------------------------------------
     !!     10. Set the periodicicity for HYPRE grid
     !!-----------------------------------------------------------------------
     call HYPRE_SStructGridSetPeriodic(Solution%grid, part, periodic_offset(1:nDIm), ierr)
     Solution%periodic_offset(1:nDim,part)=periodic_offset(1:nDim)
     periodic_offset=periodic_offset*2     
  end do


!  if (Solution%nParts

  !!-----------------------------------------------------------------------
  !!     11. Assemble HYPRE grid (Global call within HYPRE).
  !!-----------------------------------------------------------------------
  call HYPRE_SStructGridAssemble(Solution%grid, ierr)



  !!-----------------------------------------------------------------------
  !!     15. Create Graph object, a graph object is a catch all, it is used
  !!         for building up relations across parts, i.e., at fine-coarse
  !!         boundaries, these cannot be handled using normal stenciled objects.
  !!         NOTE: Not needed in UG.
  !!----------------------------------------------------------------------

  call HYPRE_SStructGraphCreate(gr_meshComm, Solution%grid, Solution%graph, ierr)


  !!-----------------------------------------------------------------------
  !!     16. HYPRE provides a variety of storage formats. Specific formats
  !!         support specific solvers. HYPRE_PARCSR supports most of the
  !!         solvers, especially PCG/AMG which we are interested in using.
  !!----------------------------------------------------------------------

  call HYPRE_SStructGraphSetObjectType(Solution%graph,object_type, ierr)



  !!-----------------------------------------------------------------------
  !!     17. Associate a stencil with each part/variable. We use the same
  !!         stencil for all parts.
  !!----------------------------------------------------------------------
  do part = 1, Solution%nParts
     do var = 1, Solution%nVars
        call HYPRE_SStructGraphSetStencil(Solution%graph, part-1, var-1, Solution%stencil(var), ierr)
     end do
  end do


  !!-----------------------------------------------------------------------
  !!     18. Creating graphs, done if and only if we are using PARAMESH
  !!         and Solution%nParts > 1. Which ensure we have a fine-coasrse
  !!         interface.
  !!----------------------------------------------------------------------


#ifdef FLASH_GRID_PARAMESH

  Solution%neghLevels = 0

  if (Solution%nParts > 1) then
        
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


     allocate (surrBlkSum(blockCount))
     allCenters = 2**nDim
     do lb=1, blockCount
        blockID = blockList(lb)
        call gr_findAllNeghID(blockID, SurrBlkSum(lb))
        do k = LEFT_EDGE , LEFT_EDGE+K3D*(RIGHT_EDGE-1)
           do j = LEFT_EDGE , LEFT_EDGE+K2D*(RIGHT_EDGE-1)
              do i = LEFT_EDGE , RIGHT_EDGE
                 if (allCenters /= i*j*k) then
                    numNegh = SurrBlkSum(lb) % regionInfo(i,j,k) % numNegh
                    if (numNegh == 0) level = lrefine(lb)
                    do eachNegh = 1, numNegh
                       neghBlkProc(BLKNO:PROCNO) = SurrBlkSum(lb) % regionInfo(i,j,k) % details(BLKNO:PROCNO,eachNegh)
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
                    end do
                 else
                    level = lrefine(lb)
                 end if
                 Solution%neghLevels(i,j+(1-K2D),k+(1-K3D),lb) = level
              end do
           end do
        end do
        ! Now we need to apply non-periodic boundary conditions to the neighbor levels
        do dim=1,NDIM       
           do edge=1,2
!              if (domainBC(edge,dim) == PERIODIC) cycle
              if (.not. Solution%lExternal(dim,edge,lb)) cycle
              ! Our grid has a non-periodic boundary so copy neghlevels for image zones
              if (dim==1 .and. edge==1) Solution%neghlevels(1,:,:,lb)=Solution%neghlevels(2,:,:,lb)
              if (dim==1 .and. edge==2) Solution%neghlevels(3,:,:,lb)=Solution%neghlevels(2,:,:,lb)
              if (dim==2 .and. edge==1) Solution%neghlevels(:,1,:,lb)=Solution%neghlevels(:,2,:,lb)
              if (dim==2 .and. edge==2) Solution%neghlevels(:,3,:,lb)=Solution%neghlevels(:,2,:,lb)
              if (dim==3 .and. edge==1) Solution%neghlevels(:,:,1,lb)=Solution%neghlevels(:,:,2,lb)
              if (dim==3 .and. edge==2) Solution%neghlevels(:,:,3,lb)=Solution%neghlevels(:,:,2,lb)
           end do
        end do
        
     end do
     deallocate (surrBlkSum)

     !!-----------------------------------------------------------------------
     !!     20. Using the magic of HYPRE graph object each cell in the fine
     !!         coarse boundary or part boundary is associated with its neighbor.
     !!         
     !!----------------------------------------------------------------------


     maxgraphs=Solution%MC%maxgraphs
     allocate(ipos(nvars,nvars,maxgraphs,3))
     allocate(ipart(nvars,nvars,maxgraphs))
     ipos=0

     do lb=1, blockCount

        blockID = blockList(lb)
        if (all(Solution%neghlevels(:,:,:,lb) == Solution%neghLevels(2,2,2,lb))) cycle  !There won't be any graph entries to worry about since the neigboring blocks are on the same level

        mb=Solution%blockBounds(:,:,lb)
        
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
        mbz=spread(spread(spread(mb,1,3),1,3),1,3) !Start with everybody having the whole grid
        mb(1:NDIM,1)=mb(1:NDIM,1)-1
        mb(1:NDIM,2)=mb(1:NDIM,2)+1        
        mbz(1,:,:,1,:)=mb(1,1) !Restrict i-index for any izone=1 to just the lower i-bound
        mbz(3,:,:,1,:)=mb(1,2) !Restrict i-index for any izone=3 to just the upper i-bound
        mbz(:,1,:,2,:)=mb(2,1) !etc...
        mbz(:,3,:,2,:)=mb(2,2)
        mbz(:,:,1,3,:)=mb(3,1)
        mbz(:,:,3,3,:)=mb(3,2)

        ! We also need to create arrays to determine which regions of the block neighbor's neighboir level array should not be applied to an individual cell's neighbor level array
        mnz(:,:,:,1:nDim,1)=1 !Start with assuming that everything will be zeroed out 
        mnz(:,:,:,1:nDim,2)=3
        mnz(:,:,:,nDim+1:3,:)=2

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

                 ! Check if we are in the middle zone of a block and if so, there should be no graph entries
                 if (izone==2 .and. jzone==2 .and. kzone==2) cycle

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



                 ! Check if we need to add any graph entries
                 if (all(nlvls==0)) cycle !There won't be any graph entries to worry about even if near a block boundary since the neigboring blocks are on the same level


!                 isGhost=.false.
!                 DO dim=1,NDIM
!                    do edge=1,2
!                       if (lExternal(dim,edge) .and. domainBC(edge,dim) /= PERIODIC) isGhost(dim,edge)=.true. ! This will make sure the proper graph entries are created
!                    end do
!                 end do
                 

                 ! Now we need to loop over cells in the current zone to get/set graph entries

                 mz=mbz(izone,jzone,kzone,:,:) !Get the block bounds for current zone


                 ! Loop over cells within current zone of block
                 do k=mz(3,1),mz(3,2)                          
                    do j=mz(2,1),mz(2,2)
                       do i=mz(1,1),mz(1,2)
                          fromIndex=(/i,j,k/)
                          ioff=modulo(fromIndex-1,2) !Relative displacement to possible parent zone
                          call getGraphEntries(Solution%MC, nlvls, ioff, ngraph, ipos, ipart, lExternal)  !Now these graph entries wouldn't normally change within a zone except that the 'ioff' is changing
                          do var=1,Solution%nVars
                             do var2=1,Solution%nVars
                                do l=1,ngraph(var,var2)
                                   select case (ipart(var,var2,l))
                                   case(-1)
                                      toIndex=(fromIndex-1)/2 + 1 + ipos(var,var2,l,:)
                                   case(0)
                                      toIndex=fromIndex+ipos(var,var2,l,:)
                                   case(1)
                                      toIndex=(fromIndex-1)*2 + 1 + ipos(var,var2,l,:)
                                   end select
                                   
                                   toPart=fromPart+ipart(var,var2,l)
                                   
                                   ! This may not be necessary due to sstruct_set_periodic though it is unclear whether periodic indexing is applied to just stencil - or stencil+graph entries
                                   do m=1,nDim
                                      if (solution%periodic_offset(m,toPart) /= 0) then
                                         toIndex(m)=modulo(toIndex(m)-1,solution%periodic_offset(m,toPart))+1  !The only way for an index to be outside of the globalMX is if the zone is against the boundary and lExternal in the outward direction is still false.
                                      end if
                                   end do
                                   
                                   
!                                   write(*,'(A,2I2,A4,2I2,A4,3I4,A7,3I4,A7,3I4,A3)') 'Connecting ', frompart, var, ' -> ', topart, var2,' | [', fromindex, '  ] | [', &
!                                        toindex, '  ] - [',ipos(1,1,l,:),'  ]'


                                   call HYPRE_SStructGraphAddEntries(Solution%graph, frompart, fromIndex(1:nDim), &
                                        var-1, toPart, toIndex(1:nDim),var2-1, ierr)
                                end do
                             end do
                          end do
                       end do
                    end do
                 end do
              end do
           end do
        end do
        

     end do
     deallocate(ipos,ipart)
  else
     !! PARAMESH in UG mode
     Solution%neghLevels = Solution%refineMin !! which is same as gr_lrefineMAX
  end if !! nparts > 1

#else
  Solution%neghLevels = Solution%refineMin
#endif

  !!-----------------------------------------------------------------------
  !!     21. Assemble the hYPRE graph object
  !!-----------------------------------------------------------------------
  call HYPRE_SStructGraphAssemble(Solution%graph, ierr)

  !!-----------------------------------------------------------------------
  !!     22. Create empty matrix,vector objects.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixCreate(gr_meshComm, Solution%graph, Solution%matA, ierr)
  call HYPRE_SStructVectorCreate(gr_meshComm, Solution%grid,  Solution%VecB, ierr)
  call HYPRE_SStructVectorCreate(gr_meshComm, Solution%grid,  Solution%VecX, ierr)


  !!-----------------------------------------------------------------------
  !!     23. Set storage format type.
  !!         As stated before, this format supports PCG/AMG.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixSetObjectTyp(Solution%matA, object_type, ierr)
  call HYPRE_SStructVectorSetObjectTyp(Solution%VecB, object_type, ierr)
  call HYPRE_SStructVectorSetObjectTyp(Solution%VecX, object_type, ierr)


  !!-----------------------------------------------------------------------
  !!     24. HYPRE allocates memory for objects.
  !!-----------------------------------------------------------------------
  call HYPRE_SStructMatrixInitialize(Solution%matA, ierr)
  call HYPRE_SStructVectorInitialize(Solution%VecB, ierr)
  call HYPRE_SStructVectorInitialize(Solution%VecX, ierr)

  Solution%gridIsSetup = .true.

  call Timers_stop("gr_uhypreSetupGrid")


end subroutine gr_uhypreSetupGrid
