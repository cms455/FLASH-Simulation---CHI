!!****if* source/Grid/GridSolvers/HYPRE/paramesh/gr_hypreAddGraphToEdge
!!
!!  NAME 
!!
!!    gr_hypreAddGraphToEdge
!!
!!  SYNOPSIS
!!
!!    call gr_hypreAddGraphToEdge(         integer(IN) :: blockHandle,
!!                                   integer(IN) :: direction,
!!                                   integer(IN) :: blockID,
!!                                   integer(IN) :: blkPartNo,
!!                                   integer(IN) :: datasize(MDIM),
!!                                   integer(IN) :: CornerID(MDIM),
!!                                   integer(IN) :: blkStride(MDIM),
!!                          OPTIONAL,integer(IN) :: firstHypreVar,
!!                          OPTIONAL,integer(IN) :: numVars,
!!                          OPTIONAL,logical(IN) :: doMag)
!!
!!
!!  DESCRIPTION 
!!    This routine handles addition of Graphs (fine-coarse boundaries) across a
!!    a particular edge (or corner if in 2D).
!! 
!!
!! ARGUMENTS
!!   blockHandle    : Local blockID (within a processor, i.e blockHandle = 1 ... blockCount).
!!   direction      : edge on which Graph objects are to be constructed.
!!   blockID        : Global blockID i.e blockList(blockHandle).
!!   blkPartNo      : HYPRE part to which this particular block (leaf) belongs to.
!!   datasize       : No of cells in X,Y,Z direction (i.e NXB, NYB, NZB).
!!   CornerID       : block CornerID.
!!   blkStride      : block Stride.
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES:
!!
!!   Uses HYPRE library.  
!!
!!***


subroutine gr_hypreAddGraphToEdge (blockHandle, blockID, blkPartNo, direction, datasize, CornerID, blkStride, &
     firstHypreVar, numVars, doMag)
  
  
  
  use Grid_interface,   ONLY : Grid_getBlkIndexLimits, Grid_getBlkCornerID, Grid_getBlkBC
  
  use gr_hypreData,     ONLY : gr_hypreLower, gr_hypreUpper, gr_hypreVecX, &
                               gr_hypreVecB, gr_hypreMatA, gr_hypreGraph, gr_hypreNParts, &
                               gr_hypreGrid, gr_hypreRefineMIN, gr_hypreRefineMAX, gr_hypreNeghLevels, &
                               gr_hypreSolverType, gr_hypreSurrBlkSum
  
  use Grid_data,        ONLY : gr_meshComm, gr_meshMe, gr_nblockx, gr_nblocky, gr_nblockz 

  use gr_interfaceTypeDecl
  use gr_interface,     ONLY : gr_findAllNeghID, gr_getBlkHandle  
  use tree,             ONLY:  surr_blks, lrefine_max 
  
  
#include "Flash_mpi_implicitNone.fh"
  
#include "Flash.h"
#include "constants.h"   
#include "HYPREf.h"   
  
  integer, intent(IN) :: blockHandle
  integer, intent(IN) :: direction
  integer, intent(IN) :: blockID   
  integer, intent(IN) :: blkPartNo
  integer, intent(IN) :: datasize(MDIM)
  integer, intent(IN) :: CornerID(MDIM)
  integer, intent(IN) :: blkStride(MDIM)
  integer, intent(IN),OPTIONAL :: firstHypreVar, numVars
  logical, intent(IN),OPTIONAL :: doMag


  integer, dimension(MDIM) :: BoxLow, BoxHigh
  integer, dimension(MDIM) :: from_index, to_index
  integer, dimension(MDIM) :: neghStride
  integer, dimension(MDIM) :: ilower, iupper   
  integer :: i,j,k, ii, jj, blkNumNegh
  integer :: GraphDirection, SecondDirection, ThirdDirection
  integer :: eachNegh, ierr, neghRefineLevel, neghPartNo
  integer :: fvar, nvars, var
  logical :: doMagLoc
  integer :: flash_idir, flash_jdir, flash_kdir, hypre_idir, hypre_jdir, hypre_kdir
  integer :: myNeghPartNo(19), neghIndex, lowerOffset, upperOffset
  logical :: GraphFaceLo, SecondFaceLo

  integer, dimension(2,MDIM) :: faces, onBoundary
  integer, dimension(MDIM) :: nblocks
  integer :: graphFaceBC
  integer :: secondFaceBC

  if (present(firstHypreVar)) then
     fvar = firstHypreVar
  else
     fvar = 0
  end if
  if (present(numVars)) then
     nvars = numVars
  else
     nvars = 1
  end if
  if (fvar == 0 .and. nvars == 1) var = 0 

  if (present(doMag)) then
     doMagLoc = doMag
  else
     doMagLoc = .false.
  end if 

  !! Using this to make sure we get periodic boundaries correct
  call Grid_getBlkBC (blockID, faces, onBoundary)     
  nblocks(1:3) = (/gr_nblockx, gr_nblocky, gr_nblockz/)  
  
  !! Get neighbor part numbers if the neighbor exists
  !! If neighbor does not exist, set neighbor part number to block part number
  !! Do nothing if all relevant neighbor part numbers equal the block part number
  myNeghPartNo(:) = blkPartNo
  select case(direction)
  case(1)   !! i lower, j lower
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(2) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,LEFT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(6) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,LEFT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,LEFT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(4) = gr_hypreNeghLevels(blockHandle,1+K1D,LEFT_EDGE,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(2) == blkPartNo .and. myNeghPartNo(6) == blkPartNo .and. myNeghPartNo(4) == blkPartNo) return
  case(2)   !! i upper, j lower
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(3) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,LEFT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(7) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,LEFT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,LEFT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(4) = gr_hypreNeghLevels(blockHandle,1+K1D,LEFT_EDGE,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(3) == blkPartNo .and. myNeghPartNo(7) == blkPartNo .and. myNeghPartNo(4) == blkPartNo) return
#if NDIM >= 2
  case(3)   !! i lower, j upper
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(2) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,RIGHT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(8) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,RIGHT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,RIGHT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(5) = gr_hypreNeghLevels(blockHandle,1+K1D,RIGHT_EDGE,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(2) == blkPartNo .and. myNeghPartNo(8) == blkPartNo .and. myNeghPartNo(5) == blkPartNo) return
  case(4)   !! i upper, j upper
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(3) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,RIGHT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(9) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,RIGHT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,RIGHT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(5) = gr_hypreNeghLevels(blockHandle,1+K1D,RIGHT_EDGE,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(3) == blkPartNo .and. myNeghPartNo(9) == blkPartNo .and. myNeghPartNo(5) == blkPartNo) return

#if NDIM == 3
  case(5)   !! k lower, i lower
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(10) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,LEFT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,1+K2D,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(12) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,1+K2D,LEFT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(2) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(10) == blkPartNo .and. myNeghPartNo(12) == blkPartNo .and. myNeghPartNo(2) == blkPartNo) return
  case(6)   !! k upper, i lower
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(11) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,RIGHT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,1+K2D,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(13) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,1+K2D,RIGHT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(LEFT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(2) = gr_hypreNeghLevels(blockHandle,LEFT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(11) == blkPartNo .and. myNeghPartNo(13) == blkPartNo .and. myNeghPartNo(2) == blkPartNo) return
  case(7)   !! k lower, i upper
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(10) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,LEFT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,1+K2D,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(14) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,1+K2D,LEFT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(3) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(10) == blkPartNo .and. myNeghPartNo(14) == blkPartNo .and. myNeghPartNo(3) == blkPartNo) return
  case(8)   !! k upper, i upper
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(11) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,RIGHT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,1+K2D,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(15) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,1+K2D,RIGHT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(RIGHT_EDGE,1+K2D,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(3) = gr_hypreNeghLevels(blockHandle,RIGHT_EDGE,1+K2D,1+K3D) - gr_hypreRefineMIN
     if (myNeghPartNo(11) == blkPartNo .and. myNeghPartNo(15) == blkPartNo .and. myNeghPartNo(3) == blkPartNo) return
  case(9)   !! j lower, k lower
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,LEFT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(4) = gr_hypreNeghLevels(blockHandle,1+K1D,LEFT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,LEFT_EDGE,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(16) = gr_hypreNeghLevels(blockHandle,1+K1D,LEFT_EDGE,LEFT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(10) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,LEFT_EDGE) - gr_hypreRefineMIN
     if (myNeghPartNo(4) == blkPartNo .and. myNeghPartNo(16) == blkPartNo .and. myNeghPartNo(10) == blkPartNo) return
  case(10)   !! j upper, k lower
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,RIGHT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(5) = gr_hypreNeghLevels(blockHandle,1+K1D,RIGHT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,RIGHT_EDGE,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(17) = gr_hypreNeghLevels(blockHandle,1+K1D,RIGHT_EDGE,LEFT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,LEFT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(10) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,LEFT_EDGE) - gr_hypreRefineMIN
     if (myNeghPartNo(5) == blkPartNo .and. myNeghPartNo(17) == blkPartNo .and. myNeghPartNo(10) == blkPartNo) return
  case(11)   !! j lower, k upper
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,LEFT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(4) = gr_hypreNeghLevels(blockHandle,1+K1D,LEFT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,LEFT_EDGE,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(18) = gr_hypreNeghLevels(blockHandle,1+K1D,LEFT_EDGE,RIGHT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(11) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,RIGHT_EDGE) - gr_hypreRefineMIN
     if (myNeghPartNo(4) == blkPartNo .and. myNeghPartNo(18) == blkPartNo .and. myNeghPartNo(11) == blkPartNo) return
  case(12)   !! j upper, k upper
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,RIGHT_EDGE,1+K3D) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(5) = gr_hypreNeghLevels(blockHandle,1+K1D,RIGHT_EDGE,1+K3D) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,RIGHT_EDGE,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(19) = gr_hypreNeghLevels(blockHandle,1+K1D,RIGHT_EDGE,RIGHT_EDGE) - gr_hypreRefineMIN
     blkNumNegh = gr_hypreSurrBlkSum(blockHandle) % regionInfo(1+K1D,1+K2D,RIGHT_EDGE) % numNegh  
     if (blkNumNegh > 0) &
        myNeghPartNo(11) = gr_hypreNeghLevels(blockHandle,1+K1D,1+K2D,RIGHT_EDGE) - gr_hypreRefineMIN
     if (myNeghPartNo(5) == blkPartNo .and. myNeghPartNo(19) == blkPartNo .and. myNeghPartNo(11) == blkPartNo) return
#endif
#endif
  end select


  !! hypre and flash indices are switched such that in 2D, i --> j and in 3D, i --> k
  flash_idir = IAXIS
  flash_jdir = JAXIS
  flash_kdir = KAXIS
  hypre_idir = flash_jdir
  hypre_jdir = flash_idir
  hypre_kdir = flash_kdir
#if NDIM == 3
  hypre_idir = flash_kdir
  hypre_jdir = flash_jdir
  hypre_kdir = flash_idir
#endif


  !! Now add entries by mapping from_index of block to to_index of neighbor
  !! For each cell that needs an entry, add 1 in 2D and 2 in 3D
  select case (direction)     
  case (1)   !! i lower, j lower
     ThirdDirection = hypre_kdir
     GraphFaceLo = .true.
     lowerOffset = 1
     upperOffset = 0
     if (myNeghPartNo(6) /= blkPartNo) then  !! add entry in lower-left block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 6
        GraphDirection = flash_idir
        SecondDirection = flash_jdir
        SecondFaceLo = .true.
        from_index(hypre_idir) = BoxLow(hypre_idir)
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        graphFaceBC = onBoundary(1,1)
        secondFaceBC = onBoundary(1,2)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(2) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 2
        GraphDirection = flash_idir
        SecondDirection = hypre_jdir
        BoxHigh(hypre_idir) = BoxLow(hypre_idir)
        from_index(hypre_idir) = BoxLow(hypre_idir)
        graphFaceBC = onBoundary(1,1)
        call myAddEntries()
     end if
     if (myNeghPartNo(4) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 4
        GraphDirection = flash_jdir
        SecondDirection = hypre_idir
        BoxHigh(hypre_jdir) = BoxLow(hypre_jdir)
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        graphFaceBC = onBoundary(1,2)
        call myAddEntries()
     end if
  case (2)   !! i upper, j lower
     ThirdDirection = hypre_kdir
     if (myNeghPartNo(7) /= blkPartNo) then  !! add entry in lower-right block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 7
        GraphDirection = flash_idir
        SecondDirection = flash_jdir
        GraphFaceLo = .false.
        SecondFaceLo = .true.
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        graphFaceBC = onBoundary(2,1)
        secondFaceBC = onBoundary(1,2)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(3) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 3
        GraphDirection = flash_idir
        SecondDirection = hypre_jdir
        lowerOffset = 1
        upperOffset = 0
        GraphFaceLo = .false.
        BoxLow(hypre_idir) = BoxHigh(hypre_idir)
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        graphFaceBC = onBoundary(2,1)
        call myAddEntries()
     end if
     if (myNeghPartNo(4) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 4
        GraphDirection = flash_jdir
        SecondDirection = hypre_idir
        lowerOffset = 0
        upperOffset = -1
        GraphFaceLo = .true.
        BoxHigh(hypre_jdir) = BoxLow(hypre_jdir)
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        graphFaceBC = onBoundary(1,2)
        call myAddEntries()
     end if
#if NDIM >= 2
  case (3)   !! i lower, j upper
     ThirdDirection = hypre_kdir
     if (myNeghPartNo(8) /= blkPartNo) then  !! add entry in upper-left block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 8
        GraphDirection = flash_idir
        SecondDirection = flash_jdir
        GraphFaceLo = .true.
        SecondFaceLo = .false.
        from_index(hypre_idir) = BoxLow(hypre_idir)
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        graphFaceBC = onBoundary(1,1)
        secondFaceBC = onBoundary(2,2)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(2) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 2
        GraphDirection = flash_idir
        SecondDirection = hypre_jdir
        lowerOffset = 0
        upperOffset = -1
        GraphFaceLo = .true.
        BoxHigh(hypre_idir) = BoxLow(hypre_idir)
        from_index(hypre_idir) = BoxLow(hypre_idir)
        graphFaceBC = onBoundary(1,1)
        call myAddEntries()
     end if
     if (myNeghPartNo(5) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 5
        GraphDirection = flash_jdir
        SecondDirection = hypre_idir
        lowerOffset = 1
        upperOffset = 0
        GraphFaceLo = .false.
        BoxLow(hypre_jdir) = BoxHigh(hypre_jdir)
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        graphFaceBC = onBoundary(2,2)
        call myAddEntries()
     end if
  case (4)   !! i upper, j upper
     ThirdDirection = hypre_kdir
     GraphFaceLo = .false.
     lowerOffset = 0
     upperOffset = -1
     if (myNeghPartNo(9) /= blkPartNo) then  !! add entry in upper-right block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 9
        GraphDirection = flash_idir
        SecondDirection = flash_jdir
        SecondFaceLo = .false.
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        graphFaceBC = onBoundary(2,1)
        secondFaceBC = onBoundary(2,2)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(3) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 3
        GraphDirection = flash_idir
        SecondDirection = hypre_jdir
        BoxLow(hypre_idir) = BoxHigh(hypre_idir)
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        graphFaceBC = onBoundary(2,1)
        call myAddEntries()
     end if
     if (myNeghPartNo(5) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 5
        GraphDirection = flash_jdir
        SecondDirection = hypre_idir
        BoxLow(hypre_jdir) = BoxHigh(hypre_jdir)
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        graphFaceBC = onBoundary(2,2)
        call myAddEntries()
     end if
#if NDIM == 3
  case (5)   !! k lower, i lower
     ThirdDirection = hypre_jdir
     GraphFaceLo = .true.
     lowerOffset = 1
     upperOffset = 0
     if (myNeghPartNo(12) /= blkPartNo) then  !! add entry in lower-left block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 12
        GraphDirection = flash_kdir
        SecondDirection = flash_idir
        SecondFaceLo = .true.
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        from_index(hypre_idir) = BoxLow(hypre_idir)
        graphFaceBC = onBoundary(1,3)
        secondFaceBC = onBoundary(1,1)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(10) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 10
        GraphDirection = flash_kdir
        SecondDirection = hypre_idir
        BoxHigh(hypre_kdir) = BoxLow(hypre_kdir)
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        graphFaceBC = onBoundary(1,3)
        call myAddEntries()
     end if
     if (myNeghPartNo(2) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 2
        GraphDirection = flash_idir
        SecondDirection = hypre_kdir
        BoxHigh(hypre_idir) = BoxLow(hypre_idir)
        from_index(hypre_idir) = BoxLow(hypre_idir)
        graphFaceBC = onBoundary(1,1)
        call myAddEntries()
     end if
  case (6)   !! k upper, i lower
     ThirdDirection = hypre_jdir
     if (myNeghPartNo(13) /= blkPartNo) then  !! add entry in lower-right block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 13
        GraphDirection = flash_kdir
        SecondDirection = flash_idir
        GraphFaceLo = .false.
        SecondFaceLo = .true.
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        from_index(hypre_idir) = BoxLow(hypre_idir)
        graphFaceBC = onBoundary(2,3)
        secondFaceBC = onBoundary(1,1)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(11) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 11
        GraphDirection = flash_kdir
        SecondDirection = hypre_idir
        lowerOffset = 1
        upperOffset = 0
        GraphFaceLo = .false.
        BoxLow(hypre_kdir) = BoxHigh(hypre_kdir)
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        graphFaceBC = onBoundary(2,3)
        call myAddEntries()
     end if
     if (myNeghPartNo(2) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 2
        GraphDirection = flash_idir
        SecondDirection = hypre_kdir
        lowerOffset = 0
        upperOffset = -1
        GraphFaceLo = .true.
        BoxHigh(hypre_idir) = BoxLow(hypre_idir)
        from_index(hypre_idir) = BoxLow(hypre_idir)
        graphFaceBC = onBoundary(1,1)
        call myAddEntries()
     end if
  case (7)   !! k lower, i upper
     ThirdDirection = hypre_jdir
     if (myNeghPartNo(14) /= blkPartNo) then  !! add entry in upper-left block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 14
        GraphDirection = flash_kdir
        SecondDirection = flash_idir
        GraphFaceLo = .true.
        SecondFaceLo = .false.
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        graphFaceBC = onBoundary(1,3)
        secondFaceBC = onBoundary(2,1)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(10) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 10
        GraphDirection = flash_kdir
        SecondDirection = hypre_idir
        lowerOffset = 0
        upperOffset = -1
        GraphFaceLo = .true.
        BoxHigh(hypre_kdir) = BoxLow(hypre_kdir)
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        graphFaceBC = onBoundary(1,3)
        call myAddEntries()
     end if
     if (myNeghPartNo(3) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 3
        GraphDirection = flash_idir
        SecondDirection = hypre_kdir
        lowerOffset = 1
        upperOffset = 0
        GraphFaceLo = .false.
        BoxLow(hypre_idir) = BoxHigh(hypre_idir)
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        graphFaceBC = onBoundary(2,1)
        call myAddEntries()
     end if
  case (8)   !! k upper, i upper
     ThirdDirection = hypre_jdir
     GraphFaceLo = .false.
     lowerOffset = 0
     upperOffset = -1
     if (myNeghPartNo(15) /= blkPartNo) then  !! add entry in upper-right block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 15
        GraphDirection = flash_kdir
        SecondDirection = flash_idir
        SecondFaceLo = .false.
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        graphFaceBC = onBoundary(2,3)
        secondFaceBC = onBoundary(2,1)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(11) /= blkPartNo) then  !! add entries in i-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 11
        GraphDirection = flash_kdir
        SecondDirection = hypre_idir
        BoxLow(hypre_kdir) = BoxHigh(hypre_kdir)
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        graphFaceBC = onBoundary(2,3)
        call myAddEntries()
     end if
     if (myNeghPartNo(3) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 3
        GraphDirection = flash_idir
        SecondDirection = hypre_kdir
        BoxLow(hypre_idir) = BoxHigh(hypre_idir)
        from_index(hypre_idir) = BoxHigh(hypre_idir)
        graphFaceBC = onBoundary(2,1)
        call myAddEntries()
     end if
  case (9)   !! j lower, k lower
     ThirdDirection = hypre_idir
     GraphFaceLo = .true.
     lowerOffset = 1
     upperOffset = 0
     if (myNeghPartNo(16) /= blkPartNo) then  !! add entry in lower-left block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 16
        GraphDirection = flash_jdir
        SecondDirection = flash_kdir
        SecondFaceLo = .true.
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        graphFaceBC = onBoundary(1,2)
        secondFaceBC = onBoundary(1,3)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(4) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 4
        GraphDirection = flash_jdir
        SecondDirection = hypre_kdir
        BoxHigh(hypre_jdir) = BoxLow(hypre_jdir)
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        graphFaceBC = onBoundary(1,2)
        call myAddEntries()
     end if
     if (myNeghPartNo(10) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 10
        GraphDirection = flash_kdir
        SecondDirection = hypre_jdir
        BoxHigh(hypre_kdir) = BoxLow(hypre_kdir)
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        graphFaceBC = onBoundary(1,3)
        call myAddEntries()
     end if
  case (10)   !! j upper, k lower
     ThirdDirection = hypre_idir
     if (myNeghPartNo(17) /= blkPartNo) then  !! add entry in lower-right block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 17
        GraphDirection = flash_jdir
        SecondDirection = flash_kdir
        GraphFaceLo = .false.
        SecondFaceLo = .true.
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        graphFaceBC = onBoundary(2,2)
        secondFaceBC = onBoundary(1,3)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(5) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 5
        GraphDirection = flash_jdir
        SecondDirection = hypre_kdir
        lowerOffset = 1
        upperOffset = 0
        GraphFaceLo = .false.
        BoxLow(hypre_jdir) = BoxHigh(hypre_jdir)
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        graphFaceBC = onBoundary(2,2)
        call myAddEntries()
     end if
     if (myNeghPartNo(10) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 10
        GraphDirection = flash_kdir
        SecondDirection = hypre_jdir
        lowerOffset = 0
        upperOffset = -1
        GraphFaceLo = .true.
        BoxHigh(hypre_kdir) = BoxLow(hypre_kdir)
        from_index(hypre_kdir) = BoxLow(hypre_kdir)
        graphFaceBC = onBoundary(1,3)
        call myAddEntries()
     end if
  case (11)   !! j lower, k upper
     ThirdDirection = hypre_idir
     if (myNeghPartNo(18) /= blkPartNo) then  !! add entry in upper-left block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 18
        GraphDirection = flash_jdir
        SecondDirection = flash_kdir
        GraphFaceLo = .true.
        SecondFaceLo = .false.
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        graphFaceBC = onBoundary(1,2)
        secondFaceBC = onBoundary(2,3)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(4) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 4
        GraphDirection = flash_jdir
        SecondDirection = hypre_kdir
        lowerOffset = 0
        upperOffset = -1
        GraphFaceLo = .true.
        BoxHigh(hypre_jdir) = BoxLow(hypre_jdir)
        from_index(hypre_jdir) = BoxLow(hypre_jdir)
        graphFaceBC = onBoundary(1,2)
        call myAddEntries()
     end if
     if (myNeghPartNo(11) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 11
        GraphDirection = flash_kdir
        SecondDirection = hypre_jdir
        lowerOffset = 1
        upperOffset = 0
        GraphFaceLo = .false.
        BoxLow(hypre_kdir) = BoxHigh(hypre_kdir)
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        graphFaceBC = onBoundary(2,3)
        call myAddEntries()
     end if
  case (12)   !! j upper, k upper
     ThirdDirection = hypre_idir
     GraphFaceLo = .false.
     lowerOffset = 0
     upperOffset = -1
     if (myNeghPartNo(19) /= blkPartNo) then  !! add entry in upper-right block corner
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 19
        GraphDirection = flash_jdir
        SecondDirection = flash_kdir
        SecondFaceLo = .false.
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        graphFaceBC = onBoundary(2,2)
        secondFaceBC = onBoundary(2,3)
        call myAddCornerEntries()
     end if
     if (myNeghPartNo(5) /= blkPartNo) then  !! add entries in k-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 5
        GraphDirection = flash_jdir
        SecondDirection = hypre_kdir
        BoxLow(hypre_jdir) = BoxHigh(hypre_jdir)
        from_index(hypre_jdir) = BoxHigh(hypre_jdir)
        graphFaceBC = onBoundary(2,2)
        call myAddEntries()
     end if
     if (myNeghPartNo(11) /= blkPartNo) then  !! add entries in j-direction
        BoxLow(:) = gr_hypreLower(blockHandle,:)
        BoxHigh(:) = gr_hypreUpper(blockHandle,:)
        neghIndex = 11
        GraphDirection = flash_kdir
        SecondDirection = hypre_jdir
        BoxLow(hypre_kdir) = BoxHigh(hypre_kdir)
        from_index(hypre_kdir) = BoxHigh(hypre_kdir)
        graphFaceBC = onBoundary(2,3)
        call myAddEntries()
     end if
#endif
#endif
  end select


contains
  subroutine myAddEntries()
#include "Flash_mpi_implicitNone.fh"

    neghStride = 2**(lrefine_max - (gr_hypreRefineMIN + myNeghPartNo(neghIndex)))
    if (GraphFaceLo) then
       if (graphFaceBC == PERIODIC) then
          ilower(GraphDirection) = (nblocks(GraphDirection)*(datasize(GraphDirection)+1))*2**(lrefine_max-1) + 1 &
                                   -neghStride(GraphDirection)*(datasize(GraphDirection)+1)     
       else
          ilower(GraphDirection) = CornerID(GraphDirection)-neghStride(GraphDirection)*(datasize(GraphDirection)+1)      
       end if
       ilower(GraphDirection) = ceiling(real(ilower(GraphDirection)) / real(neghStride(GraphDirection)))
       iupper(GraphDirection) = ilower(GraphDirection) + datasize(GraphDirection)            
       to_index(NDIM-GraphDirection+1) = iupper(GraphDirection)
    else
       if (graphFaceBC == PERIODIC) then
          ilower(GraphDirection) = 1 
       else
          ilower(GraphDirection) = CornerID(GraphDirection) + blkStride(GraphDirection)*(datasize(GraphDirection)+1)      
          ilower(GraphDirection) = ceiling(real(ilower(GraphDirection)) / real(neghStride(GraphDirection)))
          iupper(GraphDirection) = ilower(GraphDirection) + datasize(GraphDirection)
       end if
       to_index(NDIM-GraphDirection+1) = ilower(GraphDirection)
    end if

    do j = BoxLow(ThirdDirection), BoxHigh(ThirdDirection)
       do i = BoxLow(SecondDirection)+lowerOffset, BoxHigh(SecondDirection)+upperOffset
          from_index(SecondDirection) = i
          from_index(ThirdDirection) = j
          if (myNeghPartNo(neghIndex) > blkPartNo) then !! coarse->fine graph
             if (lowerOffset == 1) to_index(SecondDirection) = 2*(i-1)
             if (lowerOffset == 0) to_index(SecondDirection) = 2*i+1
             do jj = j-1, j*K3D
                to_index(ThirdDirection) = j+jj 
                if (doMagLoc) then
                   !! fvar in this case represents eqn dBx/dt, dBy/dt, or dBz/dt
                   !! Each eqn gets coupling entries to the variables it needs in certain directions
                   !! Here, we are only adding entries needed for terms of the form d/dm(eta*d/dn) at corners
                   select case (fvar)
                   case (0) !! dBx/dt = -d/dy(eta*dBy/dx) - d/dz(eta*dBz/dx)
#if NDIM >= 2
                      if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                         call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                            myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                      end if
#if NDIM == 3
                      if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                         call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                            myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                      end if
#endif
#endif
                   case (1) !! dBy/dt = -d/dz(eta*dBz/dy) - d/dx(eta*dBx/dy)
#if NDIM >= 2
                      if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                         call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                            myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                      end if
#if NDIM == 3
                      if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                         call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                            myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                      end if
#endif
#endif
                   case (2) !! dBz/dt = -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
#if NDIM == 3
                      if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                         call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                            myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                      end if
                      if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                         call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                            myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                      end if
#endif
                   end select
                else
                   call HYPRE_SStructGraphAddEntries(gr_hypreGraph,blkPartNo,from_index(1:NDIM),var,&
                                                     myNeghPartNo(neghIndex),to_index(1:NDIM),var,ierr)
                end if
             end do
          else !! fine->coarse graph
             !! do not add entries if edge neighbor is the same cell as the face neighbor
             if (lowerOffset == 1 .and. mod(from_index(SecondDirection),2) == 0) cycle
             if (lowerOffset == 0 .and. mod(from_index(SecondDirection),2) /= 0) cycle
             if (lowerOffset == 1) to_index(SecondDirection) = ceiling((real(i)-1.)/2.)
             if (lowerOffset == 0) to_index(SecondDirection) = ceiling((real(i)+1.)/2.)

             to_index (ThirdDirection)  = ceiling(real(j)/2.)
             if (doMagLoc) then
                !! fvar in this case represents eqn dBx/dt, dBy/dt, or dBz/dt
                !! Each eqn gets coupling entries to the variables it needs in certain directions
                !! Here, we are only adding entries needed for terms of the form d/dm(eta*d/dn) at corners
                select case (fvar)
                case (0) !! dBx/dt = -d/dy(eta*dBy/dx) - d/dz(eta*dBz/dx)
#if NDIM >= 2
                   if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                   end if
#if NDIM == 3
                   if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                   end if
#endif
#endif
                case (1) !! dBy/dt = -d/dz(eta*dBz/dy) - d/dx(eta*dBx/dy)
#if NDIM >= 2
                   if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                   end if
#if NDIM == 3
                   if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                   end if
#endif
#endif
                case (2) !! dBz/dt = -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
#if NDIM == 3
                   if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                   end if
                   if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                   end if
#endif
                end select
             else
                call HYPRE_SStructGraphAddEntries(gr_hypreGraph,blkPartNo,from_index(1:NDIM),var,&
                                                  myNeghPartNo(neghIndex),to_index(1:NDIM),var,ierr)
             end if
          end if
       end do
    end do
  end subroutine myAddEntries


  subroutine myAddCornerEntries()
#include "Flash_mpi_implicitNone.fh"

    neghStride = 2**(lrefine_max - (gr_hypreRefineMIN + myNeghPartNo(neghIndex)))
    if (GraphFaceLo) then
       if (graphFaceBC == PERIODIC) then
          ilower(GraphDirection) = (nblocks(GraphDirection)*(datasize(GraphDirection)+1))*2**(lrefine_max-1) + 1 &
                                   -neghStride(GraphDirection)*(datasize(GraphDirection)+1)     
       else
          ilower(GraphDirection) = CornerID(GraphDirection) - neghStride(GraphDirection)*(datasize(GraphDirection)+1)      
       end if
       ilower(GraphDirection) = ceiling(real(ilower(GraphDirection)) / real(neghStride(GraphDirection)))
       iupper(GraphDirection) = ilower(GraphDirection) + datasize(GraphDirection) 
       to_index(NDIM-GraphDirection+1) = iupper(GraphDirection)
    else
       if (graphFaceBC == PERIODIC) then
          ilower(GraphDirection) = 1 
       else
          ilower(GraphDirection) = CornerID(GraphDirection) + blkStride(GraphDirection)*(datasize(GraphDirection)+1)      
          ilower(GraphDirection) = ceiling(real(ilower(GraphDirection)) / real(neghStride(GraphDirection)))
          iupper(GraphDirection) = ilower(GraphDirection) + datasize(GraphDirection) 
       end if
       to_index(NDIM-GraphDirection+1) = ilower(GraphDirection)
    end if
    if (SecondFaceLo) then
       if (secondFaceBC == PERIODIC) then
          ilower(SecondDirection) = (nblocks(SecondDirection)*(datasize(SecondDirection)+1))*2**(lrefine_max-1) + 1 &
                                   -neghStride(SecondDirection)*(datasize(SecondDirection)+1)
       else
          ilower(SecondDirection) = CornerID(SecondDirection) - neghStride(SecondDirection)*(datasize(SecondDirection)+1)      
       end if
       ilower(SecondDirection) = ceiling(real(ilower(SecondDirection)) / real(neghStride(SecondDirection)))
       iupper(SecondDirection) = ilower(SecondDirection) + datasize(SecondDirection) 
       to_index(NDIM-SecondDirection+1) = iupper(SecondDirection)
    else
       if (secondFaceBC == PERIODIC) then
          ilower(SecondDirection) = 1 
       else
          ilower(SecondDirection) = CornerID(SecondDirection) + blkStride(SecondDirection)*(datasize(SecondDirection)+1)      
          ilower(SecondDirection) = ceiling(real(ilower(SecondDirection)) / real(neghStride(SecondDirection)))
          iupper(SecondDirection) = ilower(SecondDirection) + datasize(SecondDirection) 
       end if
       to_index(NDIM-SecondDirection+1) = ilower(SecondDirection)
    end if

    do j = BoxLow(ThirdDirection), BoxHigh(ThirdDirection)
       from_index(ThirdDirection) = j
       if (myNeghPartNo(neghIndex) > blkPartNo) then !! coarse->fine graph
          do jj = j-1, j*K3D
             to_index(ThirdDirection) = j+jj 
             if (doMagLoc) then
                !! fvar in this case represents eqn dBx/dt, dBy/dt, or dBz/dt
                !! Each eqn gets coupling entries to the variables it needs in certain directions
                !! Here, we are only adding entries needed for terms of the form d/dm(eta*d/dn) at corners
                select case (fvar)
                case (0) !! dBx/dt = -d/dy(eta*dBy/dx) - d/dz(eta*dBz/dx)
#if NDIM >= 2
                   if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                   end if
#if NDIM == 3
                   if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                   end if
#endif
#endif
                case (1) !! dBy/dt = -d/dz(eta*dBz/dy) - d/dx(eta*dBx/dy)
#if NDIM >= 2
                   if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                   end if
#if NDIM == 3
                   if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                   end if
#endif
#endif
                case (2) !! dBz/dt = -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
#if NDIM == 3
                   if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                   end if
                   if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                      call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                         myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                   end if
#endif
                end select
             else
                call HYPRE_SStructGraphAddEntries(gr_hypreGraph,blkPartNo,from_index(1:NDIM),var,&
                                                myNeghPartNo(neghIndex),to_index(1:NDIM),var,ierr)
             end if
          end do
       else !! fine->coarse graph
          to_index (ThirdDirection)  = ceiling(real(j)/2.) 
          if (doMagLoc) then
             !! fvar in this case represents eqn dBx/dt, dBy/dt, or dBz/dt
             !! Each eqn gets coupling entries to the variables it needs in certain directions
             !! Here, we are only adding entries needed for terms of the form d/dm(eta*d/dn) at corners
             select case (fvar)
             case (0) !! dBx/dt = -d/dy(eta*dBy/dx) - d/dz(eta*dBz/dx)
#if NDIM >= 2
                if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                   call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                      myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                end if
#if NDIM == 3
                if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                   call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                      myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                end if
#endif
#endif
             case (1) !! dBy/dt = -d/dz(eta*dBz/dy) - d/dx(eta*dBx/dy)
#if NDIM >= 2
                if (direction==1 .or. direction==2 .or. direction==3 .or. direction==4) then
                   call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                      myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                end if
#if NDIM == 3
                if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                   call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                      myNeghPartNo(neghIndex),to_index(1:NDIM), 2, ierr)
                end if
#endif
#endif
             case (2) !! dBz/dt = -d/dx(eta*dBx/dz) - d/dy(eta*dBy/dz)
#if NDIM == 3
                if (direction==5 .or. direction==6 .or. direction==7 .or. direction==8) then
                   call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                      myNeghPartNo(neghIndex),to_index(1:NDIM), 0, ierr)
                end if
                if (direction==9 .or. direction==10 .or. direction==11 .or. direction==12) then
                   call HYPRE_SStructGraphAddEntries (gr_hypreGraph, blkPartNO, from_index(1:NDIM),fvar, &
                      myNeghPartNo(neghIndex),to_index(1:NDIM), 1, ierr)
                end if
#endif
             end select
          else
             call HYPRE_SStructGraphAddEntries(gr_hypreGraph,blkPartNo,from_index(1:NDIM),var,&
                                               myNeghPartNo(neghIndex),to_index(1:NDIM),var,ierr)
          end if
       end if
    end do
  end subroutine myAddCornerEntries
  
end subroutine gr_hypreAddGraphToEdge
