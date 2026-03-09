!!****if* source/Simulation/SimulationMain/radflaHD/SupernovaRad1D/Simulation_locatePhotosphere
!!
!! NAME
!!
!!  Simulation_locatePhotosphere
!!
!! SYNOPSIS
!!
!!  call Simulation_locatePhotosphere(real(INOUT)  :: rad_photosphere)
!!
!! DESCRIPTION
!!
!! Loops through blocks and zones starting from the outer boundary of the
!! simulation domain and integrates optical depth up to tau=2/3 to determine
!! the location of the photosphere.
!!
!! ARGUMENTS
!!
!!   rad_photosphere : the photosphere radius is returned here
!!
!!***

subroutine Simulation_locatePhotosphere(rad_photosphere)

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
       Grid_getCellCoords, Grid_getDeltas, Grid_getBlkPtr, &
       Grid_releaseBlkPtr, Grid_getGeometry, Grid_renormAbundance, Grid_getListOfBlocks
  use Opacity_interface, ONLY: Opacity
  use Grid_data, ONLY : gr_meshNumProcs, gr_meshComm, gr_meshMe, gr_blkCount
  use Heat_data


#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "Eos.h"
#include "Multispecies.h"


  real,intent(INOUT) :: rad_photosphere

  integer  :: blockID

  real, pointer, dimension(:,:,:,:) :: solnData

  real, allocatable, dimension(:) :: xCenter, xLeft, xRight
  real, allocatable, dimension(:) :: yCenter, yLeft, yRight
  real, allocatable, dimension(:) :: zCenter, zLeft, zRight
  real, dimension(MDIM) :: delta
  real :: dx, dy, dz

  integer,dimension(LOW:HIGH,MDIM)::blkLimits,blkLimitsGC
  integer :: iSize, jSize, kSize
  integer :: iSizeGC, jSizeGC, kSizeGC
  integer :: ilo, ihi

  integer :: meshGeom, lb, nblk
  integer  ::  jlo, jhi
  integer  ::  n

  integer :: i, j, k, ii, jj, kk
  integer :: istat

  integer :: axis(MDIM)

  real    :: absorb_opac, emit_opac, trans_opac
  real, pointer   :: blkPtr(:,:,:,:)

  integer   :: localNumBlocks

  integer :: blockCount
  integer :: blockList(MAXBLOCKS)

  real, allocatable, DIMENSION(:) :: rr_global, taus_global
  integer, DIMENSION(gr_meshNumProcs) :: blockcounts, receivedispl
  real, allocatable :: sendbuff(:,:), receivebuff(:,:)
  integer :: global_blockcount, ierr, blockcountlocal, icount, l
  integer,dimension(MDIM)  :: dimSize
  logical :: gcell = .true.
  real :: tau_s
  integer :: phot_index



  call Grid_getLocalNumBlks(localNumBlocks)
  call Grid_getListOfBlocks(LEAF,blockList,blockCount)

  call Grid_getGeometry(meshGeom)

  tau_s = 0.0

  if (NDIM == 1 .AND. meshGeom == SPHERICAL) then

     blockcountlocal = blockCount
     call MPI_Allgather(blockcountlocal, 1, FLASH_INTEGER, blockcounts, 1, FLASH_INTEGER, &
          gr_meshComm, ierr)
     global_blockCount = sum(blockCounts)
     allocate(sendbuff(2,1:NXB*blockCount))
     icount = NXB*blockCount+1
     !print*, 'TEST ME', blockCount,blockcountlocal,blockcounts,gr_meshMe,gr_meshComm,global_blockCount,NXB,ht_meshComm

     do lb = blockCount,1,-1
        blockID = blockList(lb)
        call Grid_getBlkPtr(blockID,solnData)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        dimSize(:)=blkLimitsGC(HIGH,:)-blkLimitsGC(LOW,:)+1
        call Grid_getDeltas(blockId, delta)
        dx = delta(IAXIS)

        allocate(xCenter(dimSize(IAXIS)))

        call Grid_getCellCoords(IAXIS,blockID, CENTER, gcell,xCenter,dimSize(IAXIS))
        

        do k = blkLimitsGC(HIGH,KAXIS),blkLimitsGC(LOW,KAXIS),-1
           do j = blkLimitsGC(HIGH,JAXIS),blkLimitsGC(LOW,JAXIS),-1
              do i = blkLimits(HIGH,IAXIS),blkLimits(LOW,IAXIS),-1

                 icount = icount - 1
                 sendbuff(1,icount) = xCenter(i)

                 axis(IAXIS)=i
                 axis(JAXIS)=j
                 axis(KAXIS)=k

                 call Opacity(solnData(:,i,j,k), 1, absorb_opac, emit_opac, trans_opac)

#ifdef OPAC_VAR
                 solnData(OPAC_VAR,i,j,k) = max(trans_opac/solnData(DENS_VAR,i,j,k),0.01)
#endif

#ifdef TAUO_VAR
                 solnData(TAUO_VAR,i,j,k) = solnData(OPAC_VAR,i,j,k) * solnData(DENS_VAR,i,j,k) * dx
                 tau_s = tau_s + solnData(TAUO_VAR,i,j,k)
                 solnData(TAUS_VAR,i,j,k) = tau_s
#endif
                 sendbuff(2,icount) = solnData(TAUS_VAR,i,j,k) 
                 !print*,'TESTING',k,j,i,lb,xCenter(i),solnData(TAUS_VAR,i,j,k),solnData(TAUO_VAR,i,j,k)

              enddo
           enddo
        enddo
        deallocate(xCenter)
        call Grid_releaseBlkPtr(blockID,solndata)

     enddo


     allocate(receivebuff(2,NXB*global_blockCount))

     receivedispl(1) = 0

     do l = 2,gr_meshNumProcs
        receivedispl(l) = receivedispl(l-1) + blockCounts(l-1)
     enddo

  
     call MPI_Allgatherv(sendbuff,  NXB*blockCount*2, FLASH_REAL, receivebuff, blockCounts(:)*NXB*2, receivedispl(:)*NXB*2, &
          FLASH_REAL, gr_meshComm, ierr)

     deallocate(sendbuff)

     allocate(rr_global(1:global_blockCount*NXB))
     allocate(taus_global(1:global_blockCount*NXB))
     rr_global(:) = receivebuff(1,:)
     taus_global(:) = receivebuff(2,:)

     !print*,'TEST',size(taus_global),size(rr_global)

     call ut_hunt(taus_global,size(taus_global),0.6666,phot_index)
     !call ut_hunt(taus_global,size(taus_global),0.01,phot_index)
     rad_photosphere = rr_global(phot_index)

     deallocate(receivebuff)

  endif

end subroutine Simulation_locatePhotosphere

