!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/circ_emagCalc
!!
!! NAME
!!  circ_emagCalc
!!
!!
!! SYNOPSIS
!!  circ_emagCalc(integer(IN) :: blkcnt,
!!                integer(IN) :: blklst(blkcnt),
!!                real(INOUT) :: emagNew)
!!
!! DESCRIPTION
!!  Calculates magnetic energy for circuit model.
!!  Used to determine induced voltage.
!!
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  emagNew - new magnetic energy
!!
!!***

subroutine circ_emagCalc(blkcnt, blklst, emagNew)
  use Grid_interface,  ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, &
                              Grid_getSingleCellVol, Grid_releaseBlkPtr
  use Grid_data, ONLY : gr_geometry						  
  use Circuit_data, ONLY : circ_globalComm, circ_IloadOld, circ_cylLength
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(inout) :: emagNew

  integer :: lb, i, j, k, blockID, error
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real, pointer, dimension(:,:,:,:) :: solnData
  real :: lsumEmag, gsumEmag, modB, dvol
  integer :: point(MDIM)
  real :: cylLength
  real, parameter :: eps=1.e-36

  !! If the volume routine has not been altered, circ_cylLength may need to be
  !! changed in flash.par to desired value for 1D sims. For NDIM > 1, it should remain 1.
  cylLength = 1.
  if (NDIM == 1) cylLength = circ_cylLength

  lsumEmag = 0.
  do lb = 1, blkcnt
     blockID = blklst(lb)
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
     call Grid_getBlkPtr(blockID,solnData,CENTER)

     !! B-field must be in T, volume in m**3
     do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
        do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
           do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)
              point(IAXIS) = i
              point(JAXIS) = j
              point(KAXIS) = k
              call Grid_getSingleCellVol(blockID, EXTERIOR, point, dvol)
              dvol = dvol*cylLength/1.e6   !! cm**3 to m**3

              modB = sqrt(4.*PI*dot_product(solnData(MAGX_VAR:MAGZ_VAR,i,j,k),&
                                            solnData(MAGX_VAR:MAGZ_VAR,i,j,k)))
              modB = modB/1.e4   !! G to T

              !! B**2 / (2*mu0)
              lsumEmag = lsumEmag + modB**2 / (8.*PI*1.e-7)*dvol
           end do 
        end do 
     end do 

     call Grid_releaseBlkPtr(blockID,solnData,CENTER)
  end do  !! block loop


  !! Sum magnetic energy and communicate result across all procs
  call MPI_AllReduce (lsumEmag, gsumEmag, 1, FLASH_REAL, MPI_SUM, circ_globalComm, error)

  !! We actually difference (and save) Emag / I
  emagNew = gsumEmag/(circ_IloadOld+eps)


  return
end subroutine circ_emagCalc
