!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/Circuit_fluxCalc
!!
!!
!! NAME
!!  Circuit_fluxCalc
!!
!!
!! SYNOPSIS
!!  Circuit_fluxCalc(integer(IN) :: blkcnt,
!!                   integer(IN) :: blklst(blkcnt),
!!                   integer(INOUT) :: fluxNew)
!!
!! DESCRIPTION
!!  Calculates magnetic flux for circuit model.
!!  Used to determine induced voltage.
!!
!!  
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  fluxNew - new magnetic flux 
!!
!!***

subroutine circ_fluxCalc(blkcnt, blklst, fluxNew)
  use Driver_data,       ONLY : dr_simTime
  use Grid_interface,  ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, &
                              Grid_getCellCoords, Grid_getBlkData, &
                              Grid_releaseBlkPtr, Grid_getDomainBoundBox
  use Grid_data, ONLY : gr_geometry						  
  use Circuit_data, ONLY : circ_globalComm, circ_cylLength, circ_fluxOld
  use Simulation_data, ONLY : sim_nsteps
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
#include "UHD.h"

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(inout) :: fluxNew

  integer :: i, j, k, istat, blockID, iSize, jSize, kSize, error
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real, dimension(2,MDIM) :: Domains
  real, pointer, dimension(:,:,:,:) :: solnData
  real :: maxX, maxY, maxZ, minX, minY, minZ, LFLUX_X, FLUX_X, &
			LFLUX_Y, FLUX_Y,  LFLUX_Z, FLUX_Z
  integer :: datasizeGC(MDIM), dir
  real,allocatable, dimension(:,:,:,:) ::  faceAreas
  real :: cylLength

  logical, save :: firstCall = .true.
  integer :: step1
  real, save :: temp1(20000), inttemp1(2000) !! inttemp1 needs sim_nsteps points
  real :: mydt, adt, mytime, atime, myj
  integer :: j1, j2, jstart

  mydt = 1.e-7 / real(sim_nsteps)
  adt = 1.e-7 / real(20000)

  !! unit test uses Vt from a file
!Loads in the fake data to run the unit test !!!!!!!!!  
  if (firstCall) then
     OPEN(UNIT = 7, FILE = "fake_data.txt")
     do j = 1, 20000
        READ(7,*) temp1(j)
     end do 
     CLOSE(7)
     firstCall = .false.

     !! interpolate temp1 to inttemp1
     jstart = 2
     do i = 1, sim_nsteps
        mytime = mydt*real(i-1)
        do j = jstart, 20000
           atime = adt*real(j-1)
           if (mytime <= atime) then
              j2 = j
              j1 = j2 - 1
              myj = j1 + (mytime - adt*real(j1-1))/adt
              exit
           end if
        end do
        jstart = max(j1-1,2)
        inttemp1(i) = temp1(j1) + (temp1(j2) - temp1(j1))*(myj - j1)
     end do
  endif

  step1 = int(dr_simTime/mydt) + 1

  !! return this value so that Vt = (fluxNew - fluxOld)/dt works out
  fluxNew = inttemp1(step1)*mydt + circ_fluxOld
  return

  call Grid_getDomainBoundBox(Domains)

  minX = Domains(1,IAXIS)
  maxX = Domains(2,IAXIS)
  minY = Domains(1,JAXIS)
  maxY = Domains(2,JAXIS)
  minZ = Domains(1,KAXIS)
  maxZ = Domains(2,KAXIS)

  !! If the face area routine has not been altered, circ_cylLength may need to be
  !! changed in flash.par to desired value for 1D sims. For NDIM > 1, it should remain 1.
  cylLength = 1.
  if (NDIM == 1) then
     cylLength = circ_cylLength
  endif

  FLUX_X = 0.
  FLUX_Y = 0.
  FLUX_Z = 0.
  LFLUX_X = 0.
  LFLUX_Y = 0.
  LFLUX_Z = 0.

  do blockID = 1, blkcnt
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)

     datasizeGC(1:MDIM) = blkLimitsGC(HIGH,1:MDIM) - blkLimitsGC(LOW,1:MDIM)+1

     iSize = blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS)+1
     jSize = blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS)+1
     kSize = blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS)+1

     allocate(faceAreas(MDIM, blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
                              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
                              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))              

     call Grid_getBlkPtr(blockID,solnData,CENTER)

     call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, & 
                          blkLimitsGC(LOW,:), faceAreas(KAXIS,:,:,:), datasizeGC)        


     !! B-field must be in T, area in m**2
     do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
        do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)

           LFLUX_Z = LFLUX_Z + cylLength*faceAreas(KAXIS,i,j,1)/1.e4 * &
                     sqrt(4.*PI)*solnData(MAGZ_VAR,i,j,1)/1.e4

        end do 
     end do 

     call Grid_releaseBlkPtr(blockID,solnData,CENTER)

     deallocate(faceAreas)

  end do  !! block loop


  !! Sum fluxes and communicate result across all procs
  call MPI_AllReduce (LFLUX_Z, FLUX_Z, 1, FLASH_REAL, MPI_SUM, circ_globalComm, error)
  fluxNew = FLUX_Z

return

end subroutine circ_fluxCalc
