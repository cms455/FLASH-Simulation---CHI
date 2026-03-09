!!****f* source/Simulation/Simulation_adjustEvolution
!!
!! NAME
!!  Simulation_adjustEvolution
!!
!!
!! SYNOPSIS
!!  Simulation_adjustEvolution( integer(IN) :: blkcnt,
!!                              integer(IN) :: blklst(blkcnt),
!!                              integer(IN) :: nstep,
!!                              real(IN) :: dt,
!!                              real(IN) :: stime )
!!
!! DESCRIPTION
!!  This routine is called every cycle. It can be used to adjust
!!  the simulation while it is running.
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  nstep - current cycle number
!!  dt - current time step length
!!  stime - current simulation time
!!
!!***
subroutine Simulation_adjustEvolution(blkcnt, blklst, nstep, dt, stime)



  use IO_data, ONLY : io_restart, io_statsFileName, io_globalComm, io_globalMe
  use Grid_interface,  ONLY : Grid_getBlkIndexLimits, &
							  Grid_getBlkPtr, &
                              Grid_getCellCoords, Grid_getBlkData, &
                              Grid_releaseBlkPtr, Grid_getDomainBoundBox, &
							  Grid_getDeltas
  use Simulation_data

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  integer, intent(in) :: nstep
  real, intent(in) :: dt
  real, intent(in) :: stime
!!!!!!!!!!!!!!!!!!!
! What I am doing!
!!!!!!!!!!!!!!!!!!!

  integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ, blockID, t, iSize, jSize, kSize, MPI_error1
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real :: enerZone, ekinZone, eintZone
  real :: taper, radius, r0, v0
  real, allocatable, dimension(:) :: xCoord,yCoord,zCoord
  real, dimension(2,MDIM) :: Domains
  real, pointer, dimension(:,:,:,:) :: solnData, facexData, faceyData
  real :: perturbZ, y_out, maxX, maxY, maxZ, minX, minY, minZ, error
  real, dimension(MDIM) :: del
  integer, dimension(MDIM) :: Start, datasize
  real, allocatable,dimension(:) :: dx,dy,dz
  real,allocatable, dimension(:,:,:) ::  facexdatap, facexdatam, faceydatam, faceydatap, facezdatam, facezdatap
  real :: LFLUX_X, FLUX_X,  LFLUX_Y, FLUX_Y,  LFLUX_Z, FLUX_Z

 error = 0.000001
 call Grid_getDomainBoundBox(Domains)

 minX = Domains(1,IAXIS)
 maxX = Domains(2,IAXIS)
 minY = Domains(1,JAXIS)
 maxY = Domains(2,JAXIS)
 minZ = Domains(1,KAXIS)
 maxZ = Domains(2,KAXIS)
 
t = 0
FLUX_X = 0
FLUX_Y = 0
FLUX_Z = 0
LFLUX_X = 0
LFLUX_Y = 0
LFLUX_Z = 0

 do blockID = 1, blkcnt
 !!!! Gets all the stuff needed for identifying the block positions and stuff
	call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)

	sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
	sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
	sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

    iSize = blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS)+1
    jSize = blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS)+1
    kSize = blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS)+1

	allocate(xCoord(sizeX),stat=istat)
	allocate(yCoord(sizeY),stat=istat)
	allocate(zCoord(sizeZ),stat=istat)
	allocate(dx(sizeX))
	allocate(dy(sizeY))
	allocate(dz(sizeZ))
	allocate(facexdatam(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) )
	allocate(facexdatap(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) )
	allocate(faceydatam(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) )
	allocate(faceydatap(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) )
	allocate(facezdatam(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) )
	allocate(facezdatap(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) )




	xCoord = 0.0
	yCoord = 0.0
	zCoord = 0.0
	! print *, facexdatam	

	if (NDIM == 3) call Grid_getCellCoords(KAXIS,blockID,CENTER,.TRUE.,zCoord,sizeZ)
	if (NDIM >= 2) call Grid_getCellCoords(JAXIS,blockID,CENTER,.TRUE.,yCoord,sizeY)
	call Grid_getCellCoords(IAXIS,blockID,CENTER,.TRUE.,xCoord,sizeX)
    call Grid_getBlkPtr(blockID,solnData,CENTER)
	call Grid_getDeltas(blockID, del)
    dx(:) = del(1)
    dy(:) = del(2)
    dz(:) = del(3)
       call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
            (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
            facexdatam(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
            blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
            blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
            (/isize+1, jsize, ksize/) )
		call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
            (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
            faceydatam(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
            blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
            blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
            (/isize+1, jsize, ksize/) )
		call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
            (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
            facezdatam(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
            blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
            blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
            (/isize+1, jsize, ksize/) )


	! !Loop over X
	if ((xCoord(blkLimits(LOW,IAXIS)) <= (minX + dx(5)*0.5)+error) .OR. (xCoord(blkLimits(LOW,IAXIS)) >= (minX + dx(5)*0.5)-error)) then 
		do k = (blkLimits(LOW,KAXIS)),(blkLimits(HIGH,KAXIS))
			do j = (blkLimits(LOW,JAXIS)),(blkLimits(HIGH,JAXIS))
				LFLUX_X = facexdatam(1,j-4,k-4)*solnData(MAGX_VAR,blkLimits(LOW,IAXIS),j,k) + LFLUX_X
			end do
		end do
	else if ((xCoord(blkLimits(HIGH,IAXIS)) <= (maxX + dx(5)*0.5)+error) .OR. (xCoord(blkLimits(HIGH,IAXIS))  >= (minX + dx(5)*0.5)-error)) then 
		do k = (blkLimits(LOW,KAXIS)),(blkLimits(HIGH,KAXIS))
			do j = (blkLimits(LOW,JAXIS)),(blkLimits(HIGH,JAXIS))
				LFLUX_X = facexdatam(blkLimits(HIGH,IAXIS)-3,j-4,k-4)*solnData(MAGX_VAR,blkLimits(HIGH,IAXIS),j,k) + LFLUX_X
			end do
		end do
	end if
	
	! !Loop over Y
	if ((YCoord(blkLimits(LOW,JAXIS)) <= (minY + dy(5)*0.5)+error) .OR. (yCoord(blkLimits(LOW,JAXIS)) >= (minY + dy(5)*0.5)-error)) then 
		do i = (blkLimits(LOW,IAXIS)),(blkLimits(HIGH,IAXIS))
			do k = (blkLimits(LOW,KAXIS)),(blkLimits(HIGH,KAXIS))
				LFLUX_Y = faceydatam(i-4,1,k-4)*solnData(MAGY_VAR,i,blkLimits(LOW,JAXIS),k) + LFLUX_Y
				! print *, LFLUX_Y, "FLUX"
			end do
		end do
	else if ((yCoord(blkLimits(HIGH,JAXIS)) <= (maxY + dy(5)*0.5)+error) .OR. (yCoord(blkLimits(HIGH,JAXIS))  >= (minY + dy(5)*0.5)-error)) then 
		do i = (blkLimits(LOW,IAXIS)),(blkLimits(HIGH,IAXIS))
			do k = (blkLimits(LOW,KAXIS)),(blkLimits(HIGH,KAXIS))
				LFLUX_Y = faceydatam(i-4,blkLimits(HIGH,JAXIS)-4,k-4)*solnData(MAGY_VAR,i,blkLimits(HIGH,JAXIS),k) + LFLUX_Y
			end do
		end do
	end if

	!Loop over Z

	if ((zCoord(blkLimits(LOW,KAXIS)) <= (minZ + dz(5)*0.5)+error) .OR. (zCoord(blkLimits(LOW,KAXIS)) >= (minZ + dz(5)*0.5)-error)) then 
		do i = (blkLimits(LOW,IAXIS)),(blkLimits(HIGH,IAXIS))
			do j = (blkLimits(LOW,JAXIS)),(blkLimits(HIGH,JAXIS))
				LFLUX_Z = facezdatam(i-4,j-4,5)*solnData(MAGZ_VAR,i,j,blkLimits(LOW,KAXIS)) + LFLUX_Z
				if (blockID .EQ. 1) then 
					print *, facezdatam(i-4,j-4,5), i, j
				end if 
			end do
		end do
	else if ((zCoord(blkLimits(HIGH,KAXIS)) <= (maxZ + dz(5)*0.5)+error) .OR. (zCoord(blkLimits(HIGH,KAXIS))  >= (minZ + dz(5)*0.5)-error)) then 
		do i = (blkLimits(LOW,IAXIS)),(blkLimits(HIGH,IAXIS))
			do j = (blkLimits(LOW,JAXIS)),(blkLimits(HIGH,JAXIS))
				LFLUX_Z = facezdatam(i-4,j-4,blkLimits(HIGH,KAXIS)-4)*solnData(MAGZ_VAR,i,j,blkLimits(HIGH,KAXIS)) + LFLUX_Z
			end do
		end do
	end if
	! n = blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)
	print *, blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)

     deallocate(dx)
     deallocate(dy)
     deallocate(dz)
	 deallocate(facexdatam)
	 deallocate(facexdatap)
	 deallocate(faceydatam)
	 deallocate(faceydatap)
	 deallocate(facezdatam)
	 deallocate(facezdatap)
	 
 end do
 call MPI_Reduce (LFLUX_X, FLUX_X, 1,  FLASH_REAL, MPI_SUM, & 
       &                MASTER_PE, io_globalComm, MPI_error1)
 call MPI_Reduce (LFLUX_Y, FLUX_Y, 1,  FLASH_REAL, MPI_SUM, & 
       &                MASTER_PE, io_globalComm, MPI_error1)
call MPI_Reduce (LFLUX_Z, FLUX_Z, 1,  FLASH_REAL, MPI_SUM, & 
       &                MASTER_PE, io_globalComm, MPI_error1)
   if (io_globalMe  == MASTER_PE) then
		print *, FLUX_X, FLUX_Y, FLUX_Z
	end if
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)
  deallocate(xCoord)
  deallocate(yCoord)
  deallocate(zCoord)
return
end subroutine Simulation_adjustEvolution
