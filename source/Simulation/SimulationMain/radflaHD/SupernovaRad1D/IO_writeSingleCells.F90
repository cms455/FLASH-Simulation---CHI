!!****if* source/Simulation/SimulationMain/radflaHD/SupernovaRad1D/IO_writeSingleCells
!!
!!  NAME 
!!
!!  IO_writeSingleCells
!!
!!  SYNOPSIS
!!
!!  call IO_writeSingleCells( integer(IN) :: nblk,
!!                 integer(IN) :: blklst(nblk))
!!
!!  DESCRIPTION 
!!      Write data for one or several single cells to a file.
!!
!! ARGUMENTS
!!
!!   nblk   : The number of blocks in the list
!!   blklst : The current list of relevant blocks
!!
!!***
#define DEBUG_GRID_GCMASK

#define RADFLUX_WRITE_FILE "lum.dat"
#define RADFLUX_WRITE_SUFFIX ".dat"
subroutine IO_writeSingleCells(nblk, blklst)
  use io_wsData, ONLY: rt_gcMask => io_wsGcMask, rt_gcMaskSize => io_wsGcMaskSize, &
       io_wsDoLuminosity, io_wsSpeedlt
  use io_wsData, ONLY  : io_globalMe, io_globalNumProcs, io_meshMe
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
       Grid_getBlkIndexLimits, Grid_fillGuardCells
#include "Flash.h"
#ifdef RADFLUX_WRITE_FILE
  use Grid_interface, ONLY : Grid_getCellCoords
  use Driver_interface, ONLY : Driver_getSimTime
#endif
  use Diffuse_interface, ONLY: Diffuse_solveScalar, &
       Diffuse_fluxLimiter, Diffuse_setContextInfo
  use RadTrans_interface, ONLY: RadTrans_planckInt, RadTrans_sumEnergy
  use Eos_interface, ONLY: Eos_wrapped, Eos_guardCells
  use Opacity_interface, ONLY: Opacity
  use Timers_interface, ONLY : Timers_start, Timers_stop 
#ifdef DEBUG_GRID_GCMASK
  use Logfile_interface, ONLY: Logfile_stampVarMask
#endif

  use Driver_interface, ONLY : Driver_computeCellLocations
  use Driver_interface, ONLY : Driver_abortFlash

  implicit none

#include "constants.h"

#ifdef RADFLUX_WRITE_FILE
  interface
     integer function ut_getFreeFileUnit ()
     end function ut_getFreeFileUnit
  end interface
#endif

  integer, intent(in) :: nblk
  integer, intent(in) :: blklst(nblk)

  real,parameter :: pi = PI
  integer,parameter :: nLocations = 6
  real,parameter :: xReference = 0.0 ! X-coord (radius) of reference point

  ! Local variables:
  integer :: blockID, i, j, k, l
  integer :: blkLimitsGC(LOW:HIGH,MDIM), blkLimits(LOW:HIGH,MDIM)
  real, pointer   :: blkPtr(:,:,:,:)
#ifdef RADFLUX_WRITE_FILE
  real    :: simTime, simTimeOffset
  real    :: condLast, condPrev, uradLast, uradPrev
  integer :: funit, iostat
  logical :: cellIsLocal(nLocations)
  integer :: cellLocation(5,nLocations)
#ifdef FIXEDBLOCKSIZE
    real, dimension(GRID_IHI_GC) :: xCenter, xRight
#else
    real,ALLOCATABLE,dimension(:) :: xCenter, xRight
#endif
#endif
  character(len=MAX_STRING_LENGTH) :: fullname

  ! Physical constants:
  real :: C  ! Speed of light [cm/s]
  real :: Cinv, rad_phot


#ifdef DEBUG_GRID_GCMASK
  logical,save :: gcMaskLogged =.FALSE.
#else
  logical,parameter :: gcMaskLogged =.TRUE.
#endif
  integer :: kk1d, kk2d, kk3d
  !=========================================================================
  if(.not. io_wsDoLuminosity) return

  call Timers_start("IO_writeSingleCells") 

  kk1d = 0; kk2d = 0; kk3d = 0

  ! Load physical constants:
  C  = io_wsSpeedlt;  Cinv = 1.0/C



#ifdef DEBUG_GRID_GCMASK
  if (.NOT.gcMaskLogged) then
     rt_gcMask(:) = .FALSE.
     rt_gcMask(ERAD_VAR) = .TRUE.
     call Logfile_stampVarMask(rt_gcMask, .FALSE., '[IO_writeSingleCells]', 'gcNeed')
  end if
#endif
  call Grid_fillGuardCells(CENTER,ALLDIR,minLayers=1,selectBlockType=LEAF, &
                           maskSize=rt_gcMaskSize, mask=rt_gcMask, &
                           makeMaskConsistent=.TRUE., &
                           eosMode=MODE_DENS_EI_RAD,  &
                           unitReadsMeshDataOnly=.TRUE., &
                           doLogMask=.NOT.gcMaskLogged)
#ifdef DEBUG_GRID_GCMASK
  if (.NOT.gcMaskLogged) then
     gcMaskLogged = .TRUE.
  end if
#endif

#if(0)
  do lb = 1, nblk
     call Eos_guardCells(MODE_DENS_EI_GATHER,blklst(lb),corners=.FALSE.,&
       layers=(/1,0,0/), skipSrl=.TRUE.)
  end do

#endif


  call Driver_computeCellLocations(nLocations, cellIsLocal, cellLocation, nblk, blklst)

  call Driver_getSimTime(simTime)


  do l = 1, nLocations

     if (.NOT. cellIsLocal(l)) CYCLE

!!$     blockID = blklst(lb)
     blockID = cellLocation(4,l)
     !print*,'cellLoc#',l,':',cellLocation(:,l),' @',io_globalMe

     if (blockID < 0) CYCLE

     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
     call Grid_getBlkPtr(blockID, blkPtr)
     

#ifdef RADFLUX_WRITE_FILE
     if (io_globalMe == io_meshMe .AND. blockID .LE. MAXBLOCKS) then
#ifndef FIXEDBLOCKSIZE
        allocate(xCenter(blkLimitsGC(HIGH,IAXIS)))
        allocate(xRight (blkLimitsGC(HIGH,IAXIS)))
#endif
        call Grid_getCellCoords(IAXIS,blockID, CENTER,    .true.,xCenter, blkLimitsGC(HIGH,IAXIS))
        call Grid_getCellCoords(IAXIS,blockID, RIGHT_EDGE,.true.,xRight,  blkLimitsGC(HIGH,IAXIS))
        i = cellLocation(1,l)
        j = cellLocation(2,l)
        k = cellLocation(3,l)

        funit = ut_getFreeFileUnit()
        call concatStringWithInt("lum", l, fullname)
        fullname = trim(fullname) // trim(RADFLUX_WRITE_SUFFIX)

        open(funit, file=trim(fullname), position='APPEND', status='OLD', iostat=ioStat)
        if(ioStat .NE. 0) then
           !print *, 'FILE FOUND'
           open(funit, file=trim(fullname), position='APPEND')
        endif
        uradLast = blkPtr(DENS_VAR,i  ,j,k) * &
                   blkPtr(ERAD_VAR,i  ,j,k)
        uradPrev = blkPtr(DENS_VAR,i-1,j,k) * &
                   blkPtr(ERAD_VAR,i-1,j,k)
        condLast = blkPtr(COND_VAR,i  ,j,k)
        condPrev = blkPtr(COND_VAR,i-1,j,k)
        simTimeOffset = (xReference - xCenter(i)) * Cinv !take travel time of light into account

        !call Simulation_locatePhotosphere(rad_phot)
        write(funit,*) simTime, 4.0*pi*C* xCenter(i  )**2*uradLast , &
                               -4.0*pi  * xRight (i-1)**2*0.5*(condPrev+condLast)*(uradLast-uradPrev) &
                                / (xRight(i) - xRight(i-1)) ,        &
                       simTime + simTimeOffset, &
                                blkPtr(TEMP_VAR,i  ,j,k)    ,        &
                                blkPtr(TRAD_VAR,i  ,j,k)

        close(funit, status='KEEP')
#endif

#ifndef FIXEDBLOCKSIZE
        deallocate(xCenter)
        deallocate(xRight )
#endif
     end if

     call Grid_releaseBlkPtr(blockID, blkPtr)

  end do

  call Timers_stop("IO_writeSingleCells") 

  return

end subroutine IO_writeSingleCells
