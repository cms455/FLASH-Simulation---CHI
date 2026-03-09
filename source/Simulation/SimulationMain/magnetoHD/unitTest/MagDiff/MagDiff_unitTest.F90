!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/MagDiffCylindricalRagelike/MagDiff_unitTest
!!
!! NAME
!!
!!  MagDiff_unitTest
!!
!! SYNOPSIS
!!
!!  use MagDiff_unitTest, ONLY: MagDiff_compareMagZ
!!
!!  call MagDiff_unitTest(real(IN)::time, LOGICAL(INOUT)::checkedMagZ)
!!
!! DESCRIPTION
!!
!!  This routine compares the output of the MHD MagDiff
!!  test in cylindrical coordinates to the analytic
!!  solution with a linearly interpolated goodness 
!!  of fit
!!
!! NOTES
!!
!!
!!
!!***

module MagDiff_unitTest

  contains

    Subroutine MagDiff_compareMagZ(time,checkedMagZ,setMAGA)
           use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                                      Grid_getCellCoords, &
                                      Grid_getBlkPtr, &
                                      Grid_getBlkData, &
                                      Grid_getListOfBlocks, &
                                      Grid_releaseBlkPtr
          use Driver_data, ONLY: dr_globalMe
          use Logfile_interface,   ONLY : Logfile_stamp, Logfile_close
          use Simulation_data, ONLY : sim_solnFile, sim_gaussComp
          
#include "constants.h"
#include "Flash.h"

    implicit none
        
    real, intent(IN)                  :: time
    logical, intent(INOUT)            :: checkedMagZ
    logical, intent(IN), optional     :: setMAGA
    integer                           :: blockCount
    integer                           :: temp
    real                              :: ChiSquare, interp_slope, interp_b
    real                              :: expect_magz, Vtot, rCentroid
    integer, dimension(MAXBLOCKS)     :: blockList
    integer, dimension(LOW:HIGH,MDIM) :: blkLimits
    integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGC
    integer                           :: i,n,m,blockID
    integer                           :: ix,iy,iz
    integer, dimension(MDIM)             :: dataSize
    real, pointer, dimension(:,:,:,:) :: U
    real, allocatable                 :: xcent(:), ycent(:)
    integer,  parameter                          ::  Npts=999
    real, dimension(0:Npts)             :: an_magz, an_x
    character(len=20)                 :: fileName
    integer,dimension(4)              :: prNum
    real, allocatable :: cellVolumes(:,:,:)
    logical :: setMAGALoc
    real :: errTol

    if (present(setMAGA)) then
       setMAGALoc = setMAGA
    else
       setMAGALoc = .false.
    endif

    !     Open file of expected values and read to array
    OPEN (1, FILE = sim_solnFile, STATUS="OLD") 
    do i=0,Npts
        read(1,*) an_x(i),an_magz(i)          
    enddo

    if (.not. setMAGALoc) then
       !     Create file names for test result per proc
       temp = dr_globalMe
       do i = 1,4
           prNum(i)= mod(temp,10)
           temp = temp/10
       end do
       filename = "unitTest_"//char(48+prNum(4))//char(48+prNum(3))//&
                                       char(48+prNum(2))//char(48+prNum(1))
    
       open(2,file=fileName)
       write(2,'("P",I0)') dr_globalMe
    endif
    
    call Grid_getListOfBlocks(LEAF,blockList,blockCount)


    ChiSquare = 0.
    Vtot = 0.
    !     Begin loop through blocks
    do i=1,blockCount
        blockID = blockList(i)

        !     Get block data from current block 
        call Grid_getBlkPtr(blockID,U,CENTER)  
        call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)

        datasize(1:MDIM) = blkLimits(HIGH,1:MDIM) - blkLimits(LOW,1:MDIM)+1         
        allocate(xcent(blkLimits(LOW, IAXIS) : blkLimits(HIGH, IAXIS)))
        allocate(ycent(blkLimits(LOW, JAXIS) : blkLimits(HIGH, JAXIS)))

        call Grid_getCellCoords(IAXIS, blockID, CENTER, .FALSE., &
                    xcent, blkLimits(HIGH, IAXIS)-blkLimits(LOW, IAXIS)+1)
        call Grid_getCellCoords(JAXIS, blockID, CENTER, .FALSE., &
                    ycent, blkLimits(HIGH, JAXIS)-blkLimits(LOW, JAXIS)+1)

        allocate(cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
             blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
             blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)))
        call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR,          &
             blkLimits(LOW,:), cellVolumes,datasize)      

        !     Begin loops through axis to retrieve magz's
        do ix = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
          do iy = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
            do iz = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
            
            m=0
            if (sim_gaussComp==3) then   !! 2D disk
               !! analytic solution is cylindrically radial, so we need to use the
               !! correct radius which has r=0 at a rotated y-axis
               rCentroid = xcent(ix)*cos(PI/4.) + ycent(iy)*sin(PI/4.)
            else
               !! analytic solution is in x-direction, and already
               !! has the offset, so we can use the x-positions as-is
               rCentroid  = xcent(ix)
            endif

            if (rCentroid > 0.) then
                !     Sort the data into the expected array to find closest data
                !     point.  m = index of x value in expected array <= numerical x
                ! rCentroid = xcent(ix)
                do n = 0,Npts-1
                    if ((rCentroid.ge.an_x(n).and.rCentroid.lt.an_x(n+1))) m=n
                enddo
                if (rCentroid.ge.an_x(Npts)) m=Npts-1 


                ! find interpolated slope of interval around xcent
                interp_slope = (an_magz(m)-an_magz(m+1))/(an_x(m)-an_x(m+1))
                
                ! find y-intercept of linear interpolation of interval
                interp_b = an_magz(m) - an_x(m)*interp_slope 
                
                ! calculate expected magz from linear interpolation
                expect_magz = rCentroid*interp_slope + interp_b

                U(MAGA_VAR,ix,iy,iz) = expect_magz

                ! add error to ChiSquare
                Vtot = Vtot + cellVolumes(ix,iy,iz)
                if (sim_gaussComp == 3) then   !! 2D disk
                   ChiSquare = ChiSquare + &
                       abs((sqrt(U(MAGX_VAR,ix,iy,iz)**2+U(MAGY_VAR,ix,iy,iz)**2)  &
                       - expect_magz )/(expect_magz + 1.0e-36))*cellVolumes(ix,iy,iz)
                else
                   ChiSquare = ChiSquare + abs((U(MAGY_VAR, ix, iy, iz) + 1.0 &
                       - expect_magz - 1.0)/(expect_magz + 1.0))*cellVolumes(ix,iy,iz)
                endif                
            endif
            enddo    
          enddo
        enddo
        !     End axis loop
        deallocate(xcent)
        deallocate(ycent)
        deallocate(cellVolumes)
        call Grid_releaseBlkPtr(blockID,U,CENTER)
    
        
    enddo

    if (.not. setMAGALoc) then
       !! For the AMR test(s), use a different Vtot
       errTol = 6.e-3 
#ifdef FLASH_GRID_PARAMESH
       Vtot = 10.**NDIM   !! xmax*ymax*zmax
       if (sim_gaussComp == 0) errTol = 3.e-3  !! the explicit solver is a bit more accurate 
#endif

       ChiSquare = ChiSquare/Vtot
       print *, ChiSquare
       !     Output to unitTest_#### files whether pass or fail
       if (ChiSquare .le. errTol) then
           write(2,'("MagDiff unitTest PASSED!  all results conformed with expected values.")')
           write(*,'("MagDiff unitTest PASSED!  all results conformed with expected values.")')
           call Logfile_stamp( "MagDiff unitTest PASSED!")
           write(2,*) '"ChiSquare" for this process: ', ChiSquare
           if (dr_globalMe==MASTER_PE) &
                print *, '"ChiSquare" for the master process: ', ChiSquare
       else
           write(2,'("MagDiff unitTest FAILED!")')
           write(*,'("MagDiff unitTest FAILED!")')
           call Logfile_stamp( "MagDiff unitTest FAILED!")
           write(2,*) '"ChiSquare" for this process: ', ChiSquare
           print *,   '"ChiSquare" for process',dr_globalMe,': ', ChiSquare
       endif

       ! Claim that this test was already performed
       checkedMagZ = .true.

       close(2)
       call Logfile_close()
    endif

    close(1)

    return
end subroutine MagDiff_compareMagZ
end module
