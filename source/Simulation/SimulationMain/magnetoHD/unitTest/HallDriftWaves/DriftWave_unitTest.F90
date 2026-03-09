!!
!! NAME
!!
!!  DriftWave_unitTest
!!
!! SYNOPSIS
!!
!!
!!
!!
!!
!! DESCRIPTION
!!
!!  This routine compares the measured dispersion of Hall Drift waves
!!  using a discrete Fourier transform method
!!  to the expected dispersion via a dispersion relation.
!!
!! NOTES
!!
!!
!!
!!***

module DriftWave_unitTest
    use PhysicalConstants_interface, ONLY: PhysicalConstants_get

contains

    Subroutine DriftWave_compareDispersion(time)
        use Grid_interface, ONLY: Grid_getBlkIndexLimits, &
                                  Grid_getCellCoords, &
                                  Grid_getBlkPtr, &
                                  Grid_getBlkData, &
                                  Grid_getListOfBlocks, &
                                  Grid_releaseBlkPtr
        use Logfile_interface, ONLY: Logfile_stamp, Logfile_close
        use Simulation_data, ONLY: sim_x0, sim_dx0, sim_BxAmbient, &
                                   sim_Artwood, sim_modeNumb, sim_sliceXloc
        use Driver_data, ONLY: dr_tmax, dr_dtinit, dr_dt, dr_globalMe
        use Grid_data, ONLY: gr_jmax

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"


        ! declare variables
        real, intent(IN)                  :: time
        real, save, dimension(2, 120)     :: bz0, bzf ! will be table of (y, bz)
        real                              :: L1err, measure_Disp, expect_Disp
        real                              :: c, e
        real                              :: x0, neScaleFac, ne
        real, save                        :: actualXSlice
        complex                           :: u0, uf
        ! block/data variables
        integer                           :: blockCount
        integer, dimension(MAXBLOCKS)     :: blockList
        integer, dimension(LOW:HIGH,MDIM) :: blkLimits
        integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGC
        integer                           :: i, j, n, m, blockID, count
        integer                           :: ix, iy, iz
        real, pointer, dimension(:,:,:,:) :: U
        real, allocatable                 :: xcent(:), ycent(:), xL(:), xR(:)
        ! for file writing
        integer                           :: temp
        character(len=20)                 :: fileName
        integer, dimension(4)             :: prNum
        logical :: pass

        !communication thingies
        integer :: rank, size, ierr
        logical, allocatable, dimension(:) :: glb_pass

        call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
        call MPI_COMM_SIZE(MPI_COMM_WORLD, size, ierr)
        allocate(glb_pass(size))
        pass = .false.

        call PhysicalConstants_get("speed of light", c)
        call PhysicalConstants_get("electron charge", e)

        count = 0
        ! if time is effectively 0 then set bz0
        if (time <= dr_dtinit) then
            call Grid_getListOfBlocks(LEAF, blockList, blockCount)
            !     Begin loop through blocks
            do i = 1, blockCount

                blockID = blockList(i)
                !     Get block data from current block
                call Grid_getBlkPtr(blockID, U, CENTER)
                call Grid_getBlkIndexLimits(blockId, blkLimits, blkLimitsGC)
                allocate (xcent(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                allocate (xL(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                allocate (xR(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                allocate (ycent(blkLimits(LOW, JAXIS):blkLimits(HIGH, JAXIS)))
                call Grid_getCellCoords(IAXIS, blockID, CENTER, .FALSE., &
                                        xcent, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)
                call Grid_getCellCoords(IAXIS, blockID, LEFT_EDGE, .FALSE., &
                                        xL, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)
                call Grid_getCellCoords(IAXIS, blockID, RIGHT_EDGE, .FALSE., &
                                        xR, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)
                call Grid_getCellCoords(JAXIS, blockID, CENTER, .FALSE., &
                                        ycent, blkLimits(HIGH, JAXIS) - blkLimits(LOW, JAXIS) + 1)

                ! Begin slice to retrieve magnetic field data
                iz = blkLimits(LOW, KAXIS)

                do ix = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
                    ! if the x-coordinate is in the cell of sliceXloc.
                    ! 0.08... comes from half of the cell width.
                    ! if (((sim_sliceXloc - 0.083332) < xcent(ix)) .and. (xcent(ix) .le. (sim_sliceXloc + 0.083336))) then
                    if ((xL(ix) .le. sim_sliceXloc) .and. (sim_sliceXloc .le. xR(ix))) then
                        ! print *, blockID
                        actualXSlice = xcent(ix) ! sets the cell x-coordinate of the slice
                        do iy = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
                            bz0(1, count + 1) = ycent(iy)            ! sets y coordinate
                            bz0(2, count + 1) = U(MAGZ_VAR, ix, iy, iz) ! sets Bz
                            count = count + 1
                        end do ! iy
                    end if
                end do ! ix
                !     End axis loop
                deallocate (xcent)
                deallocate (xL)
                deallocate (xR)
                deallocate (ycent)
                call Grid_releaseBlkPtr(blockID, U, CENTER)

            end do ! i=1, blockCount

            if (count > 0) then
                print *, "Bz_0 is loaded."
            end if
            ! bz0 is now set. need to set bzf
        end if

        count = 0
        if (time >= dr_tmax) then
        !!!!!!! calculate expected dispersion !!!!!!!

            c = c*1.0e-9 ! convert to cm/ns
            x0 = (actualXSlice - sim_x0)/sim_dx0
            neScaleFac = 0.5*(1 + sim_Artwood + (1 - sim_Artwood)*tanh(x0))
            ne = 1.0e13*neScaleFac
            expect_Disp = sim_BxAmbient*sim_modeNumb*c &
                          /(2*gr_jmax*e*ne*sim_dx0)

        !!!!!!! calculate measured dispersion !!!!!!!
            call Grid_getListOfBlocks(LEAF, blockList, blockCount)
            !     Begin loop through blocks
            do i = 1, blockCount

                blockID = blockList(i)
                !     Get block data from current block
                call Grid_getBlkPtr(blockID, U, CENTER)
                call Grid_getBlkIndexLimits(blockId, blkLimits, blkLimitsGC)
                allocate (xcent(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                allocate (xL(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                allocate (xR(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                allocate (ycent(blkLimits(LOW, JAXIS):blkLimits(HIGH, JAXIS)))
                call Grid_getCellCoords(IAXIS, blockID, CENTER, .FALSE., &
                                        xcent, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)
                call Grid_getCellCoords(JAXIS, blockID, CENTER, .FALSE., &
                                        ycent, blkLimits(HIGH, JAXIS) - blkLimits(LOW, JAXIS) + 1)
                call Grid_getCellCoords(IAXIS, blockID, LEFT_EDGE, .FALSE., &
                                        xL, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)
                call Grid_getCellCoords(IAXIS, blockID, RIGHT_EDGE, .FALSE., &
                                        xR, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)

                ! Begin slice to retrieve magnetic field data
                iz = blkLimits(LOW, KAXIS)

                do ix = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
                    ! if the x-coordinate is in the cell of sliceXloc.
                    ! 0.08... comes from half of the cell width.
                    ! if (((sim_sliceXloc - 0.083332) < xcent(ix)) .and. (xcent(ix) .le. (sim_sliceXloc + 0.083336))) then
                    if ((xL(ix) .le. sim_sliceXloc) .and. (sim_sliceXloc .le. xR(ix))) then
                        ! print *, blockID
                        do iy = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
                            bzf(1, count + 1) = ycent(iy)            ! sets y coordinate
                            bzf(2, count + 1) = U(MAGZ_VAR, ix, iy, iz) ! sets Bz
                            count = count + 1
                        end do ! iy
                    end if
                end do ! ix
                !     End axis loop
                deallocate (xcent)
                deallocate (xL)
                deallocate (xR)
                deallocate (ycent)
                call Grid_releaseBlkPtr(blockID, U, CENTER)

            end do ! i=1, blockCount

            if (count > 0) then

                !     Create file names for test result per proc

                print *, "Bz_f is loaded."
                print *, "Calculating measured dispersion between Bz_0 and Bz_f..."
                print *, "Taking slice at x =", actualXSlice, "cm"
                u0 = dft(bz0(2, :), sim_modeNumb)
                uf = dft(bzf(2, :), sim_modeNumb)
                ! time btwn bz0,bzf -> convert to ns
                measure_Disp = -1.0*real(cmplx(0.0, 1.0/((dr_tmax - dr_dtinit)*1.0e9))*log(uf/u0))
                L1err = abs(expect_Disp - measure_Disp)

                print *, "expected Dispersion:", expect_Disp, "rad/ns"
                print *, "measured Dispersion:", measure_Disp, "rad/ns"
                print *, "L1 error: ", L1err, "rad/ns"

                ! compare measured and expected dispersion
                if (L1err .le. 1.e-3) then
                    ! write (2, '("Drift wave unitTest PASSED!  all results conformed with expected values.")')
                    ! write (*, '("Drift wave unitTest PASSED!  all results conformed with expected values.")')
                    ! call Logfile_stamp("Drift wave unitTest PASSED!")
                    write (2, *) '"L1/expectedDispersion" for this process: ', L1err/expect_Disp
                    pass = .true.
                else
                    ! write (2, '("Drift wave unitTest FAILED!")')
                    ! write (*, '("Drift wave unitTest FAILED!")')
                    ! call Logfile_stamp("Drift wave unitTest FAILED!")
                    ! write (2, *) '"L1/expectedDispersion" for this process: ', L1err/expect_Disp
                    print *, '"L1/expectedDispersion" for this process: ', L1err/expect_Disp
                    ! ! might need to write to file
                end if ! L1err .le.
            end if
        call MPI_ALLGATHER(pass, 1, MPI_LOGICAL, glb_pass, 1, MPI_LOGICAL, MPI_COMM_WORLD, ierr)
        temp = dr_globalMe
        do i = 1, 4
            prNum(i) = mod(temp, 10)
            temp = temp/10
        end do
        filename = "unitTest_"//char(48 + prNum(4))//char(48 + prNum(3))// &
                   char(48 + prNum(2))//char(48 + prNum(1))

        open (2, file=fileName)
        write (2, '("P",I0)') dr_globalMe
        if (any(glb_pass)) then
             write (2, '("Drift wave unitTest PASSED!  all results conformed with expected values.")')
             write (*, '("Drift wave unitTest PASSED!  all results conformed with expected values.")')
             call Logfile_stamp("Drift wave unitTest PASSED!")
        else
             write (2, '("Drift wave unitTest FAILED!")')
             write (*, '("Drift wave unitTest FAILED!")')
             call Logfile_stamp("Drift wave unitTest FAILED!")
        endif
        end if ! if ((time >= dr_tmax)


        call Logfile_close()
        return
    end subroutine DriftWave_compareDispersion

    complex function dft(arr, k)

        ! declare variables
        integer, intent(IN) :: k ! mode number for dft
        ! Size is 120 b/c 5 x-blocks * 24 cells per x-block.
        real, dimension(120), intent(IN) :: arr(:) ! array the dft is being taken of.
        complex :: dft_i, dft_f
        integer :: i, arrSize
        real    :: loc_PI
        call PhysicalConstants_get("pi", loc_PI)

        ! define variables
        arrSize = size(arr)
        dft_i = (0, 0)
        dft_f = (0, 0)

        do i = 1, arrSize
            dft_i = cmplx(arr(i)*cos(2.0*loc_PI* &
                                       k*i/arrSize), -1.0*arr(i) &
                            *sin(2.0*PI*k*i/arrSize))
            dft_f = dft_i + dft_f
        end do

        dft = dft_f
    end function dft
end module
