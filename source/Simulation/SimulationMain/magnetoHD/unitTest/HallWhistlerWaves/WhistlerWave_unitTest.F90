!!
!! NAME
!!
!!  WhistlerWave_unitTest
!!
!! SYNOPSIS
!!
!!
!!
!!
!!
!! DESCRIPTION
!!
!!  This routine compares the measured dispersion of Hall Whistler waves
!!  using a discrete Fourier transform method
!!  to the expected dispersion via a dispersion relation.
!!
!! NOTES
!!
!!
!!
!!***

module WhistlerWave_unitTest
    use PhysicalConstants_interface, ONLY: PhysicalConstants_get

contains

    Subroutine WhistlerWave_compareDispersion(time)
        use Grid_interface, ONLY: Grid_getBlkIndexLimits, &
                                  Grid_getCellCoords, &
                                  Grid_getBlkPtr, &
                                  Grid_getBlkData, &
                                  Grid_getListOfBlocks, &
                                  Grid_releaseBlkPtr
        use Logfile_interface, ONLY: Logfile_stamp, Logfile_close
        use Simulation_data, ONLY: sim_BxAmbient, &
                                   sim_modeNumb, &
                                   sim_neAmbient
        use Driver_data, ONLY: dr_tmax, dr_dtinit, dr_dt, dr_globalMe
        use Grid_data, ONLY: gr_imax
#include "constants.h"
#include "Flash.h"

        implicit none

        ! declare variables
        real, intent(IN)                     :: time
        real, save, dimension(2, 120)        :: by0, byf ! will be table of (x, by)
        real                                 :: L1err, measure_Disp, expect_Disp
        real                                 :: c, e, loc_PI
        real                                 :: x0, neScaleFac, ne
        complex                              :: u0, uf
        ! block/data variables
        integer                              :: blockCount
        integer, dimension(MAXBLOCKS)        :: blockList
        integer, dimension(LOW:HIGH, MDIM)   :: blkLimits
        integer, dimension(LOW:HIGH, MDIM)   :: blkLimitsGC
        integer                              :: i, j, n, m, blockID, count
        integer                              :: ix, iy, iz
        real, pointer, dimension(:, :, :, :) :: U
        real, allocatable                    :: xcent(:)
        ! for file writing
        integer                              :: temp
        character(len=20)                    :: fileName
        integer, dimension(4)                :: prNum

        call PhysicalConstants_get("speed of light", c)
        call PhysicalConstants_get("electron charge", e)
        call PhysicalConstants_get("pi", loc_PI)

        count = 0
        ! if time is effectively 0 then set by0
        if (time <= dr_dtinit) then
            call Grid_getListOfBlocks(LEAF, blockList, blockCount)
            !     Begin loop through blocks
            do i = 1, blockCount

                blockID = blockList(i)
                !     Get block data from current block
                call Grid_getBlkPtr(blockID, U, CENTER)
                call Grid_getBlkIndexLimits(blockId, blkLimits, blkLimitsGC)
                allocate (xcent(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                call Grid_getCellCoords(IAXIS, blockID, CENTER, .FALSE., &
                                        xcent, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)

                ! Begin slice to retrieve magnetic field data
                iz = blkLimits(LOW, KAXIS)
                iy = blkLimits(LOW, JAXIS)

                do ix = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
                    ! if the x-coordinate is in the cell of sliceXloc.
                    ! 0.08... comes from half of the cell width.
                    by0(1, count + 1) = xcent(ix)            ! sets y coordinate
                    by0(2, count + 1) = U(MAGY_VAR, ix, iy, iz) ! sets by
                    count = count + 1
                end do ! ix
                !     End axis loop
                deallocate (xcent)
                call Grid_releaseBlkPtr(blockID, U, CENTER)

            end do ! i=1, blockCount

            if (count > 0) then
                print *, "by_0 is loaded."
            end if

            ! by0 is now set. need to set byf
        end if

        ! Check that we haven't already compared the dispersion
        count = 0
        if (time >= dr_tmax) then

            ! !!!!!!! calculate expected dispersion !!!!!!!

            c = c*1.0e-9 ! convert to cm/ns
            expect_Disp = loc_PI*sim_BxAmbient*sim_modeNumb**2*c &
                          /(gr_imax**2*sim_neAmbient*e)

            ! !!!!!!! calculate measured dispersion !!!!!!!
            call Grid_getListOfBlocks(LEAF, blockList, blockCount)
            !     !     Begin loop through blocks
            do i = 1, blockCount
                blockID = blockList(i)
                !     Get block data from current block
                call Grid_getBlkPtr(blockID, U, CENTER)
                call Grid_getBlkIndexLimits(blockId, blkLimits, blkLimitsGC)
                allocate (xcent(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS)))
                call Grid_getCellCoords(IAXIS, blockID, CENTER, .FALSE., &
                                        xcent, blkLimits(HIGH, IAXIS) - blkLimits(LOW, IAXIS) + 1)

                ! Begin slice to retrieve magnetic field data

                iz = blkLimits(LOW, KAXIS)
                iy = blkLimits(LOW, JAXIS)

                do ix = blkLimits(LOW, IAXIS), blkLimits(HIGH, IAXIS)
                    byf(1, count + 1) = xcent(ix)
                    byf(2, count + 1) = U(MAGY_VAR, ix, iy, iz) ! sets by
                    count = count + 1
                end do ! ix
                !     End axis loop
                deallocate (xcent)
                call Grid_releaseBlkPtr(blockID, U, CENTER)

            end do ! i=1, blockCount

            if (count > 0) then

                !     Create file names for test result per proc
                temp = dr_globalMe
                do i = 1, 4
                    prNum(i) = mod(temp, 10)
                    temp = temp/10
                end do
                filename = "unitTest_"//char(48 + prNum(4))//char(48 + prNum(3))// &
                           char(48 + prNum(2))//char(48 + prNum(1))

                open (2, file=fileName)
                write (2, '("P",I0)') dr_globalMe

                print *, "by_f is loaded."
                print *, "Calculating measured dispersion between by_0 and by_f..."
                u0 = dft(by0(2, :), sim_modeNumb)
                uf = dft(byf(2, :), sim_modeNumb)
                ! time btwn by0,byf -> convert to ns
                measure_Disp = real(cmplx(0.0, 1.0/((dr_tmax - dr_dtinit)*1.0e9))*log(uf/u0))
                L1err = abs(expect_Disp - measure_Disp)

                print *, "expected Dispersion:", expect_Disp, "rad/ns"
                print *, "measured Dispersion:", measure_Disp, "rad/ns"
                print *, "L1 error: ", L1err, "rad/ns"
            end if

            ! compare measured and expected dispersion
            if (L1err/expect_Disp .le. 1.0e-1) then
                write (2, '("Whistler wave unitTest PASSED!  all results conformed with expected values.")')
                write (*, '("Whistler wave unitTest PASSED!  all results conformed with expected values.")')
                call Logfile_stamp("Whistler wave unitTest PASSED!")
                write (2, *) '"L1/expectedDispersion" for this process: ', L1err/expect_Disp
            else
                write (2, '("Whistler wave unitTest FAILED!")')
                write (*, '("Whistler wave unitTest FAILED!")')
                call Logfile_stamp("Whistler wave unitTest FAILED!")
                write (2, *) '"L1/expectedDispersion" for this process: ', L1err/expect_Disp
                print *, '"L1/expectedDispersion" for this process: ', L1err/expect_Disp
            end if ! L1err .le.
        end if ! if ((time >= dr_tmax)

        call Logfile_close()
        return
    end subroutine WhistlerWave_compareDispersion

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
