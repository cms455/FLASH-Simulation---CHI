!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/DaviesWenThel/Simulation_initBlock
!!
!! NAME
!!
!!  Simulation_initBlock
!!
!!
!! SYNOPSIS
!!
!!  Simulation_initBlock(integer(in) :: blockID) 
!!                       
!!
!!
!!
!! DESCRIPTION
!!
!!  
!!  Initializes fluid data for a specified block.
!! 
!! ARGUMENTS
!!
!!  blockID -          the number of the block to update
!!
!! 
!!
!!***


subroutine Simulation_initBlock(blockID)

  use Simulation_data
  use Thermoelectric_interface, ONLY : Thermoelectric_fullState
  use Thermoelectric_data, ONLY : thel_z, thel_chi
  use Driver_data, ONLY: dr_globalMe
  use Logfile_interface,   ONLY : Logfile_stamp, Logfile_close
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords, &
                             Grid_getBlkPtr,     &
                             Grid_releaseBlkPtr

  implicit none

#include "constants.h"
#include "Flash.h"
#include "Eos_components.h"


  !!$ Arguments -------------------
  integer, intent(in) :: blockID
  !!$------------------------------

  real, pointer, dimension(:,:,:,:) :: solnData
  integer :: i, j, k, nz, nchi
  real, allocatable :: zvalues(:), chivalues(:)
  real, allocatable :: davieswen_coeffs(:,:,:), flash_coeffs(:,:,:)
  real :: betaPar, betaPerp, betaCross, betaNew, errTol, relErr
  logical :: passed, gpassed
  character(len=MAX_STRING_LENGTH) :: dummy, dir, coeffName
  character(len=MAX_STRING_LENGTH) :: fName
  logical :: fExists  
  integer :: fUnit
  integer :: ut_getFreeFileUnit
  integer :: temp
  integer,dimension(4)              :: prNum


!------------------------------------------------------------------------------

  call Grid_getBlkPtr(blockID,solnData,CENTER)
  solnData(:,:,:,:) = 1.

  !! Read in pre-calculated coefficient data from file
  fName = "davieswen_coeffs.dat"
  inquire(file=fName, exist=fExists)
  fUnit = ut_getFreeFileUnit()
  open(unit=fUnit, file=fName, status='OLD')
  read(fUnit,*) nz, nchi
  allocate(zvalues(nz))
  allocate(chivalues(nchi))
  allocate(davieswen_coeffs(nz,nchi,4))
  allocate(flash_coeffs(nz,nchi,4))
  do k=1, 4   !! k=1,2,3,4 is par, perp, cross, new
     read(fUnit,*) dummy
     !! par coeffs are independent of and do not list chi values
     if (k /= 1) read(fUnit,*) chivalues(:)
     do i=1, nz
        if (k /= 1) then
           read(fUnit,*) zvalues(i), davieswen_coeffs(i,:,k)
        else
           read(fUnit,*) zvalues(i), davieswen_coeffs(i,1,k)
           davieswen_coeffs(i,2:nchi,k) = davieswen_coeffs(i,1,k)
        endif
     enddo
  enddo
  close(fUnit)


  !! Calculate coefficients in FLASH
  do i=1, nz
     thel_z = zvalues(i)
     do j=1, nchi
        thel_chi = chivalues(j)
        call Thermoelectric_fullState(solnData(:,1,1,1), betaPar, betaPerp, betaCross, betaNew)
        flash_coeffs(i,j,1) = betaPar
        flash_coeffs(i,j,2) = betaPerp
        flash_coeffs(i,j,3) = betaCross
        flash_coeffs(i,j,4) = betaNew
     enddo
  enddo
  !! Release pointer
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)


  !! Compare pre-calculated with FLASH-calculated
  errTol = 1.e-08
  gpassed = .true.
  temp = dr_globalMe
  do i = 1,4
      prNum(i)= mod(temp,10)
      temp = temp/10
  end do
  fName = "unitTest_"//char(48+prNum(4))//char(48+prNum(3))//&
                                  char(48+prNum(2))//char(48+prNum(1))
  inquire(file=fName, exist=fExists)
  fUnit = ut_getFreeFileUnit()
  open(unit=fUnit, file=fName, status='REPLACE')
  do k=1, 4
     if (k==1) dir = "par"
     if (k==2) dir = "perp"
     if (k==3) dir = "cross"
     if (k==4) dir = "new"
     write(coeffName,'(2a)') "beta",trim(dir)
     passed = .true.
     write(fUnit,'(a12,4x)',advance="no") trim(coeffName)
     do j=1, nchi
        write(fUnit,'(f6.1,10x)',advance="no") chivalues(j)
     enddo
     write(fUnit,*)
     do i=1, nz
        write(fUnit,'(f5.1,11x)',advance="no") zvalues(i)
        do j=1, nchi
           relErr = abs(davieswen_coeffs(i,j,k)-flash_coeffs(i,j,k))/max(davieswen_coeffs(i,j,k),1.e-99) 
           !!write(fUnit,'(es15.8,1x)',advance="no") flash_coeffs(i,j,k)
           write(fUnit,'(es15.8,1x)',advance="no") relErr
           if (relErr > errTol) passed = .false.
        enddo
        write(fUnit,*)
     enddo
     if (passed) then
        write(fUnit,*) "PASS"
     else
        gpassed = .false.
        write(fUnit,*) "FAIL"
     endif
  enddo
  if (gpassed) then
     write(fUnit,*) "PASS"
     write(fUnit,'("DaviesWenThel unitTest PASSED!  all results conformed with expected values.")')
     write(*,'("DaviesWenThel unitTest PASSED!  all results conformed with expected values.")')
     call Logfile_stamp( "DaviesWenThel unitTest PASSED!")
  else
     write(fUnit,*) "FAIL"
     write(*,*) "FAIL"
     call Logfile_stamp( "DaviesWenThel unitTest FAILED!")
  endif
  close(fUnit)

  deallocate(zvalues,chivalues,davieswen_coeffs,flash_coeffs)

end subroutine Simulation_initBlock
