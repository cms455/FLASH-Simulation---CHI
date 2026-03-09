!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/JiHeldCond/Simulation_initBlock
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
  use Conductivity_interface, ONLY : Conductivity
  use Conductivity_data, ONLY : cond_z, cond_chi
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
  integer :: i, j, k, n, nz, nchi
  real, allocatable :: zvalues(:), chivalues(:)
  real, allocatable :: jiheld_coeffs(:,:,:,:), flash_coeffs(:,:,:,:)
  real :: cond_zone(3), errTol, relErr
  logical :: passed, gpassed
  character(len=MAX_STRING_LENGTH) :: dummy, dir, comp, coeffName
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
  fName = "jiheld_coeffs.dat"
  inquire(file=fName, exist=fExists)
  fUnit = ut_getFreeFileUnit()
  open(unit=fUnit, file=fName, status='OLD')
  read(fUnit,*) nz, nchi
  allocate(zvalues(nz))
  allocate(chivalues(nchi))
  allocate(jiheld_coeffs(nz,nchi,3,2))
  allocate(flash_coeffs(nz,nchi,3,2))
  do n=1, 2      !! n=1 is ions, n=2 is electrons
     do k=1, 3   !! k=1,2,3 is par, perp, cross
        read(fUnit,*) dummy
        !! par coeffs are independent of and do not list chi values
        if (k /= 1) read(fUnit,*) chivalues(:)
        do i=1, nz
           if (k /= 1) then
              read(fUnit,*) zvalues(i), jiheld_coeffs(i,:,k,n)
           else
              read(fUnit,*) zvalues(i), jiheld_coeffs(i,1,k,n)
              jiheld_coeffs(i,2:nchi,k,n) = jiheld_coeffs(i,1,k,n)
           endif
        enddo
     enddo
  enddo
  close(fUnit)


  !! Calculate coefficients in FLASH
  do n=1, 2      !! n=1 is ions, n=2 is electrons
     do i=1, nz
        cond_z = zvalues(i)
        do j=1, nchi
           cond_chi = chivalues(j)
           call Conductivity(solnData(:,1,1,1), cond_zone, component=n)
           flash_coeffs(i,j,1,n) = cond_zone(1)
           flash_coeffs(i,j,2,n) = cond_zone(2)
           flash_coeffs(i,j,3,n) = cond_zone(3)
        enddo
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
  fUnit = 12!ut_getFreeFileUnit()
  open(unit=fUnit, file=fName, status='REPLACE')
  do n=1, 2
     if (n==1) comp = "ion"
     if (n==2) comp = "ele"
     do k=1, 3
        if (k==1) dir = "par"
        if (k==2) dir = "perp"
        if (k==3) dir = "cross"
        write(coeffName,'(4a)') "kap",trim(dir),"_",trim(comp)
        passed = .true.
        write(fUnit,'(a12,4x)',advance="no") trim(coeffName)
        do j=1, nchi
           write(fUnit,'(f6.1,10x)',advance="no") chivalues(j)
        enddo
        write(fUnit,*)
        do i=1, nz
           write(fUnit,'(f5.1,11x)',advance="no") zvalues(i)
           do j=1, nchi
              relErr = abs(jiheld_coeffs(i,j,k,n)-flash_coeffs(i,j,k,n))/max(jiheld_coeffs(i,j,k,n),1.e-99) 
              !!write(fUnit,'(es15.8,1x)',advance="no") flash_coeffs(i,j,k,n)
              write(fUnit,'(es15.8,1x)',advance="no") relErr
              if (relErr > errTol) passed = .false.
              if (relErr > errTol) write(*,*), "FAILED, chi=", chivalues(j), "z=", zvalues(i), "relErr=", relErr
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
  enddo
  if (gpassed) then
     write(fUnit,*) "PASS"
     write(fUnit,'("JiHeldCond unitTest PASSED!  all results conformed with expected values.")')
     write(*,'("JiHeldCond unitTest PASSED!  all results conformed with expected values.")')
     call Logfile_stamp( "JiHeldCond unitTest PASSED!")
  else
     write(fUnit,*) "FAIL"
     write(*,*) "FAIL"
     call Logfile_stamp( "JiHeldCond unitTest FAILED!")
  endif

  deallocate(zvalues,chivalues,jiheld_coeffs,flash_coeffs)
  close(fUnit)

end subroutine Simulation_initBlock
