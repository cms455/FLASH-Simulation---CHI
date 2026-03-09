!!****if* source/physics/Hydro/HydroMain/unsplit/multiFluid/unitTest/PLIC_unitTest.F90
!!
!! NAME
!!
!!  Multispecies_unitTest
!!
!! SYNOPSIS
!!
!!  Multispecies_unitTest(integer, intent(in)::fileUnit,
!!                        logical, intent(inout)::perfect  )
!!
!! DESCRIPTION
!!
!!  This is a unitTest setup for testing the modal reconstruction used in the ADER subroutines
!!
!!  Test is performed by calculating synthetic data from a known modal expansion
!!  
!!
!! ARGUMENTS
!!
!!    fileUnit  -- number of file unit for diagnostic output
!!    perfect   -- if .true., unitTest has returned correctly
!! 
!! NOTES
!!  In the Simulation unit, you must set your Config file to 
!!    REQUIRES Multispecies/MultispeciesMain/unitTest
!!
!!***

subroutine PLIC_unitTest(fileUnit,perfect)

  use Simulation_data
  use hy_uhd_VOFgeometry2D
  
! #include "Flash.h"

  implicit none
  integer, intent(in)         :: fileUnit
  logical, intent(inout)      :: perfect


  real, dimension(2, 4) :: verts
  real, dimension(2, 3) :: Tverts
  real, dimension(2) :: n_lin
  real :: rho_lin, A


  !the following tests the geometry package's routines for matching a line normal
  !to the volume fraction for a cell.
  verts(:,1) = (/-.5,-.5/)
  verts(:,2) = (/-.5, .5/)
  verts(:,3) = (/ .5, .5/)
  verts(:,4) = (/ .5,-.5/)
  verts = 0.1*verts
  !we need to always make sure that the vertices are ordered CCW
  !so that we get the correct sign for the areas
  call sort_verts(verts, 4)

  !test specific calculations
  n_lin = (/ 0.56960090563028354, -0.82192141248732575 /)
  rho_lin = line_const(n_lin, verts(:,4))
  A = calc_area(n_lin,rho_lin,verts,4)
  print *, A, rho_lin

  ! n_lin = (/-1., -0.5 /)
  ! rho_lin = -1./12.
  ! A = calc_area(n_lin, rho_lin, verts, 4)
  ! print *,'test 1', cut_cell(n_lin, A, verts) - rho_lin

  ! n_lin = (/-1., 1. /)
  ! rho_lin = 0.
  ! A = calc_area(n_lin, rho_lin, verts, 4)
  ! print *,'test 2', cut_cell(n_lin, A, verts) - rho_lin

  ! n_lin = (/-3./4., 2./3. /)
  ! rho_lin = 0.20833333333333331
  ! A = calc_area(n_lin, rho_lin, verts, 4)
  ! print *,'test 3', cut_cell(n_lin, A, verts) - rho_lin


  ! Tverts(:,1) = (/1./6., 0.5/)
  ! Tverts(:,2) = (/.5, .5/)
  ! Tverts(:,3) = (/ .5, -1./4. /)
  ! call sort_verts(Tverts, 3)
  ! print *, 'triangle: ', abs(0.087962962962963-calc_area(n_lin,rho_lin,Tverts,3))

  return
end subroutine PLIC_unitTest
