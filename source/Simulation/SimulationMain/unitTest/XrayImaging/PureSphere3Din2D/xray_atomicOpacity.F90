!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/xray_atomicOpacity
!!
!! NAME
!!
!!  xray_atomicOpacity
!!
!! SYNOPSIS
!!
!!  call xray_atomicOpacity (integer, intent (in)  :: Z, 
!!                           real,    intent (in)  :: eV,
!!                           real,    intent (out) :: opacity)
!!
!! DESCRIPTION
!!
!!  Calculates the opacity for a specific atom with atomic number Z and a specific X-ray energy
!!  accrording to the Biggs Lighthill publication (F.Biggs and R.Lighthill, Analytical Approximations
!!  for X-ray Cross Sections III, Sandia report SAND87-0700).
!!
!! ARGUMENTS
!!
!!  Z       : Atomic number
!!  eV      : X-ray energy in eV
!!  opacity : Opacity of element Z in cm^2/g
!!
!! NOTES
!!
!!  Special version to allow for an exact zero opacity in case Z = 1. This is needed to allow
!!  for zero opacities for the domain species.
!!
!!***
subroutine xray_atomicOpacity (Z,eV,opacity)

  use Driver_interface,         ONLY : Driver_abortFlash

  use XrayImaging_Data,         ONLY : xray_atomWeight,         &
                                       xray_totalAtomicElements

  use xray_BiggsLighthillData,  ONLY : xray_Aij4,          &
                                       xray_Jmax,          &
                                       xray_PEenergyRange

  implicit none

  integer, intent (in)  :: Z
  real,    intent (in)  :: eV
  real,    intent (out) :: opacity

  logical :: success

  integer :: j, jmax

  real    :: A,E,L,P,Q,R,X
  real    :: a1, a2, a3, a4
  real    :: iE
  real    :: keV, keVmin, keVmax

  real, parameter :: y0 = 1.333333333333333
  real, parameter :: y1 = 4.186213399858848
  real, parameter :: y2 = 5.052212207119021
  real, parameter :: y3 = 1.990894982015258
  real, parameter :: y4 = 1.608689417459069E-1

  real, parameter :: z0 = 1.000000000000000
  real, parameter :: z1 = 5.139659969840541
  real, parameter :: z2 = 8.868481513323712
  real, parameter :: z3 = 5.803866511398383
  real, parameter :: z4 = 1.284363647961355
  real, parameter :: z5 = 5.831913558200177E-2
!
!
!   ...Special case of zero opacity for Z = 1.
!
!
  if (Z == 1) then
      opacity = 0.0
      return
  end if
!
!
!   ...Check, if X-ray energy is < 0.01 keV or above 1000 keV. There is no data for < 10 eV
!      and at 1000 keV (1 MeV) pair production starts to be important. Check also, if Z is
!      within range.
!
!
  keV = 0.001 * eV   ! transform to X-ray energy in keV.

  if (keV < 0.01) then
      call Driver_abortFlash ('[xray_atomicOpacity] ERROR: No data for X-ray energies < 10 eV!')
  end if

  if (keV > 1000.0) then
      call Driver_abortFlash ('[xray_atomicOpacity] ERROR: No data for X-ray energies > 1 MeV!')
  end if

  if (Z < 1 .or. Z > xray_totalAtomicElements) then
      call Driver_abortFlash ('[xray_atomicOpacity] ERROR: Atomic number Z out of range!')
  end if
!
!
!   ...Calculate the Photoelectron opacity first.
!
!
  jmax = xray_Jmax (Z)
  success = .false.

  do j = 1,jmax

     keVmin = xray_PEenergyRange (1,j,Z)
     keVmax = xray_PEenergyRange (2,j,Z)

     if (keV >= keVmin .and. keV < keVmax) then
         a1 = xray_Aij4 (1,j,Z)
         a2 = xray_Aij4 (2,j,Z)
         a3 = xray_Aij4 (3,j,Z)
         a4 = xray_Aij4 (4,j,Z)
         iE = 1.0 / keV
         opacity = (((a4 * iE + a3) * iE + a2) * iE + a1) * iE
         success = .true.
         exit
     end if
  end do

  if (.not.success) then
      call Driver_abortFlash ('[xray_atomicOpacity] ERROR: Could not calculate PE opacity!')
  end if
!
!
!   ...Next the incoherent scattering opacity (Klein-Nishina formula):
!
!             Opacity = 3/4 * L * F(X)
!
!      where: X = keV / E  (E = relativistic rest energy mc^2 of an electron in keV)
!
!             L = Klein-Nishina prefactor in cm^2/g
!
!                    2+2X-X^2      1         2(1+X)^2      (1+3X)
!             F(X) = -------- ln ------  +  ---------  -  --------
!                      2X^3      1 + 2X     (1+2X)X^2     (1+2X)^2
!
!      For low values of X in the range [0-1], the function F(X) is evaluated using a rational
!      approximation F'(X) = P/Q, with relative error of [F'(X) - F(X)] / F(X) < 10^(-9).
!
!
  A = xray_atomWeight (Z)      ! atomic weight per mole
  E = 510.9989461              ! relativistic rest energy mc^2 of an electron in keV
  L = 0.400620434309           ! (8/3)*pi*(class.el.radius)^2*(Avogadro number) in cm^2/mole
  L = L * real (Z) / A         ! in cm^2/g
  X = keV / E                  ! dimensionless

  if (X <= 1.0) then
      P =  (((y4 * X + y3) * X + y2) * X + y1) * X + y0
      Q = ((((z5 * X + z4) * X + z3) * X + z2) * X + z1) * X + z0
      opacity = opacity + 0.75 * L * (P/Q)
  else
      P = 1.0 / X
      Q = ((P + 1.0) * P - 2.0) * P
      R = Q * log (1.0 / (1.0 + X + X))            ! the natural logarithm part
      P = ((      X + 9.0) * X + 8.0) * X + 2.0
      Q = ((4.0 * X + 4.0) * X + 2.0) * X * X
      opacity = opacity + 0.75 * L * (R + P/Q)
  end if
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_atomicOpacity
