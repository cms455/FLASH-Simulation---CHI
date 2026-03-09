!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonSource/pem_avReactivityHe3dpHe4
!!
!! NAME
!!
!!  pem_avReactivityHe3dpHe4
!!
!! SYNOPSIS
!!
!!  pem_avReactivityHe3dpHe4 (real (in) :: TkeV)
!!
!! DESCRIPTION
!!
!!  Given the temperature in keV, this function evaluates the Maxwell-averaged thermal
!!  reactivity in cm^3/s for the fusion reaction He3(d,p)He4:
!!
!!                      He3 + D -> He4 (3.6 MeV) + p (14.7 MeV)
!!
!!  The fitting functional from Bosch and Hale is used (Eqs. 12,13,14 in Bosch, H.-S. and
!!  Hale, G.M., Improved formulas for fusion cross-sections and thermal reactivities, Nuclear
!!  Fusion, 32, 611-31 (1992)). The valid temperature range is between 0.5 and 190 keV.
!!  The Bosch-Hale fitting function for the Maxwell-averaged thermal reactivity <R> can be
!!  written in the following form (see: S. Atzeni and J. Meyer-Ter-Vehn, The Physics of
!!  Inertial Fusion, International Series of Monographs on Physics 125, Oxford Science
!!  Publications (2004), Chapter 1.4.3):
!!
!!              <R> = C1 * X^(-5/6) * Y^2 * exp (-3 * X^(1/3) * Y)
!!
!!  where:
!!                                C2 * T + C4 * T^2
!!                     X = 1 -  ---------------------
!!                              1 + C3 * T + C5 * T^2
!!
!!                     Y = C0 * T^(-1/3)
!!
!!  and the fitting parameters are given by:
!!
!!      C0 | 10.572
!!      C1 | 1.5116 x 10^(-14)
!!      C2 | 6.4192 x 10^(-3)
!!      C3 |-2.0290 x 10^(-3)
!!      C4 |-1.9108 x 10^(-5)
!!      C5 | 1.3578 x 10^(-4)
!!
!!  
!!  For computational efficiency and stability reasons, we form the quantity:
!!
!!                     Z = C0 * (X/T)^(1/3)
!!
!!  and reformulate the expression for <R> as:
!!
!!               <R> = C1 * Sqrt(1/X)^3 * Z^2 * exp (-3Z)
!!
!! ARGUMENTS
!!
!!  TkeV : the deuterium temperature in keV
!!
!! NOTES
!!        
!!  none
!!
!!***

real function pem_avReactivityHe3dpHe4 (TkeV)

  use Driver_interface,     ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_useMaxTempReactivity, &
                                   pem_useMinTempReactivity

  implicit none

  real, intent (in) :: TkeV

  real, parameter :: C0 =  10.572
  real, parameter :: C1 =  1.5116e-14
  real, parameter :: C2 =  6.4192e-3
  real, parameter :: C3 = -2.0290e-3
  real, parameter :: C4 = -1.9108e-5
  real, parameter :: C5 =  1.3578e-4
  real, parameter :: third = 1.0/3.0

  real :: T
  real :: w,x,y,z
!
!
!     ...If requested, confine the temperature to within the validity limits.
!
!
  T = TkeV

  if (pem_useMinTempReactivity) then
      T = max (T,0.0)
  end if

  if (pem_useMaxTempReactivity) then
      T = min (T,190.0)
  end if
!
!
!     ...Handle special case of T = 0, to avoid NaN's. The valid range
!        of T is [0 keV - 190 keV].
!
!
  if (T == 0.0) then

      pem_avReactivityHe3dpHe4 = 0.0

  else if (T <= 190.0) then

      x = 1.0 - (T * (C2 + T * C4)) / (1.0 + T * (C3 + T * C5))
      z = C0 * (x / T) ** third
      y = sqrt (1.0 / x)
      w = y * z

      pem_avReactivityHe3dpHe4 = C1 * y * w * w * exp (- z - z - z)

  else if (T > 190.0) then
       call Driver_abortFlash ('[pem_avReactivityHe3dpHe4] ERROR: Cannot calculate reactivity for T > 190 keV')
  else
       call Driver_abortFlash ('[pem_avReactivityHe3dpHe4] ERROR: Helium3/Deuterium temperature T is < 0')
  end if
!
!
!     ...Ready!
!
!
  return
end function pem_avReactivityHe3dpHe4
