!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonSource/pem_avReactivityDdpT
!!
!! NAME
!!
!!  pem_avReactivityDdpT
!!
!! SYNOPSIS
!!
!!  pem_avReactivityDdpT (real (in) :: TkeV)
!!
!! DESCRIPTION
!!
!!  Given the temperature in keV, this function evaluates the Maxwell-averaged thermal
!!  reactivity in cm^3/s for the fusion reaction D(d,p)T:
!!
!!                      D + D -> T (1.01 MeV) + p (3.03 MeV)
!!
!!  The fitting functional from Bosch and Hale is used (Eqs. 12,13,14 in Bosch, H.-S. and
!!  Hale, G.M., Improved formulas for fusion cross-sections and thermal reactivities, Nuclear
!!  Fusion, 32, 611-31 (1992)). The valid temperature range is between 0.2 and 100 keV.
!!  The Bosch-Hale fitting function for the Maxwell-averaged thermal reactivity <R> can be
!!  written in the following form (see: S. Atzeni and J. Meyer-Ter-Vehn, The Physics of
!!  Inertial Fusion, International Series of Monographs on Physics 125, Oxford Science
!!  Publications (2004), Chapter 1.4.3):
!!
!!              <R> = C1 * X^(-5/6) * Y^2 * exp (-3 * X^(1/3) * Y)
!!
!!  where:
!!                                     C2 * T
!!                     X = 1 -  ---------------------
!!                              1 + C3 * T + C5 * T^2
!!
!!                     Y = C0 * T^(-1/3)
!!
!!  and the fitting parameters are given by:
!!
!!      C0 | 6.2696             (more exact from Bosch paper: C0 = (Bg^2/4)^(1/3) = 6.26958467)
!!      C1 | 3.7212 x 10^(-16)  (more exact from Bosch paper: C1 = 3.721204039 x 10^(-16))
!!      C2 | 3.4127 x 10^(-3)
!!      C3 | 1.9917 x 10^(-3)
!!      C5 | 1.0506 x 10^(-5)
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

real function pem_avReactivityDdpT (TkeV)

  use Driver_interface,     ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_useMaxTempReactivity, &
                                   pem_useMinTempReactivity

  implicit none

  real, intent (inout) :: TkeV

  real, parameter :: C0 = 6.2696
  real, parameter :: C1 = 3.7212e-16
  real, parameter :: C2 = 3.4127e-3
  real, parameter :: C3 = 1.9917e-3
  real, parameter :: C5 = 1.0506e-5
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
      T = min (T,100.0)
  end if
!
!
!     ...Handle special case of T = 0, to avoid NaN's. The valid range
!        of T is [0 keV - 100 keV].
!
!
  if (T == 0.0) then

      pem_avReactivityDdpT = 0.0

  else if (T <= 100.0) then

      x = 1.0 - (C2 * T) / (1.0 + T * (C3 + T * C5))
      z = C0 * (x / T) ** third
      y = sqrt (1.0 / X)
      w = y * z

      pem_avReactivityDdpT = C1 * y * w * w * exp (- z - z - z)

  else if (T > 100.0) then
       write (*,*) ' T = ',T
       call Driver_abortFlash ('[pem_avReactivityDdpT] ERROR: Cannot calculate reactivity for T > 100 keV')
  else
       call Driver_abortFlash ('[pem_avReactivityDdpT] ERROR: deuterium temperature T is < 0')
  end if
!
!
!     ...Ready!
!
!
  return
end function pem_avReactivityDdpT
