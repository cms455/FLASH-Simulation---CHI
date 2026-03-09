!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_ThomsonFormFactor
!!
!! NAME
!!
!!  thsc_ThomsonFormFactor
!!
!! SYNOPSIS
!!
!!  call thsc_ThomsonFormFactor (integer (in)  :: nFreqs,
!!                               integer (in)  :: nAtoms,
!!                               real    (in)  :: Te,
!!                               real    (in)  :: Ti,
!!                               real    (in)  :: Z     (1:nAtoms),
!!                               real    (in)  :: A     (1:nAtoms),
!!                               real    (in)  :: fract (1:nAtoms),
!!                               real    (in)  :: Ne,
!!                               real    (in)  :: Vpar,
!!                               real    (in)  :: Vperp,
!!                               real    (in)  :: ud,
!!                               real    (in)  :: omgs  (1:nFreqs),
!!                               real    (in)  :: omgL,
!!                               real    (in)  :: sa,
!!                               real    (in)  :: dphi,
!!                               real    (in)  :: gamma,
!!                               real    (out) :: FormF)
!!
!! DESCRIPTION
!!
!!  This routine calculates the Thomson scattering form factors for a series of scattering
!!  frequancies.
!!
!! ARGUMENTS
!!
!!  nFreqs        : the number of scattering frequencies
!!  nAtoms        : the number of atom types making up the plasma
!!  Te            : the electron temperature in keV
!!  Ti            : the ion temperature in keV
!!  Z             : the atomic number of each atomic type
!!  A             : the atomic mass of each atomic type
!!  fract         : fraction of each atomic type
!!  Ne            : the electron number density
!!  Vpar          : component of plasma velocity in the direction of the incoming laser
!!  Vperp         : component of plasma velocity in the scattering plane perpendicular to
!!                  the incoming laser, with positive axis defined as towards the detector
!!  ud            : relative drift velocity between the electrons and ions in cm/s along k
!!  omgs          : frequencies of the scattered radiation
!!  omgL          : frequency of the incident laser radiation
!!  sa            : scattering angle in radians
!!  dphi          : angle between the polarization plane and the scattering plane in radians
!!  gamma         : angle between k and the drift velocity ud in radians
!!  FormF         : the form factors for all the scattering frequencies
!!
!! NOTES
!!        
!!  none
!!
!!***

subroutine thsc_ThomsonFormFactor (nFreqs, nAtoms,         &
                                   Te, Ti,                 &
                                   Z, A, fract,            &
                                   Ne,                     &
                                   Vpar, Vperp,            &
                                   ud,                     &
                                   omgs, omgL,             &
                                   sa, dphi, gamma,        &
                                                     FormF )

  use ThomsonScattering_data, ONLY : re        => thsc_electronRadius   ! classical electron radius
  use ThomsonScattering_data, ONLY :  e        => thsc_unitCharge       ! electron charge in C
  use ThomsonScattering_data, ONLY : constants => thsc_thomsonConstants ! useful combination of constants
  use ThomsonScattering_data, ONLY :  c        => thsc_speedOfLightPar  ! velocity of light in cm/s
  use ThomsonScattering_data, ONLY :              thsc_eMassInUAmu
!!$  use ThomsonScattering_data, ONLY :              thsc_esqOverMe
  use ThomsonScattering_data, ONLY :              thsc_spectrumUseRelativityTerm

  implicit none

#include "constants.h"

  integer, intent (in)  :: nFreqs
  integer, intent (in)  :: nAtoms
  real,    intent (in)  :: Te, Ti
  real,    intent (in)  :: Z     (1:nAtoms)
  real,    intent (in)  :: A     (1:nAtoms)
  real,    intent (in)  :: fract (1:nAtoms)
  real,    intent (in)  :: Ne
  real,    intent (in)  :: Vpar, Vperp
  real,    intent (in)  :: ud
  real,    intent (in)  :: omgs  (1:nFreqs), omgL
  real,    intent (in)  :: sa, dphi, gamma
  real,    intent (out) :: FormF (1:nFreqs)

  integer :: n

!!$  real, parameter :: c         = 2.99792458e10      ! velocity of light in cm/s
  real, parameter :: Me        = 510.998910/(c*c)     ! electron mass in units of KeV/c^2
!!$  real, parameter :: Mp        = 1836.152671*Me          ! proton mass in units of KeV/c^2
  real            :: Mu      ! =  1822.888486192*Me      ! unified atomic mass unit in units of KeV/c^2
!!$  real, parameter :: re        = 2.8179403267e-13         ! classical electron radius in cm
!!$  real, parameter :: e         = 1.6021766208e-19            ! electron charge in C
!!$  real, parameter :: Esq       = Me*thsc_esqOverMe       ! sq of the electron charge in KeV-cm
  real, parameter :: pi        = PI                 ! avoid errors from source lines too long
!!$  real, parameter :: constants = sqrt (4*pi*Esq/Me) ! constants term

  real :: kL
  real :: omgpe
  real :: vTe
  real :: xd
  real :: Zbar

  real :: chiEi  (1:nFreqs)
  real :: chiEr  (1:nFreqs)
  real :: chiIi  (1:nFreqs)
  real :: chiIr  (1:nFreqs)
  real :: epsqr  (1:nFreqs)
  real :: eterm  (1:nFreqs)
  real :: fact   (1:nFreqs)
  real :: iterm  (1:nFreqs)
  real :: k      (1:nFreqs)
  real :: kdotv  (1:nFreqs)
  real :: klde   (1:nFreqs)
  real :: kldi   (1:nFreqs)
  real :: ks     (1:nFreqs)
  real :: Mi     (1:nAtoms)
  real :: Ni     (1:nAtoms)
  real :: omg    (1:nFreqs)
  real :: omgdop (1:nFreqs)
  real :: omgpi  (1:nAtoms)
  real :: vTi    (1:nAtoms)
  real :: xie    (1:nFreqs)
  real :: xii    (1:nFreqs)
  real :: Zpei   (1:nFreqs)
  real :: Zper   (1:nFreqs)
  real :: Zpii   (1:nFreqs)
  real :: Zpir   (1:nFreqs)
!
!
!     ...Calculate k and omega vectors.
!
!
#ifdef DEBUG_THOMSONSCATTERING
  print*,'Ne  :',Ne
#endif
  omgpe             = constants * sqrt (Ne)                         ! plasma frequency in rad/s
  if (omgL .LE. omgpe) then
999  format('WARNING ThomsonFormFactor: omgL.LE.omgpe:',EN18.8,EN18.8)
     print 999,omgL,omgpe
     formF(:) = 0.0
     RETURN
  end if
  kL                = sqrt (omgL * omgL - omgpe * omgpe) / c        ! laser wavenumber in rad/cm
  omg    (1:nFreqs) = omgs (1:nFreqs)- omgL                         ! shift frequency between scattered/Laser
  if (ANY(omgs (1:nFreqs) .LE. omgpe)) then
998  format('WARNING THomsonFormFactor: omgs.LE.omgpe:',EN18.8,' in',I6,' of',I6,' places')
     print 998,omgpe,count(omgs (1:nFreqs) .LE. omgpe),nFreqs
  end if
  ks     (1:nFreqs) = sqrt (max(omgs (1:nFreqs) * omgs (1:nFreqs) - omgpe * omgpe, 0.0)) / c
  if (ANY(ks (1:nFreqs) * ks (1:nFreqs) + kL * kL - 2 * ks (1:nFreqs) * kL * cos (sa) .EQ. 0.0)) then
     print*,'WARNING: argument of sqrt for computing k has non-positive values:'
     print*,(ks (1:nFreqs) * ks (1:nFreqs) + kL * kL - 2 * ks (1:nFreqs) * kL * cos (sa))
  end if
  k      (1:nFreqs) = sqrt (ks (1:nFreqs) * ks (1:nFreqs) + kL * kL - 2 * ks (1:nFreqs) * kL * cos (sa))
!!$  kdotv  (1:nFreqs) = (kL - ks (1:nFreqs) * cos (sa)) * Vpar - ks (1:nFreqs) * sin (sa) * Vperp  ! WRONG! (or confusing convention for Vpar,Vperp directions)
  kdotv  (1:nFreqs) = (ks (1:nFreqs) * cos (sa) - kL) * Vpar + ks (1:nFreqs) * sin (sa) * Vperp
  omgdop (1:nFreqs) = omg (1:nFreqs) - kdotv (1:nFreqs)
!
!
!     ...Calculate plasma parameters.
!
!
  vTe  = sqrt (Te / Me)                                             ! electron thermal velocity
  Zbar = sum (Z (1:nAtoms) * fract (1:nAtoms))
#ifdef DEBUG_THOMSONSCATTERING
  print*,'Zbar:',Zbar
#endif
  klde  (1:nFreqs) = (vTe / omgpe) * k (1:nFreqs)
  Ni    (1:nAtoms) = fract (1:nAtoms) * Ne / Zbar
#ifdef DEBUG_THOMSONSCATTERING
  print*,'Ni  :',Ni
  print*,'  A       :',A
#endif
  Mu   = Me / thsc_eMassInUAmu
  Mi    (1:nAtoms) = A (1:nAtoms) * Mu - Z(1:nAtoms) * Me
  omgpi (1:nAtoms) = constants * Z (1:nAtoms) * sqrt (Ni (1:nAtoms) * Me / Mi (1:nAtoms))
  vTi   (1:nAtoms) = sqrt (Ti / Mi (1:nAtoms))                      ! ion thermal velocity
  xd               = ud / (sqrt (2.0) * vTe) * cos (gamma)
#ifdef DEBUG_THOMSONSCATTERING
  print*,'nFreqs=',nFreqs
!!$  print*,'omgdop=',omgdop
!!$  print*,'k=',k
  print*,'vTe=',vTe
  print*,'xd=',xd,', cos(gamma)=',cos (gamma)
#endif
  xie   (1:nFreqs) = omgdop (1:nFreqs) / (k (1:nFreqs) * sqrt (2.0) * vTe) - xd

  call  thsc_Zprime (nFreqs, xie, Zper, Zpei)
#ifdef DEBUG_THOMSONSCATTERING
  print*,'thsc_Zprime #1 ->',nFreqs,xie,Zper,Zpei
#endif

  fact  (1:nFreqs) = - 0.5 / (klde (1:nFreqs) * klde (1:nFreqs))
  chiEr (1:nFreqs) = fact (1:nFreqs) * Zper (1:nFreqs)              ! real component
  chiEi (1:nFreqs) = fact (1:nFreqs) * Zpei (1:nFreqs)              ! imag component

  chiIr (1:nFreqs) = 0.0
  chiIi (1:nFreqs) = 0.0

  do n = 1,nAtoms
     if (omgpi(n) .NE. 0.0) then
        kldi  (1:nFreqs) = vTi (n) * k (1:nFreqs) / omgpi (n)
        xii   (1:nFreqs) = omgdop (1:nFreqs) / (sqrt (2.0) * vTi (n) * k (1:nFreqs))
        call  thsc_Zprime (nFreqs, xii, Zpir, Zpii)
#ifdef DEBUG_THOMSONSCATTERING
        print*,'thsc_Zprime #2 ->',nFreqs,xii,Zpir,Zpii
#endif
        fact  (1:nFreqs) = - 0.5 / (kldi (1:nFreqs) * kldi (1:nFreqs))
        chiIr (1:nFreqs) = chiIr (1:nFreqs) + fact (1:nFreqs) * Zpir (1:nFreqs)
        chiIi (1:nFreqs) = chiIi (1:nFreqs) + fact (1:nFreqs) * Zpii (1:nFreqs)
     end if
  end do

  epsqr (1:nFreqs) =   (chiEr (1:nFreqs) + chiIr (1:nFreqs) + 1.0) ** 2   &
                     + (chiEi (1:nFreqs) + chiIi (1:nFreqs)      ) ** 2

  eterm (1:nFreqs) =   sqrt (pi+pi) / (vTe * k (1:nFreqs)) * exp (- xie (1:nFreqs) * xie (1:nFreqs)) &
                     * ((chiIr (1:nFreqs) + 1.0) ** 2 + chiIi (1:nFreqs) ** 2) / epsqr (1:nFreqs)

  iterm (1:nFreqs) =   ((Ti+Ti)/Te) * (klde (1:nFreqs) ** 2 / omgdop (1:nFreqs)) &
                     * (chiEr (1:nFreqs) ** 2 + chiEi (1:nFreqs) ** 2) * chiIi (1:nFreqs) / epsqr (1:nFreqs)

  eterm (1:nFreqs) = eterm (1:nFreqs) / (2.0 * pi)
  iterm (1:nFreqs) = iterm (1:nFreqs) / (2.0 * pi)

  FormF (1:nFreqs) =   Ne * re * re * (1.0 - (sin (sa) * cos (dphi)) ** 2) &
                                                       * (eterm (1:nFreqs) + iterm (1:nFreqs))
  if (thsc_spectrumUseRelativityTerm) then
     FormF (1:nFreqs) = FormF (1:nFreqs)  *  (1.0 + 2 * omg (1:nFreqs) / omgL)
  end if
#ifdef DEBUG_THOMSONSCATTERING
                    print*,'  powerD  =',1.0,'  -  1.0 (see output below)'
                    print*,'  reSqr  =',re*re,'   -  re*re'
                    print*,'  length  =',1.0,'   -  1.0 (Why do we care??)'
                    print*,'  areaDsr  =',1.0,'   -  1.0 (s.b. areaD / Rsqr ???)'
                    print*,'  freqTerm  =',(1.0 + 2 * omg (1:nFreqs) / omgL)
                    print*,'  sxsxEsqr  =',(1.0 - (sin (sa) * cos (dphi)) ** 2)
                    print*,'  Nele  =',Ne,'   -  Ne'
                    print*,'  Skomega  =',eterm(:),iterm(:),'   -  eterm(:),iterm(:nFreqs)'
                    print*,'  omegaBin  =',omg(2:nFreqs)-omg(1:nFreqs-1),' - omg()-omg()'
  print*,'FormF(1:nFreqs):',FormF(1:nFreqs)
#endif

  where (ks(1:nFreqs) == 0.0)
     FormF(1:nFreqs) = 0.0
  end where
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_ThomsonFormFactor
