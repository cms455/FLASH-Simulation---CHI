!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_formLocalSpectrum
!!
!! NAME
!!
!!  thsc_formLocalSpectrum
!!
!! SYNOPSIS
!!
!!  call thsc_formLocalSpectrum (integer, intent (in) :: laserBeam,
!!                               integer, intent (in) :: detector)
!!
!! DESCRIPTION
!!
!!  The complete local interaction cell information for the current laser/detector pair is combined
!!  to form the local spectrum.
!!
!!        Meaning of the variables used:
!!
!!        1) omega    -> frequency shift between recording/laser frequencies including bulk fluid velocity effect
!!        2) omegaPe  -> electron plasma frequency
!!        3) omegaPi  -> ions plasma frequency
!!        4) kL       -> laser wave number vector
!!        5) kS       -> detector wave number range for requested recording detector frequencies
!!        6) k        -> magnitude of detector/laser wave vector difference
!!        7) kdotvF   -> dot product between vector k and bulk fluid velocity
!!        8) vTe      -> 1D RMS thermal electron speed in cell = sqrt (kB * Tele * eMassInv)
!!        9) vTi      -> 1D RMS thermal ion speeds in cell = sqrt (kB * Tion * iMassInv)
!!       10) xiE      -> electron phase speed (omega/k) normalized by the mean electron speed (sqrt(2) * 1D RMS speed)
!!
!!                          xiE = (omega / k) / (sqrt(2) * vTe)
!!
!!       11) xiI      -> ion phase speeds (omega/k) normalized by the mean ion speeds (sqrt(2) * 1D RMS speeds)
!!
!!                          xiI = (omega / k) / (sqrt(2) * vTi)
!!
!!       12) dZreal   -> real part of derivative of plasma dispersion function Z(x) for real x argument
!!       13) dZimag   -> imaginary part of derivative of plasma dispersion function Z(x) for real x argument
!!
!!                                             +inf
!!                          Z(x) = 1/sqrt(pi) * int exp(-z^2)/(z-x) dz      z = complex, Z(x) units are in 1/x
!!                                             -inf
!!                          
!!                          dZreal = Re[dZ(x)/dx] = -2(1 + x Re[Z(x)])      dZreal has no units
!!                          dZimag = Im[dZ(x)/dx] =    - 2 x Im[Z(x)])      dZimag has no units
!!
!!                       The analytic expression for dZimag is
!!
!!                           dZimag = - 2 * sqrt(pi) * x * exp(-x^2)
!!
!!                       and is almost equal in structure to the Maxwellian one-dimensional velocity
!!                       distribution f (omega/k), which, when using the above xi = xiE or xiI has
!!                       the structure:
!!
!!                          f (omega/k) = 1/sqrt(pi) * (k/omega) * xi * exp(-xi^2)
!!
!!                       Hence we can use |dZimag| to calculate the the Maxwellian velocity distribution
!!                       contribution to the spectral density distribution S(k,omega) as
!!
!!                          f (omega/k) = (1/2pi) * (k/omega) * |dZimag|
!!
!!                       where dZimag is calculated using xiE or xiI as argument. Units of f (omega/k)
!!                       are inverse of velocity s/cm, the same as the units of the factor (k/omega).
!!
!!       14) alphaE   -> this is equal to 1 / (k * electron part of plasma Debye length)
!!       15) alphaI   -> this is equal to 1 / (k * ion part of plasma Debye length)
!!       16) veldistE -> term reflecting the Maxwellian 1D electron velocity distribution
!!       17) veldistI -> term reflecting the total Maxwellian 1D ion velocity distribution
!!       18) Skomega  -> spectral density function value
!!
!!                       Skomega = Eterm + Iterm    (electron component + total ion component)
!!
!!                         Eterm = - (1/omega) * |(1+chiI)/eps|^2 * Im[dZ(xiE)/dxiE]
!!
!!                         Iterm = - (1/omega) * |(chiE)/eps|^2 * sum (Nion(i)*Z(i)^2/Nele) * Im[dZ(xiI)/dxiI]
!!                                                                 i
!!
!!                       Note, that the sign of dZimag is opposite to the sign of the argument x in dZ(x)/dx.
!!                       Below this argument is xiE and xiI, which have the same sign as omega. Hence both
!!                       the Eterm and the Iterm are positive. The units of Skomega are the units of 1/omega.
!!
!!
!! ARGUMENTS
!!
!!  laserBeam : the laser beam ID
!!  detector  : the detector ID
!!
!! NOTES
!!          
!!***

subroutine thsc_formLocalSpectrum (laserBeam, detector)

  use ThomsonScattering_data, ONLY : thsc_atomicAvalues,         &
                                     thsc_atomicMassUnit,        &
                                     thsc_atomicZvalues,         &
                                     thsc_Boltzmann,             &
                                     thsc_cellIR,                &
                                     thsc_cellIRrayCountI,       &
                                     thsc_cellIRrayCountS,       &
                                     thsc_cellIRrayI,            &
                                     thsc_cellIRrayS,            &
                                     thsc_detectors,             &
                                     thsc_electronMass,          &
                                     thsc_electronRadius,        &
                                     thsc_laserBeams,            &
                                     thsc_localIRcellCount,      &
                                     thsc_numberOfAtoms,         &
                                     thsc_plasmaFrequencyFactor, &
                                     thsc_scatteredPower,        &
                                     thsc_speedOfLightInv,       &
                                     thsc_unitRoundoff

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector

  logical :: relTerm
  logical :: specFlux

  integer :: cell
  integer :: first, last
  integer :: ion
  integer :: n,i,s
  integer :: nFirst, nFreqs
  integer :: nI, nS
  integer :: nIons

  real    :: alphaE, alphaI
  real    :: areaD, areaDsr
  real    :: chiEreal, chiEimag, chiIreal, chiIimag
  real    :: cInv
  real    :: cosPA, cosPAsqr
  real    :: cosSA, cosSAsqr
  real    :: cx, cy, cz
  real    :: dx, dy, dz
!  real    :: dZFunctionReal, dZreal, dZimag
  real    :: dZreal, dZimag
  real    :: Ei, fracEi, Zi
  real    :: Eterm, Iterm
  real    :: eMass, eMassInv, amuMass
  real    :: epsreal, epsimag, epsmag2
  real    :: eSqrt4pi
  real    :: factor
  real    :: fomegak
  real    :: idotvF, sdotvF
  real    :: ix, iy, iz
  real    :: k, kInv, kL, kLsqr, kdotvF, kSLsqr, kSLcos
  real    :: kB
  real    :: length
  real    :: Nele, NeleInv
  real    :: omega, omegaL, omegaPe, omegaBin
  real    :: Pogutse
  real    :: polAngle
  real    :: powerD, powerI, powerS
  real    :: re, reSqr
  real    :: relFact
  real    :: Rsqr
  real    :: scatterFactor
  real    :: Skomega, Stotal
  real    :: sqrt2Inv, sqrt2PiInv
  real    :: sx, sy, sz
  real    :: sxsxEsqr
  real    :: Tele, Tion
  real    :: twoPi
  real    :: useRelTerm
  real    :: velDistE, velDistI
  real    :: vFx, vFy, vFz, vk, vTeInv
  real    :: xiE, xiI
  real    :: Zbar

  real, allocatable :: iMassInv  (:)
  real, allocatable :: ionA      (:)
  real, allocatable :: ionNF     (:)
  real, allocatable :: ionZ      (:)
  real, allocatable :: kS        (:)
  real, allocatable :: Nion      (:)
  real, allocatable :: omegaPi   (:)
  real, allocatable :: omegaS    (:)
  real, allocatable :: omegaSbin (:)
  real, allocatable :: vTiInv    (:)
!
!
!     ...Preparatory collection of needed data.
!
!
  omegaL   = thsc_laserBeams (laserBeam) % omega
  polAngle = thsc_laserBeams (laserBeam) % polarizationAngle
  nFreqs   = thsc_detectors  (detector)  % numberOfSpecPoints
  dx       = thsc_detectors  (detector)  % lensX                !
  dy       = thsc_detectors  (detector)  % lensY                ! global detector recording position
  dz       = thsc_detectors  (detector)  % lensZ                !
  areaD    = thsc_detectors  (detector)  % lensSurfaceArea      ! detector recording area in cm^2
  relTerm  = thsc_detectors  (detector)  % useRelativityTerm    ! use the first order (v/c) Pogutse correction?
  specFlux = thsc_detectors  (detector)  % screenSpectralFlux   ! accumulate power/frequency instead of just power

  if (relTerm) then
      useRelTerm = 1.0
  else
      useRelTerm = 0.0
  end if

  nIons = thsc_numberOfAtoms

  allocate (iMassInv  (1:nIons))
  allocate (ionA      (1:nIons))
  allocate (ionNF     (1:nIons))
  allocate (ionZ      (1:nIons))
  allocate (Nion      (1:nIons))
  allocate (omegaPi   (1:nIons))
  allocate (vTiInv    (1:nIons))
  allocate (kS        (1:nFreqs))
  allocate (omegaS    (1:nFreqs))
  allocate (omegaSbin (1:nFreqs))
!
!
!     ...Gather some useful information.
!
!
  twoPi      = 2 * PI
  sqrt2Inv   = sqrt (0.5)
  sqrt2PiInv = 1.0 / sqrt (twoPi)
  cosPA      = cos (polAngle)                                ! for unpolarized cosPA has been set to 1/sqrt(2)
  cosPAsqr   = cosPA * cosPA                                 ! if unpolarized -> cosPAsqr = 1/2
  cInv       = thsc_speedOfLightInv                          ! in s/cm
  kB         = thsc_Boltzmann                                ! in g cm^2 s^(-2) K^(-1)
  re         = thsc_electronRadius                           ! in cm
  reSqr      = re * re                                       ! in cm^2
  eMass      = thsc_electronMass                             ! in g
  amuMass    = thsc_atomicMassUnit                           ! in g
  eMassInv   = 1.0 / thsc_electronMass                       ! in g^(-1)
  eSqrt4pi   = thsc_plasmaFrequencyFactor                    ! in esu = g^(1/2) cm^(3/2) s^(-1)
  Pogutse    = useRelTerm * 2.0 / omegaL                     ! in s/rad

  ionA      (1:nIons)  = thsc_atomicAvalues (1:nIons)                                   ! no units
  ionZ      (1:nIons)  = real (thsc_atomicZvalues (1:nIons))                            ! no units
  iMassInv  (1:nIons)  = 1.0 /(amuMass * ionA (1:nIons) - eMass * ionZ (1:nIons))       ! in g^(-1)
  omegaS    (1:nFreqs) = thsc_detectors (detector) % omegas (1:nFreqs)                  ! in rad/s

  if (specFlux) then
      omegaSbin (1:nFreqs) = 1.0                                                        ! output in power/frequency
  else
      omegaSbin (1:nFreqs) = thsc_detectors (detector) % omegasBin (1:nFreqs)           ! in rad/s
  end if
!
!
!     ...Outer loop over all interaction cells.
!
!
  do cell = 1, thsc_localIRcellCount

     Nele = thsc_cellIR (IR_NELE,cell)  ! # of electrons / cm^3
     Tele = thsc_cellIR (IR_TELE,cell)  ! in K
     Tion = thsc_cellIR (IR_TION,cell)  ! in K
     cx   = thsc_cellIR (IR_CENX,cell)  ! in cm    !
     cy   = thsc_cellIR (IR_CENY,cell)  ! in cm    ! global position of IR cell in domain
     cz   = thsc_cellIR (IR_CENZ,cell)  ! in cm    !
     vFx  = thsc_cellIR (IR_VELX,cell)  ! in cm/s  !
     vFy  = thsc_cellIR (IR_VELY,cell)  ! in cm/s  ! bulk fluid velocity in cell
     vFz  = thsc_cellIR (IR_VELZ,cell)  ! in cm/s  !

     first = IR_CELL_ATTRCOUNT + 1
     last  = IR_CELL_ATTRCOUNT + nIons

     ionNF (1:nIons) = thsc_cellIR (first:last,cell)
!
!
!     ...Check for variable values that will break the calculation.
!
!
     if (Nele <= 0.0) then
         call Driver_abortFlash ("thsc_formLocalSpectrum: Nele <= 0!")
     end if

     if (Tele < 0.0) then
         call Driver_abortFlash ("thsc_formLocalSpectrum: Tele < 0!")
     end if

     if (Tion < 0.0) then
         call Driver_abortFlash ("thsc_formLocalSpectrum: Tion < 0!")
     end if
!
!
!     ...Ok for now. Proceed.
!
!
     Rsqr    = (cx-dx)*(cx-dx) + (cy-dy)*(cy-dy) + (cz-dz)*(cz-dz)
     areaDsr = areaD / Rsqr                                             ! area of detector            ! in sr

     NeleInv            = 1.0 / Nele                                                                  ! in cm^3
     Zbar               = sum (ionZ (1:nIons) * ionNF (1:nIons))        ! Nele/Zbar = total # of ions per volume
     Nion    (1:nIons)  = ionNF (1:nIons) * (Nele / Zbar)               ! individual # of ions per volume
     vTeInv             = 1.0 / sqrt (kB * Tele * eMassInv)             ! inv RMS 1D thermal velocity ! in s/cm
     vTiInv  (1:nIons)  = 1.0 / sqrt (kB * Tion * iMassInv (1:nIons))   ! inv RMS 1D thermal velocity ! in s/cm
     omegaPe            = eSqrt4pi * sqrt (Nele * eMassInv)             ! electron plasma frequency   ! in rad/s
     omegaPi (1:nIons)  = eSqrt4pi * ionZ (1:nIons) * sqrt (Nion (1:nIons) * iMassInv (1:nIons))      ! in rad/s
!
!
!     ...If the laser frequency is <= plasma frequency, then no scattering occurs for
!        the present cell. Exclude also from scattering those scattered frequencies which
!        are less or equal to the plasma frequency. Since the scattered frequencies are
!        ordered from lowest to highest, we need to determine the lowest scattering
!        frequency which is greater than the plasma frequency. No such frequency found
!        means no scattering for this cell.
!
!
     if (omegaL > omegaPe) then
         kL = sqrt (omegaL * omegaL - omegaPe * omegaPe) * cInv                                      ! in rad/cm
     else
         cycle                                      ! this IR cell does not scatter
     end if

     nFirst = 0
     do n = nFreqs, 1, -1
        if (omegaS (n) > omegaPe) then
            nFirst = n
            kS (n) = sqrt (omegaS (n) * omegaS (n) - omegaPe * omegaPe) * cInv                       ! in rad/cm
        end if
     end do

     if (nFirst == 0) cycle                         ! this IR cell does not scatter
!
!
!     ...Inner loops over all laser (I) and detector (S) rays in current interaction cell.
!
!
     nI = thsc_cellIRrayCountI (cell)
     nS = thsc_cellIRrayCountS (cell)

     do i = 1,nI

        ix     = thsc_cellIRrayI (IR_DIRX,i,cell)   !
        iy     = thsc_cellIRrayI (IR_DIRY,i,cell)   ! unit vector i of incident laser ray
        iz     = thsc_cellIRrayI (IR_DIRZ,i,cell)   !
        powerI = thsc_cellIRrayI (IR_POWR,i,cell)   ! power of incident laser ray
        length = thsc_cellIRrayI (IR_DIST,i,cell)   ! distance travelled in IR cell by laser ray       ! in cm
        idotvF = ix * vFx + iy * vFy + iz * vFz     ! dot product between i and fluid bulk velocity    ! in cm/s
        powerI = powerI / real (nS)                 ! distribute laser ray power over detector rays

        do s = 1,nS

           sx       = thsc_cellIRrayS (IR_DIRX,s,cell)   !
           sy       = thsc_cellIRrayS (IR_DIRY,s,cell)   ! unit vector s of exiting detector ray
           sz       = thsc_cellIRrayS (IR_DIRZ,s,cell)   !
           powerS   = thsc_cellIRrayS (IR_POWR,s,cell)   ! relative power loss from IR cell to detector
           sdotvF   = sx * vFx + sy * vFy + sz * vFz     ! dot product between s and fluid bulk velocity ! in cm/s
           cosSA    = sx * ix  + sy * iy  + sz * iz      ! cosine of scattering angle                    ! no units
           cosSA    = min ( 1.0, cosSA)                  ! make sure the cosine is <= 1
           cosSA    = max (-1.0, cosSA)                  ! make sure the cosine is >= -1
           cosSAsqr = cosSA * cosSA                      ! square of cosine of scattering angle          ! no units
           powerD   = powerI * powerS                            ! power of ray that reaches detector
           sxsxEsqr = abs (1.0 - (1.0 - cosSAsqr) * cosPAsqr)    ! angular contribution to spectrum

           scatterFactor =   powerD     & ! power contribution (after exiting domain) ! in erg/s
                           * reSqr      & ! electron radius contribution              ! in cm^2
                           * length     & ! laser ray distance in IR cell             ! in cm
                           * areaDsr    & ! solid angle contribution                  ! no units
                           * sxsxEsqr   & ! angular contribution                      ! no units
                           * Nele         ! electron density contribution             ! in cm^(-3)

           Stotal = 0.0

           do n = nFirst, nFreqs                                 ! loop only over relevant scattering frequencies

              omegaBin = omegaSbin (n)                                                                   ! in rad/s
              omega    = omegaS (n) - omegaL                                                             ! in rad/s
              relFact  = 1.0 + Pogutse * omega                   ! derived first by Pogutse (1964)       ! no units
              kSLsqr   = kS(n) * kS (n) + kL * kL
              kSLcos   = 2 * kS (n) * kL * cosSA
              if (kSLsqr - kSLcos <= 2 * thsc_unitRoundoff * kSLsqr) cycle              ! k is considered zero here
              k = sqrt (kSLsqr - kSLcos)                                                                 ! in rad/cm
              kdotvF   = kS (n) * sdotvF - kL * idotvF                                                   ! in rad/s
              omega    = omega - kdotvF                          ! Doppler effect due to fluid velocity  ! in rad/s
              kInv     = 1.0 / k                                                                         ! in cm/rad
              vk       = omega * kInv                            ! electron phase velocity               ! in cm/s

              if (vk /= 0.0) then

                  alphaE   = omegaPe * vTeInv * kinv                                                     ! no units
                  factor   = - 0.5 * alphaE * alphaE                                                     ! no units
                  xiE      = vk * sqrt2Inv * vTeInv              ! electron normalized phase velocity    ! no units 
                  dZreal   = dZFunctionReal (xiE)                                                        ! no units
                  dZimag   = dZFunctionImag (xiE)                ! Note: dZimag has opposite omega sign  ! no units
                  chiEreal = factor * dZreal                     ! electron susceptibility real part     ! no units
                  chiEimag = factor * dZimag                     ! electron susceptibility imag part     ! no units
                  velDistE = abs ((1.0 / (twoPi * vk)) * dZimag) ! electron Maxwellian distribution      ! in s/cm

                  chiIreal = 0.0                                 ! total ion susceptibility real part    ! no units
                  chiIimag = 0.0                                 ! total ion susceptibility imag part    ! no units
                  velDistI = 0.0                                 ! total ion velocity distribution       ! in s/cm

                  do ion = 1, nIons
                     Zi       = ionZ (ion)                       ! maximum ionization number for ion     ! no units
                     Ei       = Zi * Nion (ion)                  ! number of electrons from ion per cell ! cm^(-3)
                     fracEi   = Ei * NeleInv                     ! fraction of electrons from ion        ! no units
                     alphaI   = omegaPi (ion) * vTiInv (ion) * kinv                                      ! no units
                     factor   = - 0.5 * alphaI * alphaI                                                  ! no units
                     xiI      = vk * sqrt2Inv * vTiInv (ion)     ! ion normalized phase velocity         ! no units 
                     dZreal   = dZFunctionReal (xiI)                                                     ! no units
                     dZimag   = dZFunctionImag (xiI)             ! Note: dZimag has opposite omega sign  ! no units
                     chiIreal = chiIreal + factor * dZreal
                     chiIimag = chiIimag + factor * dZimag
                     fomegak  = abs ((1.0/(twoPi * vk)) * dZimag)! ion Maxwellian distribution           ! in s/cm
                     velDistI = velDistI + Zi * fracEi * fomegak ! sum of ion Maxwellian distribution    ! in s/cm
                  end do

              else

                  alphaE   = omegaPe * vTeInv * kinv
                  chiEreal = alphaE * alphaE                     ! the case if the electron phase
                  chiEimag = 0.0                                 ! velocity is zero => one cannot use
                  velDistE = sqrt2PiInv * vTeInv                 ! the dZimag = 0 value here.

                  chiIreal = 0.0
                  chiIimag = 0.0
                  velDistI = 0.0

                  do ion = 1, nIons
                     Zi       = ionZ (ion)
                     Ei       = Zi * Nion (ion)
                     fracEi   = Ei * NeleInv
                     alphaI   = omegaPi (ion) * vTiInv (ion) * kinv
                     chiIreal = chiIreal + alphaI * alphaI
                     fomegak  = sqrt2PiInv * vTiInv (ion)
                     velDistI = velDistI + Zi * fracEi * fomegak
                  end do

              end if

              epsreal  = 1.0 + chiEreal + chiIreal
              epsimag  = chiEimag + chiIimag
              epsmag2  = epsreal * epsreal + epsimag * epsimag

              Eterm    = ((1.0 + chiIreal) * (1.0 + chiIreal) + chiIimag * chiIimag) * velDistE * kInv / epsmag2
              Iterm    = (       chiEreal  *        chiEreal  + chiEimag * chiEimag) * velDistI * kInv / epsmag2
              Skomega  = Eterm + Iterm

              Stotal = Stotal + Skomega * omegaBin

              thsc_scatteredPower (n) = thsc_scatteredPower (n) &
                                        + scatterFactor   & ! scattering factor                ! in erg/s
                                        * relFact         & ! Pogutse's frequency factor       ! no units
                                        * Skomega         & ! spectral distribution function   ! in s/rad
                                        * omegaBin          ! frequency recording bin size     ! in rad/s

           end do ! loop over scattering frequencies
        end do    ! loop over detector (S) rays in IR cell
     end do       ! loop over laser (I) rays in IR cell
  end do          ! loop over all local IR cells
!
!
!     ...Deallocate used arrays.
!
!
  deallocate (ionA)
  deallocate (ionZ)
  deallocate (ionNF)
  deallocate (iMassInv)
  deallocate (Nion)
  deallocate (omegaPi)
  deallocate (vTiInv)
  deallocate (kS)
  deallocate (omegaS)
  deallocate (omegaSbin)
!
!
!     ...Ready!
!
!
  return

contains

pure real function dZFunctionReal (x)

  use ThomsonScattering_data, ONLY : thsc_dZfunctionTableReal

  implicit none

  real, intent (in)  :: x

  integer :: xL, xM, xU

  real    :: rL, rU
  real    :: xF, xT
  real    :: z

  real, parameter :: c32o105  = 3.0476190476190476e-1
  real, parameter :: c16o15   = 1.0666666666666667
  real, parameter :: c8o3     = 2.6666666666666667
  real, parameter :: sqrtPi   = 1.7724538509055160
  real, parameter :: xMax     = 10.0
  real, parameter :: xStepInv = 100.0   ! corresponds to xStep = 0.01
!
!
!     ...If the argument is small or large, use asymptotic series expansion.
!        Otherwise perform linear interpolation on table data.
!
!
  if (abs (x) > 10.0) then

      z = 1.0 / (x * x)
      dZFunctionReal = ((((59.0625 * z + 13.125) * z + 3.75) * z + 1.5) * z + 1.0) * z

  else if (abs (x) < 0.01) then

      z = x * x
      dZFunctionReal = (((- c32o105 * z + c16o15) * z - c8o3) * z + 4.0) * z - 2.0

  else
      xM = size (thsc_dZfunctionTableReal)

!      if (xM /= 1 + int (2 * xMax * xStepInv)) then
!          write (*,*) ' dZFunctionReal: Bad real dZ function table size! '
!          stop
!      end if

      xT = (xMax + x) * xStepInv                             ! table index position along x-axis
      xL = int (xT)                                          ! integer index x position - 1
      xF = xT - real (xL)                                    ! fraction of x from integer x position
      xL = xL + 1                                            ! lower index x position in tables
      xU = min (xL+1,xM)                                     ! upper index x position in tables
      rL = thsc_dZfunctionTableReal (xL)
      rU = thsc_dZfunctionTableReal (xU)
      dZFunctionReal = rL + (rU - rL) * xF
  end if
!
!
!     ...Ready!
!
!
  return
end function dZFunctionReal

pure real function dZFunctionImag (x)

  use ThomsonScattering_data, ONLY : thsc_dZfunctionTableImag

  implicit none

  real, intent (in)  :: x

  integer :: xL, xM, xU

  real    :: iL, iU
  real    :: xF, xT

  real, parameter :: xMax     = 10.0
  real, parameter :: xStepInv = 100.0   ! corresponds to xStep = 0.01
!
!
!     ...If the argument is small or large, use asymptotic series expansion.
!        Otherwise perform linear interpolation on table data.
!
!
  if (abs (x) > 10.0) then
      dZFunctionImag = 0.0
  else
      xM = size (thsc_dZfunctionTableImag)

!      if (xM /= 1 + int (2 * xMax * xStepInv)) then
!          write (*,*) ' dZFunctionImag: Bad imag dZ function table size! '
!          stop
!      end if

      xT = (xMax + x) * xStepInv                             ! table index position along x-axis
      xL = int (xT)                                          ! integer index x position - 1
      xF = xT - real (xL)                                    ! fraction of x from integer x position
      xL = xL + 1                                            ! lower index x position in tables
      xU = min (xL+1,xM)                                     ! upper index x position in tables
      iL = thsc_dZfunctionTableImag (xL)
      iU = thsc_dZfunctionTableImag (xU)
      dZFunctionImag = iL + (iU - iL) * xF
  end if
!
!
!     ...Ready!
!
!
  return
end function dZFunctionImag

end subroutine thsc_formLocalSpectrum




!                  dZimag   = - 2 * xiE * sqrtPi * exp ( - xiE * xiE)
!                  call thsc_dZFunction (xiE, dZreal, dZimag)     ! Note: dZimag has opposite omega sign
!                     dZimag   = - 2 * xiI * sqrtPi * exp ( - xiI * xiI)
!                     call thsc_dZFunction (xiI, dZreal, dZimag)  ! Note: dZimag has opposite omega sign
!
!      if (n == 5001) then
!      if (detector == 1226 .and. n == 5001) then
!         write (*,*) ' ------------------------------------------ '
!         write (*,*) ' detector    = ',detector
!         write (*,*) ' omega      = ',omega
!         write (*,*) ' omegaBin   = ',omegaBin
!         write (*,*) ' xiE,dZreal = ',xiE,dZreal
!         write (*,*) ' xiE,dZimag = ',xiE,dZimag
!         write (*,*) ' xiI,dZreal = ',xiI,dZreal
!         write (*,*) ' xiI,dZimag = ',xiI,dZimag
!         write (*,'(a,es24.16)') ' cosSA             = ',cosSA
!         write (*,*) ' kS,kL             = ',kS (n),kL
!         write (*,'(a,es24.16)') ' ksqr              = ',ksqr
!         write (*,'(a,es24.16)') ' k,                = ',k
!         write (*,'(a,es24.16)') ' kInv              = ',kInv
!         write (*,'(a,es24.16)') ' vk                = ',vk
!         write (*,'(a,es24.16)') ' omega             = ',omega
!         write (*,*) ' velDistE,velDistI = ',velDistE,velDistI
!         write (*,*) ' chiEreal,chiEimag = ',chiEreal,chiEimag
!         write (*,*) ' chiIreal,chiIimag = ',chiIreal,chiIimag
!         write (*,*) ' epsmag2           = ',epsmag2
!         write (*,*) ' Eterm             = ',((1.0 + chiIreal) * (1.0 + chiIreal) + chiIimag * chiIimag) / epsmag2
!         write (*,*) ' Iterm             = ',(       chiEreal  *        chiEreal  + chiEimag * chiEimag) / epsmag2
!         write (*,*) ' n,Skomega           = ',n,Skomega
!         write (*,*) ' powerD   = ',powerD
!         write (*,*) ' reSqr    = ',reSqr
!         write (*,*) ' length   = ',length
!         write (*,*) ' areaDsr  = ',areaDsr
!         write (*,*) ' relFact  = ',relFact
!         write (*,*) ' sxsxEsqr = ',sxsxEsqr
!         write (*,*) ' Nele     = ',Nele
!         write (*,*) ' Nele * reSqr * 8 pi / 3 = ',Nele * reSqr * (8.0 * PI / 3.0)
!         write (*,*) ' Skomega  = ',Skomega
!         write (*,*) ' omegaBin = ',omegaBin
!         write (*,*) ' scattered Power = ',thsc_scatteredPower (n)
!         write (*,*) ' scattered Power = ',sum (thsc_scatteredPower (nFirst:nFreqs))
!      end if
!
!      if (detector == 1226 .and. n == 5001) then
!         write (*,*) ' detector    = ',detector
!         write (*,*) ' omega      = ',omega
!         write (*,'(a,es24.16)') ' cosSA             = ',cosSA
!         write (*,'(a,es24.16)') ' cosSA - 1.0       = ',cosSA - 1.0
!         write (*,*) ' kS,kL             = ',kS (n),kL
!         write (*,'(a,es24.16)') ' ksqr              = ',ksqr
!         write (*,'(a,es24.16)') ' k,                = ',k
!         write (*,'(a,es24.16)') ' kInv              = ',kInv
!         write (*,'(a,es24.16)') ' vk                = ',vk
!         write (*,'(a,es24.16)') ' vTe               = ',vTe
!         write (*,'(a,es24.16)') ' omega             = ',omega
!         write (*,*) ' velDistE,velDistI = ',velDistE,velDistI
!         write (*,*) ' chiEreal,chiEimag = ',chiEreal,chiEimag
!         write (*,*) ' chiIreal,chiIimag = ',chiIreal,chiIimag
!         write (*,*) ' epsmag2           = ',epsmag2
!         write (*,*) ' Eterm             = ',((1.0 + chiIreal) * (1.0 + chiIreal) + chiIimag * chiIimag) / epsmag2
!         write (*,*) ' Iterm             = ',(       chiEreal  *        chiEreal  + chiEimag * chiEimag) / epsmag2
!         write (*,*) ' powerD*reSqr*length*areaDsr*relFact*sxsxEsqr*Nele = ', &
!                       powerD*reSqr*length*areaDsr*relFact*sxsxEsqr*Nele
!         write (*,*) ' n,Skomega           = ',n,Skomega
!         write (*,*) ' scattered Power = ',powerD*reSqr*length*areaDsr*relFact*sxsxEsqr*Nele*Skomega*omegaBin
!         write (*,*) ' powerD   = ',powerD
!         write (*,*) ' reSqr    = ',reSqr
!         write (*,*) ' length   = ',length
!         write (*,*) ' areaDsr  = ',areaDsr
!         write (*,*) ' relFact  = ',relFact
!         write (*,*) ' sxsxEsqr = ',sxsxEsqr
!         write (*,*) ' Nele     = ',Nele
!         write (*,*) ' Nele * reSqr * 8 pi / 3 = ',Nele * reSqr * (8.0 * PI / 3.0)
!         write (*,*) ' Skomega  = ',Skomega
!         write (*,*) ' omegaBin = ',omegaBin
!         write (*,*) ' scattered Power = ',thsc_scatteredPower (n)
!         write (*,*) ' scattered Power = ',sum (thsc_scatteredPower (nFirst:nFreqs))
!      end if
!
!         write (*,'(a,2es26.18)') ' kSLsqr                 = ',kSLsqr
!         write (*,'(a,2es26.18)') ' kSLcos                 = ',kSLcos
!         write (*,'(a,2es26.18)') ' kSLsqr - kSLcos        = ',kSLsqr - kSLcos
!         write (*,'(a,2es26.18)') ' 2 * e *  kSLsqr        = ',2 * thsc_unitRoundoff * kSLsqr
!                  ksqr = kS (n) * kS (n) + kL * kL - 2 * kS (n) * kL * cosSA
!         write (*,'(a,2es26.18)') ' kS,kL before        = ',kS (n),kL
!         write (*,'(a,2es26.18)') ' kS*kS+kL*kL before  = ',kS (n) * kS (n) + kL * kL
!         write (*,'(a,2es26.18)') ' kS*kS+kL*kL * e     = ',(kS (n) * kS (n) + kL * kL) * thsc_unitRoundoff
!         write (*,'(a,es26.18)') ' 2 kS*kL before      = ',2 * kS (n) * kL
!         write (*,'(a,es26.18)') ' ksqr before         = ',ksqr
!              ksqr     = max (0.0, ksqr)                         ! make sure k*k >= 0
!              k        = sqrt (ksqr)                                                                     ! in rad/cm
!         write (*,'(a,es26.18)') ' cosSA before      = ',cosSA
!         write (*,'(a,es26.18)') ' k before            = ',k
!              if (k == 0.0) cycle                                ! no scattering if k = 0
!         write (*,*) ' ------------------------------------------ '
!         write (*,*) ' cell       = ',cell
!
!     write (*,*) ' sx,sy,sz = ',sx,sy,sz
!     write (*,*) ' powerS   = ',powerS
!     write (*,*) ' sdotvF   = ',sdotvF
!     write (*,*) ' cosSA    = ',cosSA
!     write (*,*) ' ix,iy,iz = ',ix,iy,iz
!     write (*,*) ' powerI   = ',powerI
!     write (*,*) ' length   = ',length
!     write (*,*) ' idotvF   = ',idotvF
!  write (*,*) ' nI,nS = ',nI,nS
!  write (*,*) ' omegaL,omegaPe = ',omegaL,omegaPe
!  write (*,*) ' omegaS = ',omegaS (1:nFreqs)
!  write (*,*) ' thsc_localIRcellCount = ',thsc_localIRcellCount
!  write (*,*) ' areaDsr = ',areaDsr


