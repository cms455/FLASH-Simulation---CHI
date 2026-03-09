!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/LaserBeams/thsc_setupLaserBeams
!!
!! NAME
!!
!!  thsc_setupLaserBeams
!!
!! SYNOPSIS
!!
!!  call thsc_setupLaserBeams ()
!!
!! DESCRIPTION
!!
!!  Sets up and characterizes the Thomson scattering laser beams to be used in the simulation.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  All needed info is read in as runtime parameters.
!!
!!***

subroutine thsc_setupLaserBeams ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use thsc_interface,              ONLY : thsc_laserBeamsCheck,     &
                                          thsc_laserBeamsInfo,      &
                                          thsc_initializeLaserBeams
  
  use ThomsonScattering_data,      ONLY : thsc_laserBeamDepositedEnergy, &
                                          thsc_laserBeams,               &
                                          thsc_laserBeamsAreSetup,       &
                                          thsc_degrees2rad,              &
                                          thsc_gridGeometry,             &
                                          thsc_nanometers2cm,            &
                                          thsc_numberOfLaserBeams,       &
                                          thsc_numberOfPulses,           &
                                          thsc_pulsesAreSetup,           &
                                          thsc_speedOfLight

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  character :: semiAxisMajorTorsionAxis
  
  character (len = BEAM_STRING_LENGTH) :: crossSectionFunctionType
  character (len =  MAX_STRING_LENGTH) :: parameterString

  logical :: badGeometry
  logical :: beams2D, beams3D
  logical :: noEnergyDeposition

  integer :: beam
  integer :: numberOfRays
  integer :: pulseNumber

  real    :: gaussianExponent
  real    :: gaussianRadiusMajor
  real    :: gaussianRadiusMinor
  real    :: gaussianCenterMajor
  real    :: gaussianCenterMinor
  real    :: lensSemiAxisMajor
  real    :: lensX
  real    :: lensY
  real    :: lensZ
  real    :: polarizationAngle
  real    :: semiAxisMajorTorsionAngle
  real    :: targetSemiAxisMajor
  real    :: targetSemiAxisMinor
  real    :: targetX
  real    :: targetY
  real    :: targetZ
  real    :: wavelength
!
!
!     ...Check, if the pulse(s) have been set up. If not, we cannot complete the laser beam(s)
!        data and we must stop. Also currently the Thomson scattering code uses only one
!        laser beam, so setting the number of laser beams > 1 will result in code abortion.
!
!
  if (.not.thsc_pulsesAreSetup) then
      call Driver_abortFlash ("thsc_setupLaserBeams: Pulses are not set up!")
  end if

  if (thsc_numberOfLaserBeams < 1) then
      call Driver_abortFlash ("thsc_setupLaserBeams: No laser beam defined!")
  end if

  if (thsc_numberOfLaserBeams > THSC_MAXLASERBEAMS) then
      call Logfile_stampMessage ("thsc_setupLaserBeams: ERROR")
      call Logfile_stampMessage ("# of laser beams > maximum # of laser beam runtime parameters!")
      call Logfile_stampMessage ("Not enough laser beam runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of laser beam runtime parameters")
      call Logfile_stampMessage ("using the thsc_maxLaserBeams=<number of beams> setup option.")
      call Driver_abortFlash    ("thsc_setupLaserBeams: Not enough laser beam runtime parameters. See Log File!")
  end if

  if (thsc_numberOfLaserBeams > 1) then
      call Driver_abortFlash ("thsc_setupLaserBeams: Currently only 1 Thomson scattering laser beam is allowed!")
  end if

!
!
!     ...Determine the geometrical nature of the laser beams.
!
!  
  beams2D = (thsc_gridGeometry == GRID_2DCARTESIAN)
  beams3D = (thsc_gridGeometry == GRID_3DCARTESIAN)

  badGeometry = (.not.beams2D .and. .not.beams3D)

  if (badGeometry) then
      call Driver_abortFlash ("thsc_setupLaserBeams: Bad geometry for Thomson scattering laser beams!")
  end if
!
!
!     ...Allocate the laser beams array and initialize all laser beams. Allocate also
!        the laser beams energy deposition status array.
!
!  
  allocate (thsc_laserBeams               (1:thsc_numberOfLaserBeams))
  allocate (thsc_laserBeamDepositedEnergy (1:thsc_numberOfLaserBeams))
  
  call thsc_initializeLaserBeams ()
!
!
!     ...Read the laser beam runtime parameters.
!
!  
  do beam = 1, thsc_numberOfLaserBeams

     write (parameterString,'(a,i0)') "thsc_laserCrossSecFuncType_", beam
     call RuntimeParameters_get (parameterString, crossSectionFunctionType)

     write (parameterString,'(a,i0)') "thsc_laserGaussCenterMajor_", beam
     call RuntimeParameters_get (parameterString, gaussianCenterMajor)

     write (parameterString,'(a,i0)') "thsc_laserGaussCenterMinor_", beam
     call RuntimeParameters_get (parameterString, gaussianCenterMinor)

     write (parameterString,'(a,i0)') "thsc_laserGaussExponent_", beam
     call RuntimeParameters_get (parameterString, gaussianExponent)

     write (parameterString,'(a,i0)') "thsc_laserGaussRadiusMajor_", beam
     call RuntimeParameters_get (parameterString, gaussianRadiusMajor)

     write (parameterString,'(a,i0)') "thsc_laserGaussRadiusMinor_", beam
     call RuntimeParameters_get (parameterString, gaussianRadiusMinor)

     write (parameterString,'(a,i0)') "thsc_laserLensSAMajor_", beam
     call RuntimeParameters_get (parameterString, lensSemiAxisMajor)

     write (parameterString,'(a,i0)') "thsc_laserLensX_", beam
     call RuntimeParameters_get (parameterString, lensX)

     write (parameterString,'(a,i0)') "thsc_laserLensY_", beam
     call RuntimeParameters_get (parameterString, lensY)

     write (parameterString,'(a,i0)') "thsc_laserLensZ_", beam
     call RuntimeParameters_get (parameterString, lensZ)

     write (parameterString,'(a,i0)') "thsc_laserNoEnergyDeposition_", beam
     call RuntimeParameters_get (parameterString, noEnergyDeposition)

     write (parameterString,'(a,i0)') "thsc_laserNumberOfRays_", beam
     call RuntimeParameters_get (parameterString, numberOfRays)

     write (parameterString,'(a,i0)') "thsc_laserPolarizationAngle_", beam
     call RuntimeParameters_get (parameterString, polarizationAngle)

     write (parameterString,'(a,i0)') "thsc_laserPulseNumber_", beam
     call RuntimeParameters_get (parameterString, pulseNumber)

     write (parameterString,'(a,i0)') "thsc_laserSAMajorTorsAngle_", beam
     call RuntimeParameters_get (parameterString, semiAxisMajorTorsionAngle)

     write (parameterString,'(a,i0)') "thsc_laserSAMajorTorsAxis_", beam
     call RuntimeParameters_get (parameterString, semiAxisMajorTorsionAxis)

     write (parameterString,'(a,i0)') "thsc_laserTargetSAMajor_", beam
     call RuntimeParameters_get (parameterString, targetSemiAxisMajor)

     write (parameterString,'(a,i0)') "thsc_laserTargetSAMinor_", beam
     call RuntimeParameters_get (parameterString, targetSemiAxisMinor)

     write (parameterString,'(a,i0)') "thsc_laserTargetX_", beam
     call RuntimeParameters_get (parameterString, targetX)

     write (parameterString,'(a,i0)') "thsc_laserTargetY_", beam
     call RuntimeParameters_get (parameterString, targetY)

     write (parameterString,'(a,i0)') "thsc_laserTargetZ_", beam
     call RuntimeParameters_get (parameterString, targetZ)

     write (parameterString,'(a,i0)') "thsc_laserWavelength_", beam
     call RuntimeParameters_get (parameterString, wavelength)
!
!
!     ...Catch any bad data at this point.
!
!  
     if (numberOfRays < 1) then
         write (*,*) ' Laser beam # , number of rays = ',beam, numberOfRays
         call Driver_abortFlash ("thsc_setupLaserBeams: Bad number of rays specified!")
     end if

     if ((pulseNumber < 1) .or. (pulseNumber > thsc_numberOfPulses)) then
         write (*,*) ' Laser beam # , pulse number = ',beam, pulseNumber
         call Driver_abortFlash ("thsc_setupLaserBeams: invalid pulse number!")
     end if
!
!
!     ...Bad 2D laser beam data.
!
!  
     if (beams2D) then

         if (targetSemiAxisMajor <= 0.0) then
             write (*,*) ' Laser beam # , target semiaxis length = ',beam, targetSemiAxisMajor
             call Driver_abortFlash ("thsc_setupLaserBeams: target semiaxis length <= 0!")
         end if

         if (lensSemiAxisMajor <= 0.0) then
             write (*,*) ' Laser beam # , lens semiaxis length = ',beam, lensSemiAxisMajor
             call Driver_abortFlash ("thsc_setupLaserBeams: lens semiaxis length <= 0!")
         end if

         if (      (crossSectionFunctionType /= 'uniform'          ) &
             .and. (crossSectionFunctionType /= 'gaussian1D'       ) &
             .and. (crossSectionFunctionType /= 'gaussianInverse1D') ) then
              write (*,*) ' Laser beam # , cross section function type = ',beam, crossSectionFunctionType
              write (*,*) ' Should be: uniform, gaussian1D or gaussianInverse1D '
              call Driver_abortFlash ("thsc_setupLaserBeams: invalid 2D laser beam cross section function type!")
         end if

     end if
!
!
!     ...Bad 3D laser beam data.
!
!  
     if (beams3D) then

         if (targetSemiAxisMajor <= 0.0) then
             write (*,*) ' Laser beam # , target major semiaxis length = ',beam, targetSemiAxisMajor
             call Driver_abortFlash ("thsc_setupLaserBeams: target major semiaxis length <= 0!")
         end if

         if (targetSemiAxisMinor <= 0.0) then
             write (*,*) ' Laser beam # , target minor semiaxis length = ',beam, targetSemiAxisMinor
             call Driver_abortFlash ("thsc_setupLaserBeams: target minor semiaxis length <= 0!")
         end if

         if (targetSemiAxisMajor < targetSemiAxisMinor) then
             call Driver_abortFlash ("thsc_setupLaserBeams: target semiaxes lengths out of order (major < minor)!")
         end if

         if (lensSemiAxisMajor <= 0.0) then
             write (*,*) ' Laser beam # , lens major semiaxis length = ',beam, lensSemiAxisMajor
             call Driver_abortFlash ("thsc_setupLaserBeams: lens major semiaxis length <= 0!")
         end if

         if ((semiAxisMajorTorsionAngle < 0.0) .or. (semiAxisMajorTorsionAngle > 360.0)) then
             write (*,*) ' Laser beam # , major semiaxis torsion angle = ',beam, semiAxisMajorTorsionAngle
             call Driver_abortFlash ("thsc_setupLaserBeams: invalid major semiaxis torsion angle!")
         end if

         if (      (semiAxisMajorTorsionAxis /= 'x') &
             .and. (semiAxisMajorTorsionAxis /= 'y') &
             .and. (semiAxisMajorTorsionAxis /= 'z') ) then
              write (*,*) ' Laser beam # , major semiaxis torsion axis = ',beam, semiAxisMajorTorsionAxis
              call Driver_abortFlash ("thsc_setupLaserBeams: invalid major semiaxis torsion axis!")
         end if

         if (      (crossSectionFunctionType /= 'uniform'          ) &
             .and. (crossSectionFunctionType /= 'gaussian2D'       ) &
             .and. (crossSectionFunctionType /= 'gaussianInverse2D') ) then
              write (*,*) ' Laser beam # , cross section function type = ',beam, crossSectionFunctionType
              write (*,*) ' Should be: uniform, gaussian2D or gaussianInverse2D '
              call Driver_abortFlash ("thsc_setupLaserBeams: invalid 3D laser beam cross section function type!")
         end if

     end if
!
!
!     ...If a negative polarization angle has been specified, this means that the laser beam consists
!        of unpolarized laser radiation. In order to correctly calculate the unpolarized contribution
!        to the Thomson spectrum, the polarization angle has to be set equal to 45 degrees, as seen
!        from the Thomson scattering angle contribution, which is equal to square of the magnitude of
!        the cross product (theta -> scattering angle, phi -> polarization angle):
!
!           [s x (s x E)]^2  =  1 - sin^2 (theta) * cos^2 (phi)   (for polarized laser)
!                            =  1 - (1/2) * sin^2 (theta)         (for unpolarized laser)
!
!        Hence for an unpolarized laser we must have cos^2 (phi) = 1/2, which gives phi = 45 degrees.
!
!
     if (polarizationAngle < 0.0) then
         polarizationAngle = 45.0
     end if
!
!
!     ...Perform some unit conversions.
!
!
     polarizationAngle         = polarizationAngle         * thsc_degrees2rad        ! convert to radians
     semiAxisMajorTorsionAngle = semiAxisMajorTorsionAngle * thsc_degrees2rad        ! convert to radians
     wavelength                = wavelength                * thsc_nanometers2cm      ! convert to cm
!
!
!     ...Store laser beam data obtained so far into appropriate places.
!
!  
     thsc_laserBeams (beam) % crossSectionFunctionType  = crossSectionFunctionType        ! string
     thsc_laserBeams (beam) % gaussianExponent          = gaussianExponent
     thsc_laserBeams (beam) % gaussianRadiusMajor       = gaussianRadiusMajor             ! in cm
     thsc_laserBeams (beam) % gaussianRadiusMinor       = gaussianRadiusMinor             ! in cm
     thsc_laserBeams (beam) % gaussianCenterMajor       = gaussianCenterMajor             ! in cm
     thsc_laserBeams (beam) % gaussianCenterMinor       = gaussianCenterMinor             ! in cm
     thsc_laserBeams (beam) % frequency                 = thsc_speedOfLight / wavelength  ! in Hz (s^-1)
     thsc_laserBeams (beam) % lensSemiAxisMajor         = lensSemiAxisMajor               ! in cm
     thsc_laserBeams (beam) % lensX                     = lensX                           ! in cm
     thsc_laserBeams (beam) % lensY                     = lensY                           ! in cm
     thsc_laserBeams (beam) % lensZ                     = lensZ                           ! in cm
     thsc_laserBeams (beam) % noEnergyDeposition        = noEnergyDeposition
     thsc_laserBeams (beam) % numberOfRays              = numberOfRays
     thsc_laserBeams (beam) % polarizationAngle         = polarizationAngle               ! in radians
     thsc_laserBeams (beam) % pulseNumber               = pulseNumber
     thsc_laserBeams (beam) % semiAxisMajorTorsionAngle = semiAxisMajorTorsionAngle       ! in radians
     thsc_laserBeams (beam) % semiAxisMajorTorsionAxis  = semiAxisMajorTorsionAxis        ! one character
     thsc_laserBeams (beam) % targetSemiAxisMajor       = targetSemiAxisMajor             ! in cm
     thsc_laserBeams (beam) % targetSemiAxisMinor       = targetSemiAxisMinor             ! in cm
     thsc_laserBeams (beam) % targetX                   = targetX                         ! in cm
     thsc_laserBeams (beam) % targetY                   = targetY                         ! in cm
     thsc_laserBeams (beam) % targetZ                   = targetZ                         ! in cm
     thsc_laserBeams (beam) % wavelength                = wavelength                      ! in cm

  enddo
!
!
!     ...Extract more laser beam info (if needed) and check the gathered laser beams data.
!        These routines call geometry specific subroutines.
!
!  
  call thsc_laserBeamsInfo  ()
  call thsc_laserBeamsCheck ()
!
!
!     ...Set beams status indicator.
!
!
  thsc_laserBeamsAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupLaserBeams
