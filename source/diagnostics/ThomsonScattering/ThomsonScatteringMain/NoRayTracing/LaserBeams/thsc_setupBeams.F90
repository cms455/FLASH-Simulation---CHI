!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserBeams/thsc_setupBeams
!!
!! NAME
!!
!!  thsc_setupBeams
!!
!! SYNOPSIS
!!
!!  call thsc_setupBeams ()
!!
!! DESCRIPTION
!!
!!  Sets up and characterizes the beams to be used as probe lasers for
!!  Thomson scattering diagnostics.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  All needed info is read in as runtime parameters.
!!
!!***

subroutine thsc_setupBeams ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use thsc_interface,                ONLY : thsc_beamsCheck,      &
                                          thsc_beamsInfo,       &
                                          thsc_initializeBeams
  
  use ThomsonScattering_data,          ONLY : thsc_beams,             &
                                          thsc_beamsAreSetup,     &
                                          thsc_degrees2rad,       &
                                          thsc_gridGeometry,      &
                                          thsc_3Din2D,            &
                                          thsc_microns2cm,        &
                                          thsc_numberOfBeams,     &
                                          thsc_numberOfPulses,   &
                                          thsc_beamAccuPower,    &
                                          thsc_beamMeasuredPower,&
                                          thsc_pulsesAreSetup,   &
                                          thsc_numberOfDetectors, &
                                          thsc_speedOfLight

  use ThomsonScattering_data, ONLY :      thsc_electronCharge,       &
                                          thsc_electronMass

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  character :: semiAxisMajorTorsionAxis
  
  character (len = BEAM_STRINGLENGTH) :: crossSectionFunctionType
  character (len = BEAM_STRINGLENGTH) :: gridType
  character (len =  MAX_STRING_LENGTH) :: parameterString

  logical :: beams1D, beams2D, beams3D

  integer :: beam
  integer :: detector

  integer :: pulseNumber

  real    :: criticalDensityFactor
  real    :: gaussianExponent
  real    :: gaussianRadiusMajor
  real    :: gaussianRadiusMinor
  real    :: gaussianCenterMajor
  real    :: gaussianCenterMinor
  real    :: lensSemiAxisMajor
  real    :: lensX
  real    :: lensY
  real    :: lensZ
  real    :: semiAxisMajorTorsionAngle
  real    :: targetSemiAxisMajor
  real    :: targetSemiAxisMinor
  real    :: targetX
  real    :: targetY
  real    :: targetZ
  real    :: powerMeasureDist1, powerMeasureDist2
  real    :: wavelength
  real    :: dphi      
!
!
!     ...Check, if the pulse(s) have been set up. If not, we cannot complete the beam(s)
!        data and we must stop.
!
!  
  beams1D =     (thsc_gridGeometry == GRID_1DCARTESIAN)   &
           .or. (thsc_gridGeometry == GRID_1DSPHERICAL)   &
           .or. (thsc_gridGeometry == GRID_1DPOLAR)       &
           .or. (thsc_gridGeometry == GRID_1DCYLINDRICAL  )

  beams2D =     (thsc_gridGeometry == GRID_2DCARTESIAN)   &
           .or. (thsc_gridGeometry == GRID_2DSPHERICAL)   &
           .or. (thsc_gridGeometry == GRID_2DPOLAR)       &
           .or. (thsc_gridGeometry == GRID_2DCYLINDRICAL .and. .not.thsc_3Din2D)

  beams3D =     (thsc_gridGeometry == GRID_3DCARTESIAN)   &
           .or. (thsc_gridGeometry == GRID_3DCYLINDRICAL) &
           .or. (thsc_gridGeometry == GRID_3DSPHERICAL)   &
           .or. (thsc_gridGeometry == GRID_3DPOLAR)       &
           .or. (thsc_gridGeometry == GRID_2DCYLINDRICAL .and. thsc_3Din2D)

  if (beams1D .or. beams2D) then
      call Driver_abortFlash ("thsc_setupBeams: 1D or 2D geometry! Proton imaging makes no sense!")
  end if
!
!
!     ...Allocate the beams array and initialize all beams.
!
!  
  allocate (thsc_beams (1:thsc_numberOfBeams))
  allocate (thsc_beamAccuPower (1:thsc_numberOfBeams))
  allocate (thsc_beamMeasuredPower (1:thsc_numberOfBeams))

  call thsc_initializeBeams ()
!
!
!     ...Read the beam runtime parameters.
!
!  
  do beam = 1, thsc_numberOfBeams

     write (parameterString,'(a,i0)') "thsc_beamLensX_", beam
     call RuntimeParameters_get (parameterString, lensX)

     write (parameterString,'(a,i0)') "thsc_beamLensY_", beam
     call RuntimeParameters_get (parameterString, lensY)

     write (parameterString,'(a,i0)') "thsc_beamLensZ_", beam
     call RuntimeParameters_get (parameterString, lensZ)

     write (parameterString,'(a,i0)') "thsc_beamTargetX_", beam
     call RuntimeParameters_get (parameterString, targetX)

     write (parameterString,'(a,i0)') "thsc_beamTargetY_", beam
     call RuntimeParameters_get (parameterString, targetY)

     write (parameterString,'(a,i0)') "thsc_beamTargetZ_", beam
     call RuntimeParameters_get (parameterString, targetZ)

     write (parameterString,'(a,i0)') "thsc_targetSemiAxisMajor_", beam
     call RuntimeParameters_get (parameterString, targetSemiAxisMajor)

     write (parameterString,'(a,i0)') "thsc_targetSemiAxisMinor_", beam
     call RuntimeParameters_get (parameterString, targetSemiAxisMinor)

     write (parameterString,'(a,i0)') "thsc_lensSemiAxisMajor_", beam
     call RuntimeParameters_get (parameterString, lensSemiAxisMajor)

     write (parameterString,'(a,i0)') "thsc_semiAxisMajorTorsionAngle_", beam
     call RuntimeParameters_get (parameterString, semiAxisMajorTorsionAngle)

     write (parameterString,'(a,i0)') "thsc_semiAxisMajorTorsionAxis_", beam
     call RuntimeParameters_get (parameterString, semiAxisMajorTorsionAxis)

     write (parameterString,'(a,i0)') "thsc_beamPowerMeasureDist1_", beam
     call RuntimeParameters_get (parameterString, powerMeasureDist1)

     write (parameterString,'(a,i0)') "thsc_beamPowerMeasureDist2_", beam
     call RuntimeParameters_get (parameterString, powerMeasureDist2)

     write (parameterString,'(a,i0)') "thsc_pulseNumber_", beam
     call RuntimeParameters_get (parameterString, pulseNumber)

     write (parameterString,'(a,i0)') "thsc_wavelength_", beam
     call RuntimeParameters_get (parameterString, wavelength)

     write (parameterString,'(a,i0)') "thsc_crossSectionFunctionType_", beam
     call RuntimeParameters_get (parameterString, crossSectionFunctionType)

     write (parameterString,'(a,i0)') "thsc_gaussianExponent_", beam
     call RuntimeParameters_get (parameterString, gaussianExponent)

     write (parameterString,'(a,i0)') "thsc_gaussianRadiusMajor_", beam
     call RuntimeParameters_get (parameterString, gaussianRadiusMajor)

     write (parameterString,'(a,i0)') "thsc_gaussianRadiusMinor_", beam
     call RuntimeParameters_get (parameterString, gaussianRadiusMinor)

     write (parameterString,'(a,i0)') "thsc_gaussianCenterMajor_", beam
     call RuntimeParameters_get (parameterString, gaussianCenterMajor)

     write (parameterString,'(a,i0)') "thsc_gaussianCenterMinor_", beam
     call RuntimeParameters_get (parameterString, gaussianCenterMinor)

     write (parameterString,'(a,i0)') "thsc_beamDphi_", beam
     call RuntimeParameters_get (parameterString, dphi)

     write (parameterString,'(a,i0)') "thsc_beamDetector_", beam
     call RuntimeParameters_get (parameterString, detector)

     write (parameterString,'(a,i0)') "thsc_gridType_", beam
     call RuntimeParameters_get (parameterString, gridType)
!
!
!     ...Catch any bad data at this point.
!
!  

     if ((pulseNumber < 1) .or. (pulseNumber > thsc_numberOfPulses)) then
         write (*,*) ' Beam # , pulse number = ',beam, pulseNumber
         call Driver_abortFlash ("thsc_setupBeams: invalid pulse number!")
     end if
!
!
!     ...Bad 1D beam data (not supported).
!
!  
     if (beams1D) then

         write (*,*) ' Beam # , beams1D/2D/3D = ',beam, beams1D,beams2D,beams3D
         call Driver_abortFlash ("thsc_setupBeams: !D geometry not supported!")

     end if
!
!
!     ...Bad 2D beam data.
!
!  
     if (beams2D) then

         if (targetSemiAxisMajor <= 0.0) then
             write (*,*) ' Beam # , target semiaxis length = ',beam, targetSemiAxisMajor
             call Driver_abortFlash ("thsc_setupBeams: target semiaxis length <= 0!")
         end if

         if (lensSemiAxisMajor <= 0.0) then
             write (*,*) ' Beam # , lens semiaxis length = ',beam, lensSemiAxisMajor
             call Driver_abortFlash ("thsc_setupBeams: lens semiaxis length <= 0!")
         end if

         if (      (gridType /= 'regular1D'    ) &
             .and. (gridType /= 'statistical1D') ) then
              write (*,*) ' Beam # , grid type = ',beam, gridType
              write (*,*) ' Should be: regular1D or statistical1D '
              call Driver_abortFlash ("thsc_setupBeams: invalid 2D beam grid type!")
         end if

         if (      (crossSectionFunctionType /= 'uniform'          ) &
             .and. (crossSectionFunctionType /= 'gaussian1D'       ) &
             .and. (crossSectionFunctionType /= 'gaussianInverse1D') ) then
              write (*,*) ' Beam # , cross section function type = ',beam, crossSectionFunctionType
              write (*,*) ' Should be: uniform, gaussian1D or gaussianInverse1D '
              call Driver_abortFlash ("thsc_setupBeams: invalid 2D beam cross section function type!")
         end if

     end if
!
!
!     ...Bad 3D beam data.
!
!  
     if (beams3D) then

         if (targetSemiAxisMajor <= 0.0) then
             write (*,*) ' Beam # , target major semiaxis length = ',beam, targetSemiAxisMajor
             call Driver_abortFlash ("thsc_setupBeams: target major semiaxis length <= 0!")
         end if

         if (targetSemiAxisMinor <= 0.0) then
             write (*,*) ' Beam # , target minor semiaxis length = ',beam, targetSemiAxisMinor
             call Driver_abortFlash ("thsc_setupBeams: target minor semiaxis length <= 0!")
         end if

         if (targetSemiAxisMajor < targetSemiAxisMinor) then
             call Driver_abortFlash ("thsc_setupBeams: target semiaxes lengths out of order (major < minor)!")
         end if

         if (lensSemiAxisMajor <= 0.0) then
             write (*,*) ' Beam # , lens major semiaxis length = ',beam, lensSemiAxisMajor
             call Driver_abortFlash ("thsc_setupBeams: lens major semiaxis length <= 0!")
         end if

         if ((semiAxisMajorTorsionAngle < 0.0) .or. (semiAxisMajorTorsionAngle > 360.0)) then
             write (*,*) ' Beam # , major semiaxis torsion angle = ',beam, semiAxisMajorTorsionAngle
             call Driver_abortFlash ("thsc_setupBeams: invalid major semiaxis torsion angle!")
         end if

         if (      (gridType /= 'square2D'     ) &
             .and. (gridType /= 'delta2D'      ) &
             .and. (gridType /= 'radial2D'     ) &
             .and. (gridType /= 'rectangular2D') &
             .and. (gridType /= 'statistical2D') ) then
              write (*,*) ' Beam # , grid type = ',beam, gridType
              write (*,*) ' Should be: square2D, radial2D, delta2D, rectangular2D or statistical2D '
              call Driver_abortFlash ("thsc_setupBeams: invalid 3D beam grid type!")
         end if

         if (      (semiAxisMajorTorsionAxis /= 'x') &
             .and. (semiAxisMajorTorsionAxis /= 'y') &
             .and. (semiAxisMajorTorsionAxis /= 'z') ) then
              write (*,*) ' Beam # , major semiaxis torsion axis = ',beam, semiAxisMajorTorsionAxis
              call Driver_abortFlash ("thsc_setupBeams: invalid major semiaxis torsion axis!")
         end if

         if (      (crossSectionFunctionType /= 'uniform'          ) &
             .and. (crossSectionFunctionType /= 'gaussian2D'       ) &
             .and. (crossSectionFunctionType /= 'gaussianInverse2D') ) then
              write (*,*) ' Beam # , cross section function type = ',beam, crossSectionFunctionType
              write (*,*) ' Should be: uniform, gaussian2D or gaussianInverse2D '
              call Driver_abortFlash ("thsc_setupBeams: invalid 3D beam cross section function type!")
         end if

     end if

     if (detector < 1 .or. detector > thsc_numberOfDetectors) then
         write (*,*) ' Beam # , target detector # = ',beam, detector
         call Driver_abortFlash ("thsc_setupBeams: No valid detector specified for beam!")
     end if

!
!
!     ...Perform some unit conversions.
!
!
     wavelength                = wavelength                * thsc_microns2cm         ! convert to cm
     semiAxisMajorTorsionAngle = semiAxisMajorTorsionAngle * thsc_degrees2rad        ! convert to radians
     dphi                      = dphi                      * thsc_degrees2rad        ! convert to radians



     criticalDensityFactor = thsc_electronMass * PI / (thsc_electronCharge * thsc_electronCharge)
!
!
!     ...Store beam data obtained so far into appropriate places.
!
!  
     thsc_beams (beam) % detector                  = detector

     thsc_beams (beam) % crossSectionFunctionType  = crossSectionFunctionType        ! string
     thsc_beams (beam) % gaussianExponent          = gaussianExponent
     thsc_beams (beam) % gaussianRadiusMajor       = gaussianRadiusMajor             ! in cm
     thsc_beams (beam) % gaussianRadiusMinor       = gaussianRadiusMinor             ! in cm
     thsc_beams (beam) % gaussianCenterMajor       = gaussianCenterMajor             ! in cm
     thsc_beams (beam) % gaussianCenterMinor       = gaussianCenterMinor             ! in cm
     thsc_beams (beam) % frequency                 = thsc_speedOfLight / wavelength    ! in Hz (s^-1)
     thsc_beams (beam) % criticalDensity           = criticalDensityFactor * ( thsc_beams (beam) % frequency )**2
     thsc_beams (beam) % omgL                      = 2.0*PI*thsc_beams (beam) % frequency
     thsc_beams (beam) % gridType                  = gridType                        ! string
     thsc_beams (beam) % lensSemiAxisMajor         = lensSemiAxisMajor               ! in cm
     thsc_beams (beam) % lensX                     = lensX                           ! in cm
     thsc_beams (beam) % lensY                     = lensY                           ! in cm
     thsc_beams (beam) % lensZ                     = lensZ                           ! in cm
     thsc_beams (beam) % pulseNumber               = pulseNumber
     thsc_beams (beam) % powerMeasureDist1         = powerMeasureDist1               ! in cm
     thsc_beams (beam) % powerMeasureDist2         = powerMeasureDist2               ! in cm
     thsc_beams (beam) % semiAxisMajorTorsionAngle = semiAxisMajorTorsionAngle       ! in radians
     thsc_beams (beam) % semiAxisMajorTorsionAxis  = semiAxisMajorTorsionAxis        ! one character
     thsc_beams (beam) % targetSemiAxisMajor       = targetSemiAxisMajor             ! in cm
     thsc_beams (beam) % targetSemiAxisMinor       = targetSemiAxisMinor             ! in cm
     thsc_beams (beam) % targetX                   = targetX                         ! in cm
     thsc_beams (beam) % targetY                   = targetY                         ! in cm
     thsc_beams (beam) % targetZ                   = targetZ                         ! in cm
     thsc_beams (beam) % wavelength                = wavelength                      ! in cm
     thsc_beams (beam) % dphi                      = dphi                            ! in radians

  enddo
!
!
!     ...Extract more beam info (if needed) and check the gathered beams data.
!        These routines call geometry specific subroutines.
!
!  
  call thsc_beamsInfo  ()
  call thsc_beamsCheck ()
!
!
!     ...Set beams status indicator.
!
!
  thsc_beamsAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupBeams
