!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_detectorsInfo3DRec
!!
!! NAME
!!
!!  thsc_detectorsInfo3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_detectorsInfo3DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the Thomson Scattering detectors placed in 3D rectangular (cartesian)
!!  space. In here all detector information is generated that can be generated at initialization.
!!  Currently it contains the following:
!!
!!         1) -
!!
!!         2) Calculate the detector center to target center distance.
!!
!!         3) Calculate the unit normal vector.
!!
!!         4) Set dphi (currenty to constant pi/4)
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!***

subroutine thsc_detectorsInfo3DRec ()

  use Driver_interface,    ONLY : Driver_abortFlash

  use Logfile_interface,   ONLY : Logfile_stamp

  use ThomsonScattering_data,ONLY:thsc_beams,                 &
                                  thsc_detectors,             &
                                  C => thsc_speedOfLight,     &
                                  thsc_computeSpectra,        &
                                  thsc_globalMe,              &
                                  thsc_normalizedTolerance,   &
                                  thsc_numberOfDetectors

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  integer :: detector
  integer :: i, npts

  real, parameter :: pi2=2.0*PI
  real    :: apertureAngle, effectiveApertureAngle
  real    :: det2TargLength, det2TargLengthInv
  real    :: bx, by, bz
  real    :: centerX, centerY, centerZ
  real    :: norm3
  real    :: targetRadius
  real    :: targetX, targetY, targetZ
  real    :: u3x, u3y, u3z
  real    :: omgL
  real    :: lamsMin, lamsMax
!!$  real    :: omgsMin, omgsMax
  real    :: minf,    maxf
  real, pointer   :: omgs(:)

!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, thsc_numberOfDetectors

     apertureAngle       = thsc_detectors (detector) % apertureAngle
     centerX            = thsc_detectors (detector) % centerX
     centerY            = thsc_detectors (detector) % centerY
     centerZ            = thsc_detectors (detector) % centerZ
     targetRadius        = thsc_detectors (detector) % targetRadius
     targetX             = thsc_detectors (detector) % targetX
     targetY             = thsc_detectors (detector) % targetY
     targetZ             = thsc_detectors (detector) % targetZ
!
!
!
!
!     ...Calculate distance from detector center to detection target and store in detectors array.
!
!
     bx = targetX - centerX        ! detector vector pointing from center to detection target
     by = targetY - centerY
     bz = targetZ - centerZ

     det2TargLength    = sqrt (bx * bx + by * by + bz * bz)
     det2TargLengthInv = 1.0 / det2TargLength

     thsc_detectors (detector) % distance2Target = det2TargLength
!
!
!     ...If a valid target radius has been  set as a runtime parameter, calculate and store the
!        aperture angle from it.     
!        Otherwise use the supplied aperture angle.
!
!
     if (targetRadius > 0.0) then
        effectiveApertureAngle = 2.0 * atan(targetRadius*det2TargLengthInv)
        if (effectiveApertureAngle .NE. apertureAngle) then
           if (apertureAngle .GE. 0.0) then
              if (thsc_globalMe == MASTER_PE) then
999              format('NOTICE: effective aperture angle',G15.5,&
                      ' computed from targetRadius for detector',I3,&
                      ' overrides the specified aperture angle of',G15.5)
                 write(*,999) effectiveApertureAngle, detector, apertureAngle
              end if
           end if
           apertureAngle = effectiveApertureAngle
        end if
     end if

     if (targetRadius < 0.0) then
         thsc_detectors (detector) % targetRadius = tan (apertureAngle * 0.5) * det2TargLength
     end if


     thsc_detectors (detector) % apertureAngle = apertureAngle
!
!     ...Set up 3 orthogonal unit vectors with the 3rd unit vector u3 along the detector
!        center line and pointing from detector center to detection target:
!
!
!                                    T
!                                   /
!                                  /
!                                 /
!                                /
!                          u1   /            u1 x u2 = u3
!                           |  u3
!                           | /
!                           |/
!                           C------u2
!
!
!        The 1st unit vector u1 will be aligned with one of the global X,Y,Z axis, the
!        choice of the axis depending on the magnitude of the detector vector projection onto
!        the XY,XZ,YZ planes:
!
!               XY-plane projection of detector vector largest -> align along Z axis
!               XZ-plane projection of detector vector largest -> align along Y axis
!               YZ-plane projection of detector vector largest -> align along X axis
!
!               align along Z axis -> means: u1 torsion angle with Z axis is zero
!               align along Y axis -> means: u1 torsion angle with Y axis is zero
!               align along X axis -> means: u1 torsion angle with X axis is zero
!
!        The 2nd unit vector u2 will be placed at right angles to u1 in clockwise rotation
!        when looking along the detector line from detector -> target. The 3D unit system u1,u2,u3
!        will form a right handed coordinate system in which u1 x u2 = u3.
!
!
     u3x = bx * det2TargLengthInv
     u3y = by * det2TargLengthInv
     u3z = bz * det2TargLengthInv

!
!     ...unit vector components are ready. Check for unit vector conditions and if ok
!        store into detectors array.
!
!
     norm3   = u3x * u3x  +  u3y * u3y  +  u3z * u3z

     if (     (norm3 > 1.0 + thsc_normalizedTolerance) &
         .or. (norm3 < 1.0 - thsc_normalizedTolerance) ) then
          call Driver_abortFlash ("thsc_detectorsInfo3DRec: 3rd unit vector not normalized!")
     end if

     thsc_detectors (detector) % axisUnit3X = u3x
     thsc_detectors (detector) % axisUnit3Y = u3y
     thsc_detectors (detector) % axisUnit3Z = u3z

     thsc_detectors (detector) % dphi       =  0.25*PI

!!minf=1e7*2*pi*C/(omgL*LamsMax);     % minimum scattered frequency
!!maxf=1e7*2*pi*C/(omgL*LamsMin);     % maximum scattered frequency

!!delta_omg= (maxf-minf)/(npts-1);

!!omgs=minf:delta_omg:maxf;       

!!omgs=omgL*omgs;                % scattered freq. range

     if (thsc_computeSpectra) then
        npts                = thsc_detectors (detector) % npts
        if (npts > 0) then
           lamsMin             = thsc_detectors (detector) % LamsMin
           lamsMax             = thsc_detectors (detector) % LamsMax
           omgL                = thsc_detectors (detector) % omgL
           omgs               => thsc_detectors (detector) % omgs 
!!$        print*,'pi2,C,omgL,lamsMax=',pi2,C,omgL,lamsMax,size(omgs)
           minf=1.e7*pi2*C/(omgL*lamsMax)      ! minimum scattered frequency
!!$        print*,'minf=',minf
           maxf=1.e7*pi2*C/(omgL*lamsMin)      ! maximum scattered frequency
!!$        deltaOmg = (maxf-minf)/(npts-1)
           if (npts > 1) then
              do i=1,npts
                 omgs(i) = omgL * (Real(npts-i)*minf + Real(i-1)*maxf) / Real(npts-1)
              end do
           else
              omgs(1) = omgL * 0.5 * (minf + maxf)
           end if
           thsc_detectors (detector) % omgsMin = omgs(1)
           thsc_detectors (detector) % omgsMax = omgs(npts)
        end if

     end if

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_detectorsInfo3DRec
