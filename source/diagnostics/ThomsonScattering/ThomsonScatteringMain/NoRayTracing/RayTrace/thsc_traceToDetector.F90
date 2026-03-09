!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/RayTrace/thsc_traceToDetector
!!
!! NAME
!!
!!  thsc_traceToDetector
!!
!! SYNOPSIS
!!
!!  call thsc_traceToDetector(real(INOUT)  :: solnvec(:),
!!                            real(in) :: xs,
!!                            real(in) :: ys,
!!                            real(in) :: zs,
!!                            real(in) :: xc,
!!                            real(in) :: yc,
!!                            real(in) :: zc,
!!                            real(in) :: kihatx,
!!                            real(in) :: kihaty,
!!                            real(in) :: kihatz,
!!                            real(in) :: dv,
!!                            real(in) :: power,
!!                            integer(in) :: ibeam,
!!                            integer(in) :: detector,
!!                            logical(OUT)  :: inDetectorCone,
!!                            real(in) :: xl,
!!                            real(in) :: yl,
!!                            real(in) :: zl)
!!
!! DESCRIPTION
!!
!!  Trace a ray from a given scattering location to a detector.
!!
!!  The "tracing" here is just a metter of straight-line geometry.
!!
!!  Detected ray properties will be recorded.
!!
!! ARGUMENTS
!!
!!   solnvec :        Solution vector for the cell containing (xs,ys,zs)
!!
!!   xs :             X-coordinate of scattering location
!!
!!   ys :             Y-coordinate of scattering location
!!
!!   zs :             Z-coordinate of scattering location
!!
!!   xc (as xcArg) :  Cartesian x-coordinate of scattering location
!!
!!   yc (as ycArg) :  Cartesian y-coordinate of scattering location
!!
!!   zc (as zcArg) :  Cartesian z-coordinate of scattering location
!!
!!   kihatx :         x-component of unit vector (xl,yl,zl) -> (xc,yc,zc)
!!
!!   kihaty :         y-component of unit vector (xl,yl,zl) -> (xc,yc,zc)
!!
!!   kihatz :         z-component of unit vector (xl,yl,zl) -> (xc,yc,zc)
!!
!!   dv :             volume of (sub)cell
!!
!!   power :          power factor for this ray (from beam shape and (sub)cell volume)
!!
!!   ibeam :          Beam number
!!
!!   detector :       Detector number.
!!                    If this is less than 0, the ray will still be recorded as a
!!                    "detected ray", but not for a specific detector to whose
!!                    spectrum it can cantribute; this is to allow for accumulation
!!                    of some info about irradation of cells by beams for debugging
!!                    and visualization.
!!
!!   inDetectorCone : Is this location within the cone covered by the detector?
!!                    (always true if detector < 0)
!!
!!   xl :             x-coordinate of corresponding origination point on the lens
!!
!!   yl :             y-coordinate of corresponding origination point on the lens
!!
!!   zl :             z-coordinate of corresponding origination point on the lens
!!
!! SIDE EFFECTS
!!
!!  If selection criteria are satisfied (such that inDetectorCone returns TRUE, and
!!  the cell electron density is below the limit imposed by the critical density),
!!  information will be recorded in "detected ray" storage for later processing.
!!
!!  If PWDE_VAR is defined:
!!  A measure of the current rays's contribution to the total scattered light detectable
!!  from the detector is accumulated in UNK variable PWDE_VAR.
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine thsc_traceToDetector(solnVec,xs,ys,zs,xcArg,ycArg,zcArg,kiHatX,kiHatY,kiHatZ, dv, power, &
                                ibeam,detector,&
                                inDetectorCone,&
                                xl,yl,zl)
  use Grid_interface,         ONLY : Grid_coordTransfm
  use thsc_interface,         ONLY : thsc_recordRayOnDetector, thsc_checkCriticalFreq
  use Eos_interface,          ONLY : Eos_getAbarZbar
  use ThomsonScattering_data, ONLY : thsc_detectors, thsc_electronRadius, thsc_meshMe, thsc_beams
  use ThomsonScattering_data, ONLY : thsc_avogadro

  implicit none
  real, intent(INOUT)  :: solnVec(:)
  real, intent(in)  :: xs, ys, zs
  real, intent(in)  :: xcArg, ycArg, zcArg
  real, intent(in)  :: kiHatX,kiHatY,kiHatZ
  real, intent(in)  :: dv
  real, intent(in)  :: power
  integer, intent(in) :: ibeam, detector
  logical, intent(OUT) :: inDetectorCone
  real, intent(in)  :: xl,yl,zl

!!$  real, intent(INOUT) :: powerIn

  real    :: sa                 !scattering angle
!!$  real    :: kiDotks
  real    :: ksX, ksY, ksZ        !scattered wave vector
  real    :: ksHatX,ksHatY,ksHatZ !unit vector
  real    :: ks2, ksInv

  real    :: apertureAngleHalf
  real    :: xc, yc, zc
  real    :: bx, by, bz
  real    :: centerX, centerY, centerZ
!!$  real    :: targetRadius
  real    :: targetX, targetY, targetZ
  real    :: ux, uy, uz
  real    :: u2x, u2y, u2z
  real    :: vpar,vperp, ud
  real    :: velx,vely,velz
  real    :: cosSa
  real    :: kperpX, kperpY, kperpZ, kperp, kperpInv
  real    :: gamma, cosDetectorAngle
  real    :: ye, nele
  real    :: omgL
#ifdef PWDE_VAR
  real    :: dphi
#endif

  logical :: forbidden

  if (detector > 0) then
     apertureAngleHalf   = thsc_detectors (detector) % apertureAngle * 0.5
     ux         = thsc_detectors (detector) % axisUnit3X
     uy         = thsc_detectors (detector) % axisUnit3Y
     uz         = thsc_detectors (detector) % axisUnit3Z
     centerX    = thsc_detectors (detector) % centerX
     centerY    = thsc_detectors (detector) % centerY
     centerZ    = thsc_detectors (detector) % centerZ
!!$     targetRadius        = thsc_detectors (detector) % targetRadius
     targetX             = thsc_detectors (detector) % targetX
     targetY             = thsc_detectors (detector) % targetY
     targetZ             = thsc_detectors (detector) % targetZ
  else
     ! Fake up something if we do not really record for a detector.
     centerX    = xcArg + (xcArg - thsc_beams(ibeam) % lensX)
     centerY    = ycArg + (ycArg - thsc_beams(ibeam) % lensY)
     centerZ    = zcArg + (zcArg - thsc_beams(ibeam) % lensZ)
     targetX             = xcArg
     targetY             = ycArg
     targetZ             = zcArg
  end if

  ! vector pointing from detector center to detector target center:
  bx = targetX - centerX
  by = targetY - centerY
  bz = targetZ - centerZ
  
  xc = xcArg
  yc = ycArg
  zc = zcArg
  ksX = centerX - xc
  ksY = centerY - yc
  ksZ = centerZ - zc

  ks2 =     ksX*ksX    + ksY*ksY    + ksZ*ksZ
  ksInv = 1.0 / sqrt(ks2)
!!$  kiDotks = ksX*kiHatX + ksY*kiHatY + ksZ*kiHatZ

  !! Compute scattering angle
  ksHatX = ksX * ksInv
  ksHatY = ksY * ksInv
  ksHatZ = ksZ * ksInv
  cosSa =  (ksHatX*kiHatX + ksHatY*kiHatY + ksHatZ*kiHatZ)
  if (abs(cosSa) > 1.0) then
     print*,'cosSA=',cosSa,' (too large!)) at xc,yc,zc=',xc,yc,zc
     cosSa = sign(min(abs(cosSa),1.0),cosSa)
  end if
#ifdef DEBUG_THOMSONSCATTERING
     print*,'cosSA=',cosSa,' at xc,yc,zc=',xc,yc,zc
#endif
  sa = acos(cosSa)
#ifdef DEBUG_THOMSONSCATTERING
  print*,'SA=',sa,' at xc,yc,zc=',xc,yc,zc
#endif

  if (detector > 0) then
  ! Compute angle of scattered light ray with the
  ! detector-center to detector-target-center line
     cosDetectorAngle = - (ksHatX*ux + ksHatY*uy + ksHatZ*uz)

     if (cosDetectorAngle < cos(apertureAngleHalf)) then
#ifdef DEBUG_THOMSONSCATTERING
        print*,'cos(detector angle)=',cosDetectorAngle,' OUTSIDE'
#endif
        inDetectorCone = .FALSE.
        RETURN
     else
#ifdef DEBUG_THOMSONSCATTERING
        print*,'cos(detector angle)=',cosDetectorAngle,' IN CONE'
#endif
        inDetectorCone = .TRUE.
     end if
  else
     inDetectorCone = .FALSE.
  end if


  call Grid_coordTransfm(xs,ys,zs, xc,yc,zc, -1, CARTESIAN, 3, &
       solnVec(VELX_VAR),solnVec(VELY_VAR),solnVec(VELZ_VAR),  &
       velx,             vely,             velz               )
!!$  velx = solnVec(VELX_VAR)
!!$  vely = solnVec(VELY_VAR)
!!$  velz = solnVec(VELZ_VAR)

  vpar  = velx*kiHatX + vely*kiHatY + velz*kiHatZ ! KW: SIGN ??
!!$  vs    = velx*ksHatX + vely*ksHatY + velz*ksHatZ
  vperp = 0.0                !Will only be used as in vperp*sin(sa) anyway. 
  if (abs(cosSa) < 1.0) then
     kperpX = ksHatX - kiHatX * cosSa
     kperpY = ksHatY - kiHatY * cosSa
     kperpZ = ksHatZ - kiHatZ * cosSa
     kperp  = sqrt(kperpX**2 + kperpY**2 + kperpZ**2)
     if (kperp > 0.0) then
        kperpInv = 1.0 / sqrt(kperp)
        u2x = kperpX * kperpInv
        u2y = kperpY * kperpInv
        u2z = kperpZ * kperpInv
        vperp = velx* u2x   + vely* u2y   + velz* u2z
     end if
  end if

  if (detector > 0) then
     ud    = thsc_detectors (detector) % udrift
     gamma = thsc_detectors (detector) % gamma
     omgL  = thsc_detectors (detector) % omgL
  else
     ud    = real(thsc_meshMe)
     gamma = 0.0
     omgL = 2.0*PI*thsc_beams(ibeam) % frequency ! do this always?
  end if

#ifdef DEBUG_THOMSONSCATTERING
  print*,'vpar,vperp,ud,gamma=',vpar,vperp,ud,gamma
#endif

  call Eos_getAbarZbar(solnVec,Ye=ye)
  nele = ye*solnVec(DENS_VAR) * thsc_avogadro
  ! is the cell electron density at or above the  critical density?
  call thsc_checkCriticalFreq(nele,omgL, &
       forbidden)

  if (.NOT. forbidden) then
     call thsc_recordRayOnDetector(solnVec,&
       power=power,          &
       vpar=vpar,vperp=vperp,&
       sa=sa,&
       ud=ud, gamma=gamma, &
       scatterCoords=(/xc,yc,zc/), &
       dv=dv, &
       beam=ibeam,detector=detector, &
       xl=xl,yl=yl,zl=zl)

#ifdef PWDE_VAR
     if (detector > 0) then
        dphi  = thsc_detectors (detector) % dphi
        solnVec(PWDE_VAR) = solnVec(PWDE_VAR) + power / dv   &
          * nele                                          &
          * thsc_electronRadius**2                        &
          * (1.0 - (sin (sa) * cos (dphi)) ** 2)  *  3.0
     end if
#endif

  end if

end subroutine thsc_traceToDetector
