!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/RayTrace/thsc_rayGetPowerIn
!!
!! NAME
!!
!!  thsc_rayGetPowerIn
!!
!! SYNOPSIS
!!
!!  call thsc_rayGetPowerIn(real(in) :: xs,
!!                          real(in) :: ys,
!!                          real(in) :: zs,
!!                          real(INOUT)  :: xc,
!!                          real(INOUT)  :: yc,
!!                          real(INOUT)  :: zc,
!!                          real(OUT)  :: kihatx,
!!                          real(OUT)  :: kihaty,
!!                          real(OUT)  :: kihatz,
!!                          integer(in) :: ibeam,
!!                          real(OUT)  :: powerin,
!!                          logical(OUT)  :: inBeam,
!!                          logical(OUT)  :: inMeasureRegion,
!!                          real(OUT),OPTIONAL  :: xl,
!!                          real(OUT),OPTIONAL  :: yl,
!!                          real(OUT),OPTIONAL  :: zl)
!!
!! DESCRIPTION
!!
!!  Get the power factor ("intensity") that determines how much incoming probe
!!  laser power a location would be exposed to.
!!
!!  The power factor is computed based on geometrical information only, the state
!!  of the matter matters not. That means in particular that attenuation of power
!!  by absorption is not accounted for here; that has to be done later.
!!
!!  Also returns a couple of flags, see inBeam, inMeasureRegion.
!!
!!  Also returns various other pieces of information so they do not have to be
!!  recomputed:
!!    * Cartesian coordinates of scattering location (different from input if 3Din2D tracing)
!!    * Cartesian components of the unit vector \hat k_i (in the direction of incident light)
!!    * Cartesian coordinates of the origination point for the ray to this location on the lens
!!
!! ARGUMENTS
!!
!!   xs,ys,zs : coordinates of the scattering location in the system determined
!!              the the current geometry.
!!
!!   xc,yc,zc : Cartesian coordinates of the scattering location. (OUTPUT)
!!
!!   kihatx,kihaty,kihatz : Cartesian components of ki, a unit vector that points
!!                          (xl,yl,zl) -> (xc,yc,zc) .            (OUTPUT)
!!
!!   ibeam : beam index
!!
!!   powerin : The power factor dependent on the beam width and shape is returned
!!             here.                                              (OUTPUT)
!!
!!   inbeam :  indictor whether the scattering location is in the beam at all (OUTPUT)
!!
!!   inMeasureRegion : indictor whether the scattering location is in the
!!                     measuring region of the beam               (OUTPUT)
!!
!!   xl,yl,zl : Cartesian coordinates of origination point on the lens (OUTPUT)
!!
!!
!!
!!***

#include "ThomsonScattering.h"
#include "constants.h"

subroutine thsc_rayGetPowerIn(xs,ys,zs,xc,yc,zc,kiHatX,kiHatY,kiHatZ,ibeam,powerIn,inBeam,inMeasureRegion,&
     xl,yl,zl)

  use Grid_interface, ONLY : Grid_coordTransfm
  use thsc_beamCrossSectionFunctions, ONLY : thsc_beamCrossSectionWeight
  
  use ThomsonScattering_data, ONLY : thsc_beams, thsc_3Din2D
  implicit none

  real, intent(in)  :: xs, ys, zs
  real, intent(INOUT)  :: xc, yc, zc
  real, intent(OUT) :: kiHatX,kiHatY,kiHatZ
  integer, intent(in) :: ibeam
  real, intent(OUT) :: powerIn
  logical, intent(OUT) :: inBeam, inMeasureRegion
  real, intent(OUT),OPTIONAL :: xl,yl,zl

  character (len = BEAM_STRINGLENGTH) :: gridType

  real    :: lensX, lensY, lensZ
  real    :: Lx, Ly, Lz
  real    :: targetX, targetY, targetZ
  real    :: bx,  by,  bz
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
!!$  real    :: s1, s2
  real    :: bn, bnInv
  real    :: di, dj, dk, dDotB, distC2L, distPar
  real    :: dDotMaj, dDotMin
!!$  real    :: target2LensMagnify
  real    :: magnifyT2L
  real    :: eTx, eTy, eLx, eLy
  real    :: gaussianCenterMajor, gaussianCenterMinor
  real    :: gaussianExponent
  real    :: gaussianRadiusMajor, gaussianRadiusMinor
!!$  real    :: lens2ScatterCellMagnify
  real    :: lensSemiAxisMajor, lensSemiAxisMinor
  real    :: rayWeight
  real    :: targetSemiAxisMajor,      targetSemiAxisMinor
  real    :: targetArea
  real    :: scatterCellSemiAxisMajor, scatterCellSemiAxisMinor
  real    :: scatterCell2TargetFactor
  real    :: diIS, djIS, dkIS
  real    :: tiIS, tjIS, tkIS
  real    :: xIS,  yIS,  zIS
  real    :: distC2IS, distT2IS, scalp
  logical :: inBeamX, inBeamY

  lensX               = thsc_beams (ibeam) % lensX
  lensY               = thsc_beams (ibeam) % lensY
  lensZ               = thsc_beams (ibeam) % lensZ
  targetX             = thsc_beams (ibeam) % targetX
  targetY             = thsc_beams (ibeam) % targetY
  targetZ             = thsc_beams (ibeam) % targetZ

  bx = targetX - lensX         ! beam vector pointing from lens to target
  by = targetY - lensY
  bz = targetZ - lensZ
  ! b = (bx, by, bz) is center-of-lens to center-of-target vector (L(c) -> T(c))

  bn = thsc_beams (ibeam) % distanceLens2Target
  bnInv = 1.0/bn

  call Grid_coordTransfm(xs,ys,zs, xc,yc,zc, -1, CARTESIAN, 3)
  ! d = (di, dj, dk) is center-of-lens to cell vector             (L(c) -> C)
  di = xc - lensX
  dj = yc - lensY
  dk = zc - lensZ

  distC2L = sqrt(di*di + dj*dj + dk*dk)
  kiHatX = di / distC2L
  kiHatY = dj / distC2L
  kiHatZ = dk / distC2L


  ! compute distance of cell location from beam lens along beam axis
  dDotB = di*bx + dj*by + dk*bz

  distPar = dDotB * bnInv

  u1x      = thsc_beams (ibeam) % semiAxisUnitMajorX
  u1y      = thsc_beams (ibeam) % semiAxisUnitMajorY
  u1z      = thsc_beams (ibeam) % semiAxisUnitMajorZ
  u2x      = thsc_beams (ibeam) % semiAxisUnitMinorX
  u2y      = thsc_beams (ibeam) % semiAxisUnitMinorY
  u2z      = thsc_beams (ibeam) % semiAxisUnitMinorZ

  dDotMaj = di*u1x + dj*u1y + dk*u1z
  dDotMin = di*u2x + dj*u2y + dk*u2z

!!$  lens2ScatterCellMagnify = 1.0 + distPar * bnInv * (1.0 - 1. / target2LensMagnify)

  lensSemiAxisMajor     = thsc_beams (ibeam) % lensSemiAxisMajor
  lensSemiAxisMinor     = thsc_beams (ibeam) % lensSemiAxisMinor
  targetSemiAxisMajor   = thsc_beams (ibeam) % targetSemiAxisMajor
  targetSemiAxisMinor   = thsc_beams (ibeam) % targetSemiAxisMinor

  scatterCellSemiAxisMajor =   lensSemiAxisMajor   * (1. - distPar * bnInv) &
                             + targetSemiAxisMajor * (     distPar * bnInv)
  scatterCellSemiAxisMinor =   lensSemiAxisMinor   * (1. - distPar * bnInv) &
                             + targetSemiAxisMinor * (     distPar * bnInv)

  if (targetSemiAxisMajor == scatterCellSemiAxisMajor) then
     scatterCell2TargetFactor = 1.0
  else if (scatterCellSemiAxisMajor == 0.0) then !Does this help?
     scatterCell2TargetFactor = 1.0
  else
     scatterCell2TargetFactor = targetSemiAxisMajor / scatterCellSemiAxisMajor
  end if

  eTx = dDotMaj * targetSemiAxisMajor / scatterCellSemiAxisMajor
  eTy = dDotMin * targetSemiAxisMinor / scatterCellSemiAxisMinor

  ! Is our ray inside the beam?
  inBeamX = (abs(eTx) .LE. targetSemiAxisMajor)
  inBeamY = (abs(eTy) .LE. targetSemiAxisMinor)
  gridType            = thsc_beams (ibeam) % gridType
  select case (gridType)
  case('delta2D','square2D','radial2D','statistical2D')
     inBeam = (inBeamX .AND. inBeamY) 
     if (inBeam) then
        inBeam = ( (  (eTx*targetSemiAxisMinor)**2  &
                    + (eTy*targetSemiAxisMajor)**2  &
                   )   .LE.   (targetSemiAxisMajor*targetSemiAxisMinor)**2  )
     end if
     targetArea = targetSemiAxisMajor*targetSemiAxisMinor  &
          * PI
  case('rectangular2D')
     inBeam = (inBeamX .AND. inBeamY) 
     targetArea = targetSemiAxisMajor*targetSemiAxisMinor * 4.0
  case default
     inBeam = .TRUE.
     call Driver_abortFlash ('[thsc_rayGetPowerIn] ERROR: unknown 3D beam grid type')
  end select
#ifdef DEBUG_THOMSONSCATTERING
  print*,'eTx etc:',inBeam,inBeamX,inBeamY,eTx,eTy, targetSemiAxisMajor, targetSemiAxisMinor
#endif

  if (.NOT. inbeam) RETURN

!!$  lens2ScatterCellMagnify = distPar * bnInv * (1. / target2LensMagnify)

  gaussianCenterMajor = thsc_beams (ibeam) % gaussianCenterMajor
  gaussianCenterMinor = thsc_beams (ibeam) % gaussianCenterMinor
  gaussianExponent    = thsc_beams (ibeam) % gaussianExponent
  gaussianRadiusMajor = thsc_beams (ibeam) % gaussianRadiusMajor
  gaussianRadiusMinor = thsc_beams (ibeam) % gaussianRadiusMinor

  rayWeight = thsc_beamCrossSectionWeight(thsc_beams(ibeam) % crossSectionFunctionType,&
                                           x        = eTx,                 &
                                           y        = eTy,                 &
                                           Cx       = gaussianCenterMajor, &
                                           Cy       = gaussianCenterMinor, &
                                           Rx       = gaussianRadiusMajor, &
                                           Ry       = gaussianRadiusMinor, &
                                           Exponent = gaussianExponent     )

  powerIn = rayWeight           ! * .....
  if (targetArea > powerIn*TINY(targetArea)) powerIn = powerIn / targetArea

  if (rayWeight == 0.0) then
     inBeam = .FALSE.           !??
     RETURN
  end if
  inMeasureRegion = .TRUE.

  magnifyT2L          = thsc_beams (ibeam) % target2LensMagnification

  eLx = eTx * magnifyT2L                              ! local x-coordinate in lens ellipse
  eLy = eTy * magnifyT2L                              ! local y-coordinate in lens ellipse

  Lx = eLx * u1x  +  eLy * u2x  +  lensX              ! global lens ray x-coordinate
  Ly = eLx * u1y  +  eLy * u2y  +  lensY              ! global lens ray y-coordinate
  Lz = eLx * u1z  +  eLy * u2z  +  lensZ              ! global lens ray z-coordinate

  ! Redefine:
  ! d = (di, dj, dk) will be local-on-lens to cell vector           (L(l) -> C)
  di = xc - Lx
  dj = yc - Ly
  dk = zc - Lz

  distC2L = sqrt(di*di + dj*dj + dk*dk)
  kiHatX = di / distC2L
  kiHatY = dj / distC2L
  kiHatZ = dk / distC2L

  if (abs(magnifyT2L - 1.0) .LE. 4.0*epsilon(magnifyT2L)) then
     ! rays from this beam are treated as parallel.
     diIS = di
     djIS = dj
     dkIS = dk
     tiIS = bx
     tjIS = by
     tkIS = bz
     distC2IS = sqrt(diIS*diIS + djIS*djIS + dkIS*dkIS)
     distT2IS = sqrt(tiIS*tiIS + tjIS*tjIS + tkIS*tkIS)
     scalp = diIS*tiIS + djIS*tjIS + dkIS*tkIS
     if (scalp > 0.0) then
        inMeasureRegion = &
             ( ( distC2IS .GT. distT2IS - thsc_beams (ibeam) % powerMeasureDist1 ) .AND. &
               ( distC2IS .LE. distT2IS + thsc_beams (ibeam) % powerMeasureDist2 ) )
     else
        inMeasureRegion = .FALSE.
     end if
  else
     powerIn = powerIn * scatterCell2TargetFactor 
     if (N_DIM == 3 .OR. thsc_3Din2D) then
        powerIn = powerIn * scatterCell2TargetFactor 
     end if
!!$     distParIS = lensSemiAxisMajor * bn / (lensSemiAxisMajor - targetSemiAxisMajor)
!!$     distParISbnInv = lensSemiAxisMajor / (lensSemiAxisMajor - targetSemiAxisMajor)
!!$     xIS =  lensX + distParISbnInv * (targetX - lensX) 
!!$     xIS =  lensX * (1.0 - distParISbnInv) + targetX * distParISbnInv
     xIS = (targetX * lensSemiAxisMajor - lensX * targetSemiAxisMajor) / (lensSemiAxisMajor - targetSemiAxisMajor)
     yIS = (targetY * lensSemiAxisMajor - lensY * targetSemiAxisMajor) / (lensSemiAxisMajor - targetSemiAxisMajor)
     zIS = (targetZ * lensSemiAxisMajor - lensZ * targetSemiAxisMajor) / (lensSemiAxisMajor - targetSemiAxisMajor)
     xIS = (lensX * targetSemiAxisMajor - targetX * lensSemiAxisMajor) / (targetSemiAxisMajor - lensSemiAxisMajor)
     yIS = (lensY * targetSemiAxisMajor - targetY * lensSemiAxisMajor) / (targetSemiAxisMajor - lensSemiAxisMajor)
     zIS = (lensZ * targetSemiAxisMajor - targetZ * lensSemiAxisMajor) / (targetSemiAxisMajor - lensSemiAxisMajor)
     diIS = xc - xIS
     djIS = yc - yIS
     dkIS = zc - zIS
     distC2IS = sqrt(diIS*diIS + djIS*djIS + dkIS*dkIS)
     tiIS = targetX - xIS
     tjIS = targetY - yIS
     tkIS = targetZ - zIS
     tiIS = bx * targetSemiAxisMajor / (targetSemiAxisMajor - lensSemiAxisMajor)
     tjIS = by * targetSemiAxisMajor / (targetSemiAxisMajor - lensSemiAxisMajor)
     tkIS = bz * targetSemiAxisMajor / (targetSemiAxisMajor - lensSemiAxisMajor)
     distT2IS = sqrt(tiIS*tiIS + tjIS*tjIS + tkIS*tkIS)
     scalp = diIS*tiIS + djIS*tjIS + dkIS*tkIS
     if (scalp > 0.0) then
        inMeasureRegion = &
             ( ( distC2IS .GT. distT2IS - thsc_beams (ibeam) % powerMeasureDist1 ) .AND. &
               ( distC2IS .LE. distT2IS + thsc_beams (ibeam) % powerMeasureDist2 ) )
     else
        inMeasureRegion = .FALSE.
     end if
  end if

  
  if (present(xl)) xl = Lx
  if (present(yl)) yl = Ly
  if (present(zl)) zl = Lz

end subroutine thsc_rayGetPowerIn
