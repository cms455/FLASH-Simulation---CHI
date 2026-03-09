!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_recordRayOnDetector
!!
!! NAME
!!
!!  thsc_recordRayOnDetector
!!
!! SYNOPSIS
!!
!!  call thsc_recordRayOnDetector(real(in) :: solnVec(:),
!!                                real(in) :: power,
!!                                real(in) :: vpar,
!!                                real(in) :: vperp,
!!                                real(in) :: sa,
!!                                real(in) :: ud,
!!                                real(in) :: gamma,
!!                                real(in) :: scatterCoords(MDIM),
!!                                real(in) :: dv,
!!                                integer(in) :: beam,
!!                                integer(in) :: detector,
!!                                real(in) :: xl,
!!                                real(in) :: yl,
!!                                real(in) :: zl)
!!
!! DESCRIPTION
!!
!!  Records the ray on the specified detector. The ray has an initial
!!  position and direction (velocity). The routine records the data required for
!!  computing the contibution from the path of this ray to the Thomson spectrum
!!  at this detector location. Rays which miss the
!!  screen plane entirely are not recorded.
!!
!!  On successful recording, thsc_detectedRayCount is incremented and information
!!  for the current ray is added to the thsc_detectedRays array.
!!
!!
!!
!! ARGUMENTS
!!
!!   solnVec :        solution state
!!
!!   power :          power factor for this ray (from beam shape and (sub)cell volume)
!!
!!   vpar :           velocity parallel
!!
!!   vperp :          velocity perpendicular
!!
!!   sa :             scattering angle
!!
!!   ud :             relative drift velocity between the electrons and ions in along k
!!
!!   gamma :          angle between k and the drift velocity ud in radians
!!
!!   scatterCoords : Cartesian coordinates of scattering location
!!
!!   dv :       volume of cell or subcell; this is recorded separately only for
!!              the benefit of writing some diagnstic variables, a volume factor
!!              is already included in the 'power' factor.
!!
!!   beam     : probe beam number whence the ray comes
!!
!!   detector : detector number on which to record the ray
!!
!!   xl :             x-coordinate of corresponding origination point on the lens
!!
!!   yl :             y-coordinate of corresponding origination point on the lens
!!
!!   zl :             z-coordinate of corresponding origination point on the lens
!!
!!
!! NOTES
!!
!!  The implementation calls PlasmaState_getComposition to get the composition in
!!  terms of elements.
!!
!!  The attribute DETECTOR_DPHI is taken from the 'dphi' field of the beam or detector.
!!
!!  Several other attributes are only initialized with preliminary constants here
!!  and are supposed to be filled with meaningful data later; these are DETECTOR_ATTEN,
!!  DETECTOR_DPHIOUT, DETECTOR_FARRO1, DETECTOR_FARRO2, and DETECTOR_ATTEN2.
!!
!!  If thsc_detectedRayCount would exceed thsc_maxRayCount, thsc_detectedRayCount and
!!  the thsc_detectedRays array is unmodified, and a warning may be issued.
!!***

subroutine thsc_recordRayOnDetector (solnVec, &
     power, &
     vpar, vperp, &
     sa, &
     ud, gamma, &
     scatterCoords, dv, &
     beam, detector, &
     xl,yl,zl)

  use ThomsonScattering_data,      ONLY : thsc_detectors,              &
                                      thsc_beams,                 &
                                      thsc_meshMe,                &
                                      thsc_detectedRayCount,      &
                                      thsc_maxRayCount,           &
                                      thsc_numMaxRayWarnings,     &
                                      thsc_detectedRays,          &
                                      thsc_detectedRayDiagnostics,&
                                      thsc_numberOfDiagnostics,   &
                                      thsc_avogadro

  use PlasmaState_interface,   ONLY : PlasmaState_getComposition
  use Driver_interface,        ONLY : Driver_abortFlash
  use Eos_interface,           ONLY : Eos_getAbarZbar

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  real,    intent(in)  :: solnVec(:)
  real,    intent (in) :: power
  real,    intent (in) :: vpar, vperp, ud
  real,    intent (in) :: sa, gamma
  real,    intent (in) :: scatterCoords(MDIM)
  real,    intent (in) :: dv
  integer, intent (in) :: detector, beam
  real,    intent (in) :: xl,yl,zl

  logical :: onScreen
  logical :: recordRay

  integer :: numElems, nFrac,compOffs

  real    :: cpdotn
  real    :: cpvx, cpvy, cpvz
  real    :: x, y

  real    :: tion, tele, nele
  real    :: ye
  real    :: dphi

  if (thsc_detectedRayDiagnostics) then
     compOffs = DETECTOR_ATTRCOUNT0+thsc_numberOfDiagnostics
  else
     compOffs = DETECTOR_ATTRCOUNT0
  end if
!
!
!     ...Load the detector specifics.
!
!
  dphi =  0.25*PI
  if (detector > 0) then
     dphi  = thsc_detectors (detector) % dphi
  end if
  if (beam > 0) then
     dphi  = thsc_beams     (beam) % dphi
  end if

  recordRay = .TRUE.

  if (thsc_detectedRayCount == thsc_maxRayCount) then
     if (thsc_numMaxRayWarnings .LE. 0) then
        print*,'[thsc_recordRayOnDetector] Number of rays > thsc_maxRayCount, will stop recording! @',thsc_meshMe
     end if
     thsc_numMaxRayWarnings = thsc_numMaxRayWarnings + 1
     recordRay = .FALSE.
  end if


  if (recordRay) then

      thsc_detectedRayCount = thsc_detectedRayCount + 1

      tele = solnVec(TELE_VAR)
      tion = solnVec(TION_VAR)
      call Eos_getAbarZbar(solnVec,Ye=ye)
      nele = ye*solnVec(DENS_VAR) * thsc_avogadro
      numElems = MS_MAXELEMS

      thsc_detectedRays (DETECTOR_DETC, thsc_detectedRayCount) = real (detector)
      thsc_detectedRays (DETECTOR_BEAM, thsc_detectedRayCount) = real (beam)
      thsc_detectedRays (DETECTOR_TELE , thsc_detectedRayCount) = tele
      thsc_detectedRays (DETECTOR_TION , thsc_detectedRayCount) = tion
      thsc_detectedRays (DETECTOR_NELE , thsc_detectedRayCount) = nele
      thsc_detectedRays (DETECTOR_VPAR , thsc_detectedRayCount) = vpar
      thsc_detectedRays (DETECTOR_VPERP, thsc_detectedRayCount) = vperp
      thsc_detectedRays (DETECTOR_UD   , thsc_detectedRayCount) = ud
      thsc_detectedRays (DETECTOR_SA   , thsc_detectedRayCount) = sa
      thsc_detectedRays (DETECTOR_POWER, thsc_detectedRayCount) = power
      thsc_detectedRays (DETECTOR_GAMMA, thsc_detectedRayCount) = gamma
      thsc_detectedRays (DETECTOR_NATOM, thsc_detectedRayCount) = numElems
      if (thsc_detectedRayDiagnostics) then
         thsc_detectedRays (DETECTOR_CELLX, thsc_detectedRayCount) = scatterCoords(IAXIS)
         thsc_detectedRays (DETECTOR_CELLY, thsc_detectedRayCount) = scatterCoords(JAXIS)
         thsc_detectedRays (DETECTOR_CELLZ, thsc_detectedRayCount) = scatterCoords(KAXIS)
         thsc_detectedRays (DETECTOR_LENSX, thsc_detectedRayCount) = xl
         thsc_detectedRays (DETECTOR_LENSY, thsc_detectedRayCount) = yl
         thsc_detectedRays (DETECTOR_LENSZ, thsc_detectedRayCount) = zl
         thsc_detectedRays (DETECTOR_ATTEN, thsc_detectedRayCount) = -1.0
         thsc_detectedRays (DETECTOR_DPHI , thsc_detectedRayCount) = dphi
         thsc_detectedRays (DETECTOR_DPHIOUT,thsc_detectedRayCount) = 0.0
         thsc_detectedRays (DETECTOR_FARRO1,thsc_detectedRayCount) = 0.0
         thsc_detectedRays (DETECTOR_FARRO2,thsc_detectedRayCount) = 0.0
         thsc_detectedRays (DETECTOR_ATTEN2,thsc_detectedRayCount) = -1.0
         thsc_detectedRays (DETECTOR_CELLV, thsc_detectedRayCount) = dv
      end if

      call PlasmaState_getComposition(thsc_detectedRays(compOffs+1::3,thsc_detectedRayCount), &
                                      thsc_detectedRays(compOffs+2::3,thsc_detectedRayCount), &
                                      thsc_detectedRays(compOffs+3::3,thsc_detectedRayCount), &
                                      nFrac, &
                                      solnVec)

!!$      thsc_detectedRays (DETECTOR_DPHI , thsc_detectedRayCount) = 0.25*PI

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_recordRayOnDetector
