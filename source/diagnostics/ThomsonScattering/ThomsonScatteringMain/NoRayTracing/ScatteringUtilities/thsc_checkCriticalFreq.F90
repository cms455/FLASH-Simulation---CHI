!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_checkCriticalFreq
!!
!! NAME
!!
!!  thsc_checkCriticalFreq
!!
!! SYNOPSIS
!!
!!  call thsc_checkCriticalFreq(real (in)    :: nele,
!!                              real (in)    :: omgL,
!!                              logical(OUT) :: forbidden)
!!  call thsc_checkCriticalFreqFullState(real (in)    :: solnVec(:),
!!                                       real (in)    :: omgL,
!!                                       logical(OUT) :: forbidden)
!!
!! DESCRIPTION
!!
!!  Check whether an electron number density is below the critical density
!!  for light of a given frequency.
!!
!! ARGUMENTS
!!
!!   nele : electron number density
!!
!!   solnVec : solution state
!!
!!   omgL : angular frequency of the laser
!!
!!   forbidden : on return, set to .FALSE. if the laser frequency is above
!!               the plasma frequency given by density nele and thus the laser
!!               beam is allow to propagate; .FALSE. otherwise.
!!
!! NOTES
!!
!!  There are two versions here, distinguished by type and rank of the first
!!  two dummy arguments.
!!
!!***


subroutine thsc_checkCriticalFreq(nele, omgL, forbidden)
  use ThomsonScattering_data, ONLY : thsc_ThomsonConstants
  implicit none
  real   , intent(in)  :: nele
  real   , intent(in)  :: omgL
  logical, intent(OUT) :: forbidden

  real    :: omgpe, omgDiff

  omgpe = thsc_ThomsonConstants * sqrt (nele)                         ! plasma frequency in rad/s

  omgDiff = omgL - omgpe
  forbidden = (omgDiff .LE. 0.0)
end subroutine thsc_checkCriticalFreq

#include "Flash.h"

subroutine thsc_checkCriticalFreqFullState(solnVec, omgL, forbidden)
  use Eos_interface,          ONLY : Eos_getAbarZbar
  use ThomsonScattering_data, ONLY : thsc_ThomsonConstants, thsc_avogadro
  implicit none
  real   , intent(in)  :: solnVec(:)
  real   , intent(in)  :: omgL
  logical, intent(OUT) :: forbidden

  real    :: ye, nele
  real    :: omgpe, omgDiff

  call Eos_getAbarZbar(solnVec,Ye=ye)
  nele = ye*solnVec(DENS_VAR) * thsc_avogadro
  omgpe = thsc_ThomsonConstants * sqrt (nele)                         ! plasma frequency in rad/s

  omgDiff = omgL - omgpe
  forbidden = (omgDiff .LE. 0.0)
end subroutine thsc_checkCriticalFreqFullState

! Here is a third variant, which takes detector as 2nd argument - currently unused.
subroutine thsc_checkCriticalFreqFullStateDet(solnVec, detector, forbidden)
  use Eos_interface,          ONLY : Eos_getAbarZbar
  use ThomsonScattering_data, ONLY : thsc_ThomsonConstants, thsc_avogadro, &
                                     thsc_detectors
  implicit none
  real   , intent(in)  :: solnVec(:)
  integer, intent(in)  :: detector
  logical, intent(OUT) :: forbidden

  real    :: ye, nele
  real    :: omgL, omgpe, omgDiff

  omgL = thsc_detectors(detector) % omgL

  call Eos_getAbarZbar(solnVec,Ye=ye)
  nele = ye*solnVec(DENS_VAR) * thsc_avogadro
  omgpe = thsc_ThomsonConstants * sqrt (nele)                         ! plasma frequency in rad/s

  omgDiff = omgL - omgpe
  forbidden = (omgDiff .LE. 0.0)
end subroutine thsc_checkCriticalFreqFullStateDet

