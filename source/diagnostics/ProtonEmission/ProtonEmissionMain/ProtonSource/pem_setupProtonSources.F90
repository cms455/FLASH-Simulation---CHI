!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonSource/pem_setupProtonSources
!!
!! NAME
!!
!!  pem_setupProtonSources
!!
!! SYNOPSIS
!!
!!  call pem_setupProtonSources ()
!!
!! DESCRIPTION
!!
!!  Sets up the data needed for proton emission boxes and reactions.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  none
!!
!!***

subroutine pem_setupProtonSources ()

  use Driver_interface,     ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_emissionBuckets,         &
                                   pem_globalNumProcs,          &
                                   pem_protonReactionSpeed,     &
                                   pem_totalCountProtonsEmitted

  use pem_interface,        ONLY : pem_protonSpeed,        &
                                   pem_setupEmissionBoxes

  implicit none

#include "ProtonEmission.h"
#include "Flash.h"
#include "constants.h"
!
!
!     ...Calculate the emitted proton reaction speeds for each reaction once
!        and store the number.
!
!
  pem_protonReactionSpeed (EMPROTON_REACTION_DDPT)     = pem_protonSpeed (3.02)   ! proton energy = 3.02 MeV
  pem_protonReactionSpeed (EMPROTON_REACTION_HE3DPHE4) = pem_protonSpeed (14.7)   ! proton energy = 14.7 MeV
!
!
!     ...Set up the emission boxes here, since these are fixed during the entire
!        application.
!
!
  call pem_setupEmissionBoxes ()
!
!
!     ...Contrary to the emission boxes, the emission buckets will vary between different
!        timesteps, depending on how many protons are emitted from the domain at that point.
!        Setting up of the emission buckets will happen for each timestep separately.
!        Here we just allocate the emission buckets array.
!
!
  allocate (pem_emissionBuckets (0:pem_globalNumProcs-1))
!
!
!     ...Initialize the total cummulative emission proton count.
!
!
  pem_totalCountProtonsEmitted = 0
!
!
!     ...Ready!
!
!
  return
end subroutine pem_setupProtonSources
