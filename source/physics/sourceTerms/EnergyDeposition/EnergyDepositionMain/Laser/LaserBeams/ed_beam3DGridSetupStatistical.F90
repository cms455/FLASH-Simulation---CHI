!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserBeams/ed_beam3DGridSetupStatistical
!!
!! NAME
!!
!!  ed_beam3DGridSetupStatistical
!!
!! SYNOPSIS
!!
!!  call ed_beam3DGridSetupStatistical (logical (in)    :: seedInitialize,
!!                                      logical (in)    :: seedIncrement,
!!                                      integer (in)    :: beamNo,
!!                                      integer (inout) :: seedMaximum,
!!                                      integer (inout) :: seedStepping,
!!                                      integer (inout) :: seed)
!!
!! DESCRIPTION
!!
!!  Sets up information needed for establishing a statistical cross sectional grid for a particular
!!  ellipsoidal 3D beam. Currently this consists only in setting the a seed value for a random
!!  uniform number generator supplied by Fortran 90 and the values for the maximum seed and the
!!  seed stepping number.
!!
!! ARGUMENTS
!!
!!  seedInitialize : indicates, whether the initial seed values need to be set
!!  seedIncrement  : indicates, whether the seed needs to be incremented
!!  beamNo         : beam number; may be used to ensure that different beams are
!!                   initialized with different seeds.
!!  seedMaximum    : the maximum seed value allowed
!!  seedStepping   : the seed stepping value
!!  seed           : the seed value
!!
!! NOTES
!!
!!  Only one seed value is needed to generate a definite (reproducible) sequence of random
!!  numbers using the canned f90 random number generator.
!!
!!***

subroutine ed_beam3DGridSetupStatistical (seedInitialize,               &
                                          seedIncrement,                &
                                          beamNo,                       &
                                                          seedMaximum,  &
                                                          seedStepping, &
                                                          seed          )

  use EnergyDeposition_data,  ONLY : ed_largestPositiveInteger, &
                                     ed_numberOfBeams

  implicit none

  logical, intent (in)    :: seedInitialize
  logical, intent (in)    :: seedIncrement
  integer, intent (in)    :: beamNo
  integer, intent (inout) :: seedMaximum
  integer, intent (inout) :: seedStepping
  integer, intent (inout) :: seed
!
!
!     ...If requested, set the initial seed, the seed stepping value and the maximum
!        seed value.
!
!
  if (seedInitialize) then
      seed         = beamNo - 1
      seedStepping = ed_numberOfBeams
      seedMaximum  = ed_largestPositiveInteger
  end if
!
!
!     ...If requested, increment the seed by the provided stepping value. If the incremented
!        seed value exceeds the maximum seed value, reset the seed to zero.
!
!
  if (seedIncrement) then
      if (seed > seedMaximum - seedStepping) then
          seed = beamNo
      else
          seed = seed + seedStepping
      end if
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine ed_beam3DGridSetupStatistical
