!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_statisticalSetSeed
!!
!! NAME
!!
!!  pem_statisticalSetSeed
!!
!! SYNOPSIS
!!
!!  call pem_statisticalSetSeed (integer, intent (in) :: seed)
!!
!! DESCRIPTION
!!
!!  Initializes the random number generator with the supplied seed. After calling this
!!  routine, the random number generator is ready for use.
!!
!! ARGUMENTS
!!
!!  seed : the seed value for the random number generator
!!
!!***

subroutine pem_statisticalSetSeed (seed)

  use ProtonEmission_data, ONLY : pem_randomNumberSeedArray
  use ut_randomInterface,  ONLY : ut_randomSeed

  implicit none

  integer, intent (in) :: seed
!
!
!     ...Set the seed for the random number generator.
!
!
  pem_randomNumberSeedArray (:) = seed                       ! set the seed array
  call ut_randomSeed   (ut_put = pem_randomNumberSeedArray)  ! commit seed array to random number generator
!
!
!     ...Ready!
!
!
  return
end subroutine pem_statisticalSetSeed
