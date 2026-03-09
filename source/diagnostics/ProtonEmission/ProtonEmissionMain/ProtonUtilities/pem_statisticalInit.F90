!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_statisticalInit
!!
!! NAME
!!
!!  pem_statisticalInit
!!
!! SYNOPSIS
!!
!!  call pem_statisticalInit ()
!!
!! DESCRIPTION
!!
!!  Initializes the statistical environment to be used by the proton emission code. It currently
!!  consists in allocation of the seed array needed for the random number generator.
!!
!! ARGUMENTS
!!
!!  none
!!
!!***

subroutine pem_statisticalInit ()

  use ProtonEmission_data, ONLY : pem_randomNumberSeedArray

  use ut_randomInterface,  ONLY : ut_randomSeed

  implicit none

  integer :: seedArraySize
!
!
!     ...Allocate the needed seed array.
!
!
  call ut_randomSeed         (ut_size = seedArraySize)      ! get compiler dependent seed array size
  allocate (pem_randomNumberSeedArray (1:seedArraySize))    ! allocate properly sized seed array
!
!
!     ...Ready!
!
!
  return
end subroutine pem_statisticalInit
