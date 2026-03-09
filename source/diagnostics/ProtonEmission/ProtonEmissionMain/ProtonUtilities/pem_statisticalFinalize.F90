!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_statisticalFinalize
!!
!! NAME
!!
!!  pem_statisticalFinalize
!!
!! SYNOPSIS
!!
!!  call pem_statisticalFinalize ()
!!
!! DESCRIPTION
!!
!!  Finalizes the statistical environment that was used by the proton emission code. It currently
!!  consists in deallocation of the seed array that was needed for the random number generator.
!!
!! ARGUMENTS
!!
!!  none
!!
!!***

subroutine pem_statisticalFinalize ()

  use ProtonEmission_data, ONLY : pem_randomNumberSeedArray

  implicit none
!
!
!     ...Deallocate the seed array.
!
!
  if (allocated (pem_randomNumberSeedArray)) deallocate (pem_randomNumberSeedArray)
!
!
!     ...Ready!
!
!
  return
end subroutine pem_statisticalFinalize
