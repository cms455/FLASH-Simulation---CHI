!!****if* source/physics/RadTrans/RadTrans_mgdUFromT
!!
!!  NAME 
!!
!!  RadTrans_mgdUFromT
!!
!!  SYNOPSIS
!!
!!  call RadTrans_mgdUFromT( real(IN)    :: trad,
!!                           real(INOUT)   :: urad(:))
!!
!!  DESCRIPTION 
!!
!!  This routine uses a radiation temperature to get the group
!!  radiation energy densities for all of the groups owned by this
!!  process. It also gets the total radiation energy density.
!!
!!  This routine was created to make it easy to initialize the group
!!  energies from a temperature for a Dirichlet BC in Simulation_init.
!!
!!  ARGUMENTS
!!
!!    trad       : The radiation temperature (K)
!!    urad       : Radiation energy densities for each group (erg/cc)
!!***
subroutine RadTrans_mgdUFromT(trad, urad)
  implicit none

#include "constants.h"
#include "Flash.h"

  ! Arguments:
  real,    intent(in) :: trad
  real, dimension(:), intent(inout) :: urad

  !! Stub
  return 

end subroutine RadTrans_mgdUFromT
