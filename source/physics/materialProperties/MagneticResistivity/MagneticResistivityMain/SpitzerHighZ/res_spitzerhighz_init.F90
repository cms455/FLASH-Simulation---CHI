!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/SpitzerHighZ/res_spitzerhighz_init.F90
!!
!! NAME
!!
!!  res_spitzerhighz_init.F90
!!
!! SYNOPSIS
!!
!!  res_spitzerhighz_init.F90()
!!
!! DESCRIPTION
!!
!!
!! ARGUMENTS
!!
!!
!!
!!
!!***
subroutine res_spitzerhighz_init

  use MagneticResistivity_data, ONLY : res_shz_navo, res_onlySHZ
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  
  implicit none

#include "Flash.h"
#include "constants.h"

  ! Set physical constants:
  call PhysicalConstants_get("Avogadro", res_shz_navo)

#ifdef RES_MULTITYPE
  res_onlySHZ = .false.
#else
  res_onlySHZ = .true.
#endif

end subroutine res_spitzerhighz_init

