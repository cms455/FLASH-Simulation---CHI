!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/res_constant_init
!!
!! NAME
!!  res_constant_init
!!
!! SYNOPSIS
!!  res_constant_init()
!!
!! DESCRIPTION
!!  Initialize constant magnetic resistivity.
!!
!! ARGUMENTS
!!
!!***

subroutine res_constant_init()

  use MagneticResistivity_data
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  
  implicit none

#include "constants.h"

  call RuntimeParameters_get("resistivity", res_Resistivity)
  call RuntimeParameters_get("res_constantParallel", res_constantParallel)
  call RuntimeParameters_get("res_constantPerpendicular", res_constantPerpendicular)
  call RuntimeParameters_get("res_constantCross", res_constantCross)

  call PhysicalConstants_get("speed of light", res_const_c)
  
  return
end subroutine res_constant_init
