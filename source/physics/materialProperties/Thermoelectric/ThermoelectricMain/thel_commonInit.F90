!!****if* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/thel_commonInit
!!
!! NAME
!!
!!  thel_commonInit
!!
!! SYNOPSIS
!!
!!  call thel_commonInit()
!!
!! DESCRIPTION
!!
!!  Initialize shared data that can be used by all Thermoelectric implementations
!!
!! ARGUMENTS
!!
!!  none
!!
!!
!!***
subroutine thel_commonInit
  use thel_commonData
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Driver_interface, ONLY : Driver_getMype

  implicit none

#include "constants.h"

  ! Everybody should know this
  call Driver_getMype(MESH_COMM,thel_meshMe)

  ! Set physical constants:
  call PhysicalConstants_get("electron mass",thel_mele)
  call PhysicalConstants_get("Boltzmann",thel_boltz)
  call PhysicalConstants_get("electron charge",thel_qele)
  call PhysicalConstants_get("speed of light",thel_c)
  call PhysicalConstants_get("Avogadro", thel_navo)

end subroutine thel_commonInit
