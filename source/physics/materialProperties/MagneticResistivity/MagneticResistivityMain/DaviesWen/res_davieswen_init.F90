!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/DaviesWen/res_davieswen_init
!!
!! NAME
!!
!!  res_davieswen_init
!!
!! SYNOPSIS
!!
!!  res_davieswen_init()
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
subroutine res_davieswen_init

  use MagneticResistivity_data, ONLY: res_dw_mele, res_dw_qele, res_dw_navo,  res_dw_speedlt, res_meshMe
  use MagneticResistivity_data, ONLY: res_unit, res_maxRes
  use MagneticResistivity_data, ONLY: res_dw_addAnomRes, res_dw_anomCoef,  &
       res_vacSpec, res_vacSpecVar, &
       res_vacDens, res_vacRes, res_vacFrac
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Simulation_interface, ONLY : Simulation_mapIntToStr, Simulation_mapStrToInt

  implicit none

#include "Flash.h"
#include "constants.h"

  ! Set physical constants:
  call PhysicalConstants_get("electron mass",res_dw_mele)
  call PhysicalConstants_get("electron charge",res_dw_qele)
  call PhysicalConstants_get("speed of light",res_dw_speedlt)
  call PhysicalConstants_get("Avogadro", res_dw_navo)

  call RuntimeParameters_get("res_addAnomRes", res_dw_addAnomRes)
  call RuntimeParameters_get("res_anomCoef", res_dw_anomCoef)
end subroutine res_davieswen_init

