!!****if* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/Constant/Thermoelectric_init
!!
!! NAME
!!  Thermoelectric_init
!!
!! SYNOPSIS
!!  call Thermoelectric_init()
!!
!! DESCRIPTION
!!  Initialize constant thermoelectric components.
!!
!! ARGUMENTS
!!
!!  none
!!
!!***

subroutine Thermoelectric_init()

  use Thermoelectric_data
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

  

  ! Everybody should know these
  
  call RuntimeParameters_get("thel_constantParallel", thel_constantParallel)
  call RuntimeParameters_get("thel_constantPerpendicular", thel_constantPerpendicular)
  call RuntimeParameters_get("thel_constantCross", thel_constantCross)
  call RuntimeParameters_get("thel_constantNew", thel_constantNew)

  return
end subroutine Thermoelectric_init
