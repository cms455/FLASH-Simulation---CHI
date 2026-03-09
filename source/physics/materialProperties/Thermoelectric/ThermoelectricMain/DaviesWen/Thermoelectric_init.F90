!!****if* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/DaviesWen/Thermoelectric_init
!!
!! NAME
!!  Thermoelectric_init
!!
!!
!! SYNOPSIS
!!  call Thermoelectric_init()
!!
!!
!! ARUGMENTS
!!
!!  none
!!
!!***

subroutine Thermoelectric_init()

  implicit none

  call thel_commonInit()

  return
end subroutine Thermoelectric_init
