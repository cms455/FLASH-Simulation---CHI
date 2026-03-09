!!****if* source/physics/materialProperties/Opacity/OpacityMain/Zeldovich/Opacity_init
!!
!! NAME
!!
!!  Opacity_init
!!
!!
!! SYNOPSIS
!!
!!  call Opacity_init()
!!
!! DESCRIPTION
!!
!! Initialiazed data for the Zeldovich opacity model using run time
!! parameters.
!!
!! ARGUMENTS
!!
!!  none
!!
!! PARAMETERS
!!
!!  useOpacity
!!
!!***
subroutine Opacity_init()
  use Opacity_data, ONLY : op_useOpacity
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  implicit none

  call RuntimeParameters_get ("useOpacity",   op_useOpacity)

end subroutine Opacity_init
