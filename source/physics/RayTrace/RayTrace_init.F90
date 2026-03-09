!!****f* source/physics/RayTrace/RayTrace_init
!!
!! NAME
!!
!!  RayTrace_init
!!
!! SYNOPSIS
!!
!!  call RayTrace_init ()
!!
!! DESCRIPTION
!!
!!  Perform various initializations for the RayTrace unit.
!!
!!  The RayTrace unit may be used in the future to provide
!!  methods for ray tracing for use by other units, in
!!  particular physics and diagnostics units.
!!
!!  Currently only a stub implementation exists.
!!  Currently, methods for ray tracing are implemented
!!  separately by each unit that uses them.
!!
!! ARGUMENTS
!!
!!  none
!!
!! SEE ALSO
!!
!!  EnergyDeposition_init
!!  ProtonImaging_init
!!  ProtonEmission_init
!!  ThomsonScattering_init
!!  XrayImaging_init
!!***
subroutine RayTrace_init ()

  implicit none

  return
end subroutine RayTrace_init
