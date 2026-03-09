!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/Spitzer/Viscosity_init
!!
!! NAME
!!
!!  Viscosity_init
!!
!! SYNOPSIS
!!
!!  call Viscosity_init()
!!
!! DESCRIPTION
!!
!!
!! ARGUMENTS
!!
!!  none
!!
!!
!!***
subroutine Viscosity_init()

  use Viscosity_data, ONLY: &
        visc_useViscosity, &
        viscTempLow, viscTempHigh, viscSuppressFactor
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none


 call RuntimeParameters_get("useViscosity", visc_useViscosity)
 call RuntimeParameters_get("viscTempLow", viscTempLow)
 call RuntimeParameters_get("viscTempHigh", viscTempHigh)
 call RuntimeParameters_get("viscSuppressFactor", viscSuppressFactor)


  call visc_commonInit()

end subroutine Viscosity_init

