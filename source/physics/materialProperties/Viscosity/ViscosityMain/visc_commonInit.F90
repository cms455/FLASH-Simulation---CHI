!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/visc_commonInit
!!
!! NAME
!!
!!  visc_commonInit
!!
!! SYNOPSIS
!!
!!  call visc_commonInit()
!!
!! DESCRIPTION
!!
!!  Initialize shared data that can be used by all Viscosity implementations
!!
!! ARGUMENTS
!!
!!  none
!!
!!
!!***
subroutine visc_commonInit
  use visc_commonData, ONLY: visc_useViscosity, visc_meshMe, &
       visc_mele, visc_boltz, visc_hbar, visc_qele, &
       visc_navo, visc_c, visc_mpro
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Driver_interface, ONLY : Driver_getMype

  implicit none

#include "constants.h"

  call RuntimeParameters_get("useViscosity", visc_useViscosity)

  ! Everybody should know this
  call Driver_getMype(MESH_COMM,visc_meshMe)

  ! Set physical constants:
  call PhysicalConstants_get("electron mass",visc_mele)
  call PhysicalConstants_get("Boltzmann",visc_boltz)
  call PhysicalConstants_get("Planck",visc_hbar)
  call PhysicalConstants_get("electron charge",visc_qele)
  call PhysicalConstants_get("Avogadro", visc_navo)
  call PhysicalConstants_get("speed of light",visc_c)
  call PhysicalConstants_get("proton mass", visc_mpro)

 ! visc_hbar = visc_hbar/(2.0*PI)
end subroutine visc_commonInit
