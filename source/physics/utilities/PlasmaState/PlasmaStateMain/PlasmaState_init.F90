!!****if* source/physics/utilities/PlasmaState/PlasmaStateMain/PlasmaState_init
!!
!! NAME
!!  
!!  PlasmaState_init
!!
!! SYNOPSIS
!! 
!!  call PlasmaState_init ()
!!
!! DESCRIPTION
!!
!!  Perform various initializations for the PlasmaState unit.
!!
!! ARGUMENTS
!!
!!  none
!!
!!***

#include "constants.h"

subroutine PlasmaState_init ()

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use PhysicalConstants_interface, ONLY : PhysicalConstants_get
  use Driver_interface,            ONLY : Driver_abortFlash, &
                                          Driver_getMype
  use pls_interface,                ONLY : pls_initComposition

  use PlasmaState_data, ONLY: pls_usePlasmaState, &
                              pls_globalMe, pls_meshMe, &
                              pls_mele, pls_boltz, pls_hbar, pls_qele, &
                              pls_useLogLambdaFloor, pls_logLambdaFloor

  implicit none
    
  call Driver_getMype(MESH_COMM,  pls_meshMe)
  call Driver_getMype(GLOBAL_COMM,pls_globalMe)

  ! Set physical constants:
  call PhysicalConstants_get("electron mass",pls_mele)
  call PhysicalConstants_get("Boltzmann",pls_boltz)
  call PhysicalConstants_get("electron charge",pls_qele)
  call PhysicalConstants_get("Planck",pls_hbar)
  pls_hbar = pls_hbar/(2.0*PI)


  !! Check usePlasmaState; the user may want to set this to false if
  !! they are not doing a Multispecies run but still need the logLambda
  !! subroutine, which is used by other units.
  call RuntimeParameters_get ("usePlasmaState",   pls_usePlasmaState)

  call RuntimeParameters_get ("useLogLambdaFloor",   pls_useLogLambdaFloor)
  call RuntimeParameters_get ("logLambdaFloor",   pls_logLambdaFloor)

  if (.not.pls_usePlasmaState) then
       return
  end if

  !! Now initialize composition
  call pls_initComposition()

  return
end subroutine PlasmaState_init
