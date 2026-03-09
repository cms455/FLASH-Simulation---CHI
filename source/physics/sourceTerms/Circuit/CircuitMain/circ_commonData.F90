!!****if* source/physics/sourceTerms/Circuit/CircuitMain/circ_commonData
!!
!! NAME
!!
!!  circ_commonData
!!
!! SYNOPSIS
!!
!!  use circ_commonData
!!
!! DESCRIPTION
!!
!!  Private local data that is common to all Circuit implementations
!!
!!
!!***

Module circ_commonData

  implicit none

  logical, save::  circ_useCircuit
  
  integer, save::  circ_meshMe
  integer, save::  circ_globalComm

  !! The current that other units may want to know
  real, save :: circ_IloadOld
  real, save :: circ_IloadNew
  real, save :: circ_Vload

  logical, save :: circ_restart
  logical, save :: circ_useFluxVtMethod


  !used for calculating the load voltage from the MHD domain
  real, save :: circ_cylLength
  real, save :: circ_fluxOld
  real, save :: circ_emagOld

  integer, save :: circ_geometry


end Module circ_commonData
