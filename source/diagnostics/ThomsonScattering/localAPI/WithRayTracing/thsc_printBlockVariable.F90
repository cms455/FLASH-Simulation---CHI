!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_printBlockVariable
!!
!! NAME
!!
!!  thsc_printBlockVariable
!!
!! SYNOPSIS
!!
!!  call thsc_printBlockVariable (integer, intent (in) :: blockID,
!!                                integer, intent (in) :: variable,
!!                                integer, intent (in) :: fileUnit)
!!
!! DESCRIPTION
!!
!!  Prints a certain cell variable content of a block on the current processor to the file
!!  associated with the unit number 'fileUnit'. To help locating the block, its bounding
!!  Box is also printed. The whole block is printed, including the guard cells.
!!
!! ARGUMENTS
!!
!!  blockID  : the block number ID on the current processor
!!  variable : the integer handle for the variable to be printed
!!  fileUnit : the unit number for the printout file
!!
!! NOTES
!!
!!  Only certain variables (those relevant for the Thomson scattering) can be printed
!!  right now. Any attempt to print a different variable will result in an informal
!!  message, but the calculation will continue. The variables that can be printed
!!  are:
!!
!!               1) mass density         (handle DENS_VAR)
!!               2) electron temperature (handle TELE_VAR)
!!               3) ion temperature      (handle TION_VAR)
!!               4) bulk velocity x      (handle VELX_VAR)
!!               5) bulk velocity y      (handle VELY_VAR)
!!               6) bulk velocity z      (handle VELZ_VAR)
!!
!!***

subroutine thsc_printBlockVariable (blockID, variable, fileUnit)

  implicit none

  integer, intent (in) :: blockID
  integer, intent (in) :: variable
  integer, intent (in) :: fileUnit

  return
end subroutine thsc_printBlockVariable
