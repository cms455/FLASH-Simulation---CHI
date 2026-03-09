!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_atomicOpacity
!!
!! NAME
!!
!!  xray_atomicOpacity
!!
!! SYNOPSIS
!!
!!  call xray_atomicOpacity (integer, intent (in)  :: Z, 
!!                           real,    intent (in)  :: eV,
!!                           real,    intent (out) :: opacity)
!!
!! DESCRIPTION
!!
!!  Calculates the opacity for a specific atom with atomic number Z and a specific X-ray energy
!!  accrording to the Biggs Lighthill publication (F.Biggs and R.Lighthill, Analytical Approximations
!!  for X-ray Cross Sections III, Sandia report SAND87-0700).
!!
!! ARGUMENTS
!!
!!  Z       : Atomic number
!!  eV      : X-ray energy in eV
!!  opacity : Opacity of element Z in cm^2/g
!!
!!***
subroutine xray_atomicOpacity (Z,eV,opacity)

  implicit none

  integer, intent (in)  :: Z
  real,    intent (in)  :: eV
  real,    intent (out) :: opacity

  opacity = 0.0

  return
end subroutine xray_atomicOpacity
