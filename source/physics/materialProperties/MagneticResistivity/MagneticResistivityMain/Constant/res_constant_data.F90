!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/res_constant_data
!!
!! NAME
!!  res_constant_data
!!
!! SYNOPSIS
!!  res_constant_data()
!!
!! DESCRIPTION
!!  A placeholder for the magnetic resistivity data
!!
!! ARGUMENTS
!!  No arguments
!!
!!***

module res_constant_data

  implicit none

  real,         save :: res_Resistivity
  real,         save :: res_constantParallel
  real,         save :: res_constantPerpendicular
  real,         save :: res_constantCross

  real,         save :: res_const_c
  
end module res_constant_data
