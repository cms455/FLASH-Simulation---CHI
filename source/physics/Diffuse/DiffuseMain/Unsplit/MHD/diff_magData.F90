!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/MHD/diff_magData
!!
!! NAME
!!
!!  diff_magData
!!
!! SYNOPSIS
!!  use diff_magData
!!
!! DESCRIPTION
!!
!!  Defines and stores local data for the MHD subunit of unit Diffuse.
!!  All the variables defined here should be initialized in diff_magInit() by calling
!!  RuntimeParameters_get subroutine or similar.
!!
!!  
!!***

#include "Flash.h"

Module diff_magData

    use Grid_parabolicProblem

    implicit none

    type(parabolicProblemParms) :: diff_mag, diff_magZ

    logical, save :: diff_magHarmonicAvg
    logical, save :: diff_useQOhmEdgeMethod
    logical, save :: diff_magUseAngularField=.false.
    logical, save :: diff_staggeredUpdate
    logical, save :: diff_magzOnly
    logical, save :: diff_splitMagZ
    
    integer, save :: diff_magzVar

    real, save :: diff_minJ

end module diff_magData
