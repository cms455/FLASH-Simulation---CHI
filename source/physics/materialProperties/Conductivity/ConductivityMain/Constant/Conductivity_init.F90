!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/Constant/Conductivity_init
!!
!! NAME
!!
!!  Conductivity_init
!!
!! SYNOPSIS
!!
!!  call Conductivity_init()
!!                          
!!                         
!!
!! DESCRIPTION
!!
!! Initializes the data in Conductivity data to a constant value "diff_constant"
!! from RuntimeParameters
!!
!! ARGUMENTS
!!
!!  none
!!
!!
!!***

subroutine Conductivity_init

  use Conductivity_data, ONLY : cond_constantIsochoric, &
                                cond_constantParallel, cond_constantPerpendicular, cond_constantCross
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none


  ! Everybody should know this
  call cond_commonInit()

  call RuntimeParameters_get("cond_constantIsochoric", cond_constantIsochoric)

  call RuntimeParameters_get("cond_constantParallel", cond_constantParallel)
  call RuntimeParameters_get("cond_constantPerpendicular", cond_constantPerpendicular)
  call RuntimeParameters_get("cond_constantCross", cond_constantCross)

end subroutine Conductivity_init
