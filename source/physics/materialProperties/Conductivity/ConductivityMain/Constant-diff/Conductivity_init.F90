!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/Constant-diff/Conductivity_init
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

subroutine Conductivity_init()

  use Conductivity_data, ONLY : cond_diffConstant, &
         cond_diffConstantParallel, cond_diffConstantPerpendicular, cond_diffConstantCross
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none


  ! Everybody should know this
  call cond_commonInit()

  
  call RuntimeParameters_get("diff_constant", cond_diffConstant)

  call RuntimeParameters_get("diff_constantParallel", cond_diffConstantParallel)
  call RuntimeParameters_get("diff_constantPerpendicular", cond_diffConstantPerpendicular)
  call RuntimeParameters_get("diff_constantCross", cond_diffConstantCross)

end subroutine Conductivity_init
