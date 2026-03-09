!!****if* source/numericalTools/RungeKutta/RungeKuttaMain/Implicit/rk_orderRKmethod
!!
!! NAME
!!
!!  rk_orderRKmethod
!!
!! SYNOPSIS
!!
!!  rk_orderRKmethod (character (len=*), intent (in) :: method)
!!
!! DESCRIPTION
!!
!!  This integer function returns the order of the specified implicit Runge Kutta method.
!!
!! ARGUMENTS
!!
!!  method : the Runge Kutta method
!!
!! NOTES
!!
!!***

integer function rk_orderRKmethod (method)

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

  character (len=*), intent (in) :: method
!
!
!   ...Retrieve the order.
!
!
  select case (method)

  case ('GaussLeg34'); rk_orderRKmethod = 3
  case ('GaussLeg56'); rk_orderRKmethod = 5

  case default
        call Driver_abortFlash ('[rk_orderRKmethod] ERROR: unknown implicit RK method')
  end select
!
!
!   ...Ready! 
!
!
  return
end function rk_orderRKmethod
