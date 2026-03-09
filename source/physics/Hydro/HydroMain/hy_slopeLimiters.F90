!!****if* source/physics/Hydro/HydroMain/hy_slopeLimiters
!!
!! NAME
!!
!!  hy_slopeLimiters
!!
!!
!! SYNOPSIS
!!
!!  USE hy_slopeLimiters
!!
!!
!! ARGUMENTS
!!
!!
!! DESCRIPTION
!!
!!  This module contains limiter functions that are used
!!  within both split and unsplit Hydro/MHD solvers.
!!
!!***


Module hy_slopeLimiters

  implicit none

contains


  ELEMENTAL function checkMedian(a,b,c)
    implicit none
    real :: checkMedian
    real,intent(IN) :: a,b,c
    CheckMedian = a+minmod(b-a,c-a)
  end function checkMedian


  PURE function vanLeer(a,b)
    implicit none
    real :: vanLeer
    real,intent(IN) :: a,b
    if (a*b <=0.) then
       vanLeer=0.
    else
       vanLeer=2.*a*b/(a+b)
    endif
  end function vanLeer


  PURE function vanLeer15(a,b)
    implicit none
    real :: vanLeer15
    real,intent(IN) :: a,b
    vanLeer15 = (sign(.25,a)+sign(.25,b))*min(3.*abs(a),abs(a+b),3.*abs(b))
  end function vanLeer15


  ELEMENTAL function mc(a,b)
    implicit none
    real :: mc
    real,intent(IN) :: a,b
    mc = (sign(1.,a)+sign(1.,b))*min(abs(a),.25*abs(a+b),abs(b))
  end function mc


  ELEMENTAL function minmod(a,b)
    implicit none
    real :: minmod
    real,intent(IN) :: a,b
    minmod=.5 * (sign(1.,a) + sign(1.,b))*min(abs(a),abs(b))
  end function minmod


  ELEMENTAL function signum(x)
    implicit none
    real :: signum
    real,intent(IN) :: x
    if (x == 0.) then
       signum = 0.
    else
       signum=sign(.5,x)-sign(.5,-x)
    endif
  end function signum


  ELEMENTAL function firstDeriv(Umm,Um,U0,Up,Upp,order,upwindDir)
    implicit none
    real :: firstDeriv
    real,intent(IN) :: Umm,Um,U0,Up,Upp
    integer,intent(IN) :: order,upwindDir

    if ( upwindDir > 0.) then
       select case(order)
       case(1)
          firstDeriv = U0-Um
       case(2)
          firstDeriv = 0.5*(3.*U0-4.*Um+Umm)
       case(3)
          firstDeriv = (2.*Up+3.*U0-6.*Um+Umm)/6.
       end select
    elseif (upwindDir < 0.) then
       select case(order)
       case(1)
          firstDeriv = Up-U0
       case(2)
          firstDeriv = 0.5*(-Upp+4.*Up-3.*U0)
       case(3)
          firstDeriv = (-Upp+6.*Up-3.*U0-2.*Um)/6.
       end select

    endif
  end function firstDeriv


  ELEMENTAL function get_upwind(vel,left,right)
    implicit none
    real :: get_upwind
    real,intent(IN) :: vel,left,right
    real :: velP,velN

    velP = 0.5*(1.+signum(vel))
    velN = 0.5*(1.-signum(vel))

    get_upwind = velP*left + velN*right

  end function get_upwind


End Module hy_slopeLimiters
