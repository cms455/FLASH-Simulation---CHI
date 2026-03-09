!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_slopeLimiters
!!
!! NAME
!!
!!  thsc_slopeLimiters
!!
!! SYNOPSIS
!!
!!  use thsc_slopeLimiters
!!
!! ARGUMENTS
!!
!! DESCRIPTION
!!
!!  This module stores limiter functions that are specific to the Thomson scattering routines.
!!
!!***


Module thsc_slopeLimiters

implicit none

contains

  function thsc_checkMedian (a,b,c)
    implicit none
    real :: a,b,c,thsc_checkMedian
    thsc_checkMedian = a + thsc_minmod (b-a,c-a)
  end function thsc_checkMedian


  function thsc_vanLeer (a,b)
    implicit none
    real :: a,b,thsc_vanLeer
    if (a*b <=0.) then
        thsc_vanLeer = 0.
    else
        thsc_vanLeer = 2.*a*b/(a+b)
    endif
  end function thsc_vanLeer


  function thsc_mc (a,b)
    implicit none
    real :: a,b,thsc_mc
    thsc_mc = (sign(1.,a)+sign(1.,b))*min(.5*abs(a),.25*abs(a+b),.5*abs(b))
  end function thsc_mc


  function thsc_minmod (a,b)
    implicit none
    real :: a,b,thsc_minmod
    thsc_minmod = .5 * (sign(1.,a) + sign(1.,b))*min(abs(a),abs(b))
  end function thsc_minmod


  function thsc_signum (x)
    implicit none
    real :: x,thsc_signum
    thsc_signum = sign(.5,x)-sign(.5,-x)
  end function thsc_signum


  function thsc_firstDeriv (Umm,Um,U0,Up,Upp,order,upwindDir)
    implicit none
    real :: Umm,Um,U0,Up,Upp
    integer :: order,upwindDir
    real :: thsc_firstDeriv

    if ( upwindDir > 0) then
       select case(order)
       case(1)
          thsc_firstDeriv = U0-Um
       case(2)
          thsc_firstDeriv = 0.5*(3.*U0-4.*Um+Umm)
       case(3)
          thsc_firstDeriv = (2.*Up+3.*U0-6.*Um+Umm)/6.
       end select
    elseif (upwindDir < 0) then
       select case(order)
       case(1)
          thsc_firstDeriv = Up-U0
       case(2)
          thsc_firstDeriv = 0.5*(-Upp+4.*Up-3.*U0)
       case(3)
          thsc_firstDeriv = (-Upp+6.*Up-3.*U0-2.*Um)/6.
       end select

    endif
  end function thsc_firstDeriv

End Module thsc_slopeLimiters
