!!****if* source/Grid/GridSolvers/HYPRE/gr_hypreSlopeLimiters
!!
!! NAME
!!
!!  gr_hypreSlopeLimiters
!!
!!
!! SYNOPSIS
!!
!!  USE gr_hypreSlopeLimiters
!!
!!
!! ARGUMENTS
!!
!!
!! DESCRIPTION
!!
!!  This module contains limiter functions that are used by
!!  anisotropic thermal diffusion.
!!
!!***


Module gr_hypreSlopeLimiters

  implicit none

contains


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


End Module gr_hypreSlopeLimiters
