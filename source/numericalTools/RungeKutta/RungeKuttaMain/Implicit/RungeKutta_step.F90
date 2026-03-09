!!****if* source/numericalTools/RungeKutta/RungeKuttaMain/Implicit/RungeKutta_step
!!
!! NAME
!!
!!  RungeKutta_step
!!
!! SYNOPSIS
!!
!!  call RungeKutta_step (character (len=*), intent (in)  :: method,
!!                        function,          intent (in)  :: f,
!!                        real,              intent (in)  :: x,
!!                        real,              intent (in)  :: y     (:),
!!                        real,              intent (in)  :: eFrac,
!!                        real,              intent (in)  :: eBase (:),
!!                        real,              intent (in)  :: htry,
!!                        real,              intent (out) :: hused,
!!                        real,              intent (out) :: hnext,
!!                        real,              intent (out) :: yout  (:),
!!                        real,              intent (out) :: eout  (:))
!!
!! DESCRIPTION
!!
!!  This routine performs a single adaptive implicit Runge Kutta step. It copies the
!!  appropriate Butcher tableau data from the repository and calls the corresponding
!!  RK stepper. The details of the ODE function are contained in the passed array
!!  function 'f', which constitutes the link of the general Runge Kutta module to the
!!  individual applications. Thus 'f' has to be provided by an application outside of
!!  the Runge Kutta unit.
!!
!!  The error vector for the dependent variables is composed of two pieces (as suggested
!!  by Numerical Recipies):
!!
!!                            e (i) = eFrac * eBase (i)
!!
!!  In this error vector definition, eFrac denotes the fractional value each of the
!!  individual eBase (i) values that define the total allowed maximum error for each
!!  of the i-th dependent variables.
!!
!! ARGUMENTS
!!
!!  method       : the type of implicit RK method to be applied
!!  f            : the ODE function containing details of the ODE system to be solved
!!  x            : the initial value of the independent variable
!!  y            : the initial values of the dependent variable(s)
!!  eFrac        : the fractional value for each of the error base values
!!  eBase        : the error base values for each of the dependent variables
!!  htry         : the initial step size on the independent variable
!!  hused        : the final step size applied on the independent variable
!!  hnext        : the suggested next step size on the independent variable
!!  yout         : the values of the dependent variable(s) after the accepted RK step
!!  eout         : the returned error of all dependent variable(s)
!!
!! NOTES
!!
!!  Contains an interfaced function in the declarations (see below).
!!
!!***

subroutine RungeKutta_step (method,                      &
                            f, x, y,                     &
                            eFrac, eBase,                &
                            htry,                        &
                                           hused, hnext, &
                                           yout, eout    )

  use RungeKutta_data,   ONLY : rk_a,                           &
                                rk_b,                           &
                                rk_c,                           &
                                rk_aTableauGaussLeg34,          &
                                rk_bTableauGaussLeg34,          &
                                rk_cTableauGaussLeg34,          &
                                rk_aTableauGaussLeg56,          &
                                rk_bTableauGaussLeg56,          &
                                rk_cTableauGaussLeg56,          &
                                rk_maxNumberDependentVariables 

  use rk_interface,      ONLY : rk_stepEA

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

  interface
    function f (x,y)
      real, intent (in) :: x
      real, intent (in) :: y (:)
      real              :: f (1:size (y))
    end function f
  end interface

  character (len=*), intent (in)  :: method
  real,              intent (in)  :: x
  real,              intent (in)  :: y     (:)
  real,              intent (in)  :: eFrac
  real,              intent (in)  :: eBase (:)
  real,              intent (in)  :: htry
  real,              intent (out) :: hused
  real,              intent (out) :: hnext
  real,              intent (out) :: yout  (:)
  real,              intent (out) :: eout  (:)

  integer :: m,n,s
  real    :: eMin, ePower
!
!
!   ...Check, if the stepper can handle the transmitted number of dependent variables.
!      Also check, if the arrays for the new dependent variables and their errors are
!      of appropriate size.
!
!
  m = min (size (eBase), size (yout), size (eout), rk_maxNumberDependentVariables)
  n = size (y)

  if (n > m) then
      call Driver_abortFlash ('[RungeKutta_step] ERROR: too many dependent variables!')
  end if
!
!
!   ...Select the appropriate Runge Kutta method. eMin and ePower are defined as
!      follows (where p is the order of the lowest order RK step):
!
!         eMin = 1/10^(p+1), ensures that step size increase is never larger than x10.
!       ePower = - 1/(p+1), the exponent that governs decrease/increase of step size.
!            s = the Butcher tableau size.
!
!
  select case (method)

  case ('GaussLeg34')
         rk_c  => rk_cTableauGaussLeg34
         rk_b  => rk_bTableauGaussLeg34
         rk_a  => rk_aTableauGaussLeg34
         eMin   =  1.e-4  ! p = 3
         ePower = -0.25   !
         s      = 2
  case ('GaussLeg56')
         rk_c  => rk_cTableauGaussLeg56
         rk_b  => rk_bTableauGaussLeg56
         rk_a  => rk_aTableauGaussLeg56
         eMin   =  1.e-6    ! p = 5
         ePower = -(1./6.)  !
         s      = 3
  case default
         call Driver_abortFlash ('[RungeKutta_step] ERROR: unknown RK method')
  end select

  call rk_stepEA (f,n,s,x,y,eMin,ePower,eFrac,eBase,htry,   hused,hnext,yout,eout)
!
!
!   ...Ready! 
!
!
  return
end subroutine RungeKutta_step
