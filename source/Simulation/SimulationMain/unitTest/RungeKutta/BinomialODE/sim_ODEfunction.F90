!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/sim_ODEfunction
!!
!! NAME
!!
!!  sim_ODEfunction
!! 
!! SYNOPSIS
!!
!!  sim_ODEfunction (real, intent (in) :: t,
!!                   real, intent (in) :: p (:))
!!
!! DESCRIPTION
!!
!!  Defines the binomial ODE function to be used for the Runge Kutta unit test. The function
!!  is defined through the high order binomial ODE:
!!
!!                    n      n!      d^i
!!                   sum  --------  ---- f(x) = 0
!!                   i=0  (n-i)!i!  dx^i
!!
!!  which can be written as a coupled set of 1st order ODE's:
!!
!!                        / 0  1  0  0  .  .  0 \
!!                       |  0  0  1  0  .  .  0  |
!!                dp     |  0  0  0  1  .  .  0  |              a = n
!!                --  =  |  .  .  .  .  .  .  .  | p,   where   b = n(n-1)/2!
!!                dx     |  .  .  .  .  .  .  .  |              c = n(n-1)(n-2)/3!
!!                       |  0  0  0  0  .  .  1  |
!!                        \-1 -a -b -c  .  . -a /
!!
!!  and p is the n-dimensional ODE vector:
!!
!!                  /        df(x)   d^2f(x)           d^(n-1)f(x)  \
!!           p  =  |  f(x) , ----- , -------, . . . , ------------   |
!!                  \         dx      dx^2              dx^(n-1)    /
!!
!! ARGUMENTS 
!!
!!  t : time variable
!!  p : the n-dimensional ODE vector p (k) -> d^(k-1)/dx^(k-1) f(x) 
!!
!! NOTES
!!
!!  Even though this particular problem does not depend on time explicitly, a time
!!  variable must be defined as possible input argument in order to be compatible
!!  with the Runge Kutta unit routines. 
!!
!!***

function sim_ODEfunction (t,p)

  use  Simulation_data, ONLY: sim_binomialCoeffs, &
                              sim_orderODE

  implicit none

  real, intent (in) :: t                    ! it is absolutely mandatory to
  real, intent (in) :: p (:)                ! declare the variables and
                                            ! array function in the way shown.
  real :: sim_ODEfunction (1:size (p))      ! (compatible to Runge Kutta interfaces)

  integer :: k,n
!
!
!   ...Define the binomial ODE function.
!
!  
  n = sim_orderODE

  do k = 1, n-1
     sim_ODEfunction (k) = p (k+1)
  end do

  sim_ODEfunction (n) = - p (1)
  do k = 2,n
     sim_ODEfunction (n) = sim_ODEfunction (n) - sim_binomialCoeffs (k,n) * p (k)
  end do
!
!
!   ...Ready!
!
!
  return
end function sim_ODEfunction
