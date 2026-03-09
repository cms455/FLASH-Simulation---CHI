!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/sim_RungeKuttaTest
!!
!! NAME
!!
!!  sim_RungeKuttaTest
!! 
!! SYNOPSIS
!!
!!  call sim_RungeKuttaTest
!!
!! DESCRIPTION
!!
!!  This function tests the Runge Kutta stepper of the Runge Kutta utility unit.
!!  A ODE function is defined for this test and the stepper is called many times
!!  recording advancement of the function + error.
!!
!! ARGUMENTS 
!!
!!***

subroutine sim_RungeKuttaTest ()

  use  Simulation_data,      ONLY: sim_binomialCoeffs,   &
                                   sim_derangements,     &
                                   sim_errorFraction,    &
                                   sim_orderODE,         &
                                   sim_RungeKuttaMethod, &
                                   sim_stepSize,         &
                                   sim_xLast,            &
                                   sim_xStart


  use  RungeKutta_interface, ONLY: RungeKutta_Step,             &
                                   RungeKutta_StepSizeEstimate

  use  sim_interface,        ONLY: sim_ODEfunction

  implicit none

  character (len=14), parameter :: xTitle   = '      x       '
  character (len=14), parameter :: pxTitle  = '     p(x)     '
  character (len=14), parameter :: fxTitle  = '     f(x)     '
  character (len=14), parameter :: exTitle  = '     err x    '
  character (len=14), parameter :: efTitle  = '     err f    '
  character (len=14), parameter :: hTitle   = '    h used    '

  integer :: i,k,m,n
  integer :: nStep

  real    :: c
  real    :: ex
  real    :: fpos, fneg
  real    :: htry, hused, hnext, hmin, hmax
  real    :: x

  real    :: p     (1:sim_orderODE)
  real    :: pnew  (1:sim_orderODE)
  real    :: error (1:sim_orderODE)
  real    :: eBase (1:sim_orderODE)

  real    :: ef    (1:sim_orderODE)
  real    :: fx    (1:sim_orderODE)
  real    :: gx    (1:sim_orderODE)
!
!
!   ...Set error base for all dependent variables.
!
!
  eBase (1:sim_orderODE) = 1.0
!
!
!   ...Initialize dependent variables.
!
!  
  p (1:sim_orderODE) = sim_derangements (0:sim_orderODE-1)

  write (*,'(12a14)') xTitle, pxTitle, fxTitle, exTitle, efTitle, hTitle
  write (*,'(150a1)') ('-',k = 1,60)
!
!
!   ...Call the Runge Kutta stepper.
!
!  
  n = sim_orderODE
  x = sim_xStart
  nStep = 0

  htry = RungeKutta_StepSizeEstimate (sim_RungeKuttaMethod, &
                                      sim_ODEfunction,      &
                                      x,                    &
                                      p,                    &
                                      sim_errorFraction,    &
                                      eBase,                &
                                      hmax = 1000.0         )

  write (*,*) ' h estimate = ',htry

  hmin = htry
  hmax = htry

  do while (x <= sim_xLast)

     call RungeKutta_Step (sim_RungeKuttaMethod,   &
                           sim_ODEfunction,        &
                           x,                      &
                           p,                      &
                           sim_errorFraction,      &
                           eBase,                  &
                                            htry,  &
                                            hused, &
                                            hnext, &
                                            pnew,  &
                                            error  )


     nStep = nStep + 1

     p (:) = pnew (:)

     x = x + hused
     hmin = min (hmin, hused)
     hmax = max (hmax, hused)
     ex = maxval (abs (error (1:sim_orderODE)))
!
!
!   ...Evaluate polynomial + all polynomial derivatives at (x).
!
!  
     gx (1:1) = 1.0
     gx (2:n) = 0.0

     do k = n-1,1,-1
        m = min (n,n+1-k)
        do i = m,2,-1
           gx (i) = gx (i) * x + gx (i-1)
        end do
        gx (1) = gx (1) * x + 1.0
     end do

     c = 2.0
     do i = 3,n
        gx (i) = c * gx (i)
        c = i * c
     end do
!
!
!   ...Evaluate function + all function derivatives at (x).
!
!  
     fx (1) = gx (1)

     do i = 1,n-1
        fx (i+1) = ((-1.0) ** i) * gx (1)
        do k = 1,i
           fx (i+1) = fx (i+1) + ((-1.0) ** (i+k)) * sim_binomialCoeffs (i-k+1,i) * gx (k+1)
        end do
     end do
!
!
!   ...Alternative version: evaluate function + all function derivatives at (x).
!      Separate summation of positive and negative terms.
!
!
!     do i = 1,n-1,2
!        fpos = 0.0
!        fneg = gx (1)
!        do k = 1,i,2
!           fpos = fpos + sim_binomialCoeffs (i-k+1,i) * gx (k+1)
!        end do
!        do k = 2,i,2
!           fneg = fneg + sim_binomialCoeffs (i-k+1,i) * gx (k+1)
!        end do
!        fx (i+1) = fpos - fneg
!     end do
!
!     do i = 2,n-1,2
!        fpos = gx (1)
!        fneg = 0.0
!        do k = 1,i,2
!           fneg = fneg + sim_binomialCoeffs (i-k+1,i) * gx (k+1)
!        end do
!        do k = 2,i,2
!           fpos = fpos + sim_binomialCoeffs (i-k+1,i) * gx (k+1)
!        end do
!        fx (i+1) = fpos - fneg
!     end do

     fx (1:n) = exp (-x) * fx (1:n)
!
!
!   ...Printout polynomial/function derivatives for testing.
!
!  
!     do i = 1,n
!        write (*,*) ' P (',i,') = ',gx (i)
!     end do
!     do i = 1,n
!        write (*,*) ' f (',i,') = ',fx (i)
!     end do
!
!
!   ...Evaluate errors between Runge Kutta function derivatives and
!      calculated function derivatives at (x).
!
!  
     ef (1:n) = abs (fx (1:n) - p (1:n))

     write (*,'(f10.4,4x,5(es13.6,1x))') x,p(5),fx(5),ex,ef(5),hused

!     x = x + hused
     htry = hnext

  end do

  write (*,*) ' Number of steps = ', nStep
  write (*,*) ' Avg stepsize    = ', x / real (nStep)
  write (*,*) ' Min stepsize    = ', hmin
  write (*,*) ' Max stepsize    = ', hmax
!
!
!   ...Ready!
!
!
  return
end subroutine sim_RungeKuttaTest
