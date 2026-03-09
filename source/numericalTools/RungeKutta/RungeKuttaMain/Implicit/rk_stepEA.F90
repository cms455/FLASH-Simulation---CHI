!!****if* source/numericalTools/RungeKutta/RungeKuttaMain/Implicit/rk_stepEA
!!
!! NAME
!!
!!  rk_stepEA
!!
!! SYNOPSIS
!!
!!  call rk_stepEA (function, intent (in)  :: f,
!!                  integer,  intent (in)  :: n,
!!                  integer,  intent (in)  :: s,
!!                  real,     intent (in)  :: x,
!!                  real,     intent (in)  :: y     (:),
!!                  real,     intent (in)  :: eMin,
!!                  real,     intent (in)  :: ePower,
!!                  real,     intent (in)  :: eFrac,
!!                  real,     intent (in)  :: eBase (:),
!!                  real,     intent (in)  :: htry,
!!                  real,     intent (out) :: hused,
!!                  real,     intent (out) :: hnext,
!!                  real,     intent (out) :: yout  (:),
!!                  real,     intent (out) :: eout  (:))
!!
!! DESCRIPTION
!!
!!  This routine performs a single implicit (E)mbedded (A)daptive Runge Kuta (RK) step.
!!  The type of embedded adaptive step performed is determined by the previously copied
!!  Butcher tableau a,b,c values. The Butcher tableau copied contains implicitly the order,
!!  its size and the kind of adapted step to be performed.
!!
!!  The details of the ODE function are contained in the passed array function 'f', which
!!  constitutes the link of the general Runge Kutta module to the individual applications.
!!  Thus 'f' has to be provided by an application outside of the Runge Kutta unit.
!!
!! ARGUMENTS
!!
!!  f            : the ODE function containing details of the ODE system to be solved
!!  n            : the number of dependent variables
!!  s            : the Butcher tableau size
!!  x            : the initial value of the independent variable
!!  y            : the initial values of the dependent variable(s)
!!  eMin         : the lowest allowed relative error (limits increase of step size)
!!  ePower       : the error rescaling power (equal to -1/(p+1), p = order of lowest order RK step)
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
!!  1) Contains an interfaced function in the declarations (see below).
!!
!!  2) The routine should be threadsave: the intermediate arrays and pointers used
!!     (rk_a, rk_b, rk_c, rk_function, rk_Jacobi, rk_kVectors) have all been declared
!!     as 'threadprivate'.
!!
!!  3) For performance reasons, no local arrays are declared here. This is to avoid
!!     repeated allocation/deallocation of memory in a routine which can possibly
!!     be called many times (millions!) during an application.
!!
!!***

subroutine rk_stepEA (f, n, s,                      &
                      x, y,                         &
                      eMin, ePower, eFrac, eBase,   &
                      htry,                         &
                                      hused, hnext, &
                                      yout, eout    )

  use RungeKutta_data,   ONLY : rk_a,                    &
                                rk_b,                    &
                                rk_c,                    &
                                rk_computationalEps,     &
                                rk_function,             &
                                rk_Jacobi,               &
                                rk_kVectors,             &
                                rk_stepSizeSafetyFactor

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

  interface
    function f (x,y)
      real, intent (in) :: x
      real, intent (in) :: y (:)
      real              :: f (1:size (y))
    end function f
  end interface

  integer, intent (in)  :: n
  integer, intent (in)  :: s
  real,    intent (in)  :: x
  real,    intent (in)  :: y     (:)
  real,    intent (in)  :: eMin
  real,    intent (in)  :: ePower
  real,    intent (in)  :: eFrac
  real,    intent (in)  :: eBase (:)
  real,    intent (in)  :: htry
  real,    intent (out) :: hused
  real,    intent (out) :: hnext
  real,    intent (out) :: yout  (:)
  real,    intent (out) :: eout  (:)

  logical :: badStep
  logical :: converged
  logical :: satisfied
  logical :: singular
  logical :: stagnation

  integer :: col, row
  integer :: i,j
  integer :: ns

  real    :: consideredZero
  real    :: eMax
  real    :: h, k, hk, xh, ahk, inv2hk
  real    :: temp
!
!
!   ...Do the implicit embedded adaptive Runge Kutta step.
!
!
  h = htry
  badStep = .true.

  stepSizeLoop: do while (badStep)
!
!
!   ...Initial guess for all k-vectors and starting iterates for all k-vectors.
!
!
     do i = 1,s
        rk_kVectors (1:n,i) = h * f (x + h * rk_c (i), y (1:n))
     end do

     converged = .false.

     kVectorLoop: do while (.not. converged)
!
!
!   ...Assemble the ns-dimensional vector z, which will contain the y + a*k values:
!
!              z   (   1: n) = y (1:n) + a11 * k (1:n,1) + a12 * k (1:n,2) + ...
!              z   ( n+1:2n) = y (1:n) + a21 * k (1:n,1) + a22 * k (1:n,2) + ...
!              z   (2n+1:3n) = y (1:n) + a31 * k (1:n,1) + a32 * k (1:n,2) + ...
!                                    . . .
!              z (sn-n+1:sn) = y (1:n) + as1 * k (1:n,1) + as2 * k (1:n,2) + ...
!
!      and will be used for calculating the ns-dimensional function:
!
!              F = h * f (y + a*k) - k
!
!      as well as its Jacobi ns x ns matrix (derivatives with respect to k).
!
!
        row = 0
        do i = 1,s
           rk_function (row+1:row+n) = y (1:n)
           do j = 1,s
              rk_function (row+1:row+n) = rk_function (row+1:row+n) + rk_a (i,j) * rk_kVectors (1:n,j)
           end do
           row = row + n
        end do
!
!
!   ...Assemble the Jacobian ns x ns matrix dF/dk. This is done column by column.
!      Temporarily use the yout and eout vectors to store intermediate results. 
!
!
        ns = 0
        do j = 1,s                           ! double loop over
        do m = 1,n                           ! all columns
           ns = ns + 1
           k = rk_kVectors (m,j)
           hk = max (abs (k), 1.0) * rk_cubeRootMacheps
           inv2hk = 1.0 / (hk + hk)

           row = 0
           do i = 1,s                        ! single loop over all n-dimensional row vectors
              xh = x + h * rk_c (i)
              ahk = rk_a (i,j) * hk
              yout (1:n) = rk_function (row+1:row+n)
              eout (1:n) = yout (1:n)
              yout (m) = yout (m) - ahk
              eout (m) = eout (m) + ahk
              rk_Jacobi (row+1:row+n,ns) = h * (f (xh, eout (1:n)) - f (xh, yout (1:n))) * inv2hk
              row = row + n
           end do

           rk_Jacobi (ns,ns) = rk_Jacobi (ns,ns) - 1.0  ! the hk contribution due to the -k part of F

        end do
        end do
!
!
!   ...LU decompose the Jacobian ns x ns matrix.
!
!
        do j = 1,ns

           do i = 2,j-1
              rk_Jacobi (i,j) = rk_Jacobi (i,j) - sum (rk_Jacobi (i,1:i-1) * rk_Jacobi (1:i-1,j))
           end do

           singular = .true.

           do i = j,ns
              consideredZero = abs (rk_Jacobi (i,j) * rk_computationalEps)
              rk_Jacobi (i,j) = rk_Jacobi (i,j) - sum (rk_Jacobi (i,1:j-1) * rk_Jacobi (1:j-1,j))
              singular = singular .and. (abs (rk_Jacobi (i,j)) < consideredZero)
           end do

           if (singular) then
               call Driver_abortFlash ('[rk_stepIEA] ERROR: Jacobian matrix is singular!')
           end if

           idxm = maxloc (abs (rk_Jacobi (j:ns,j)))         ! returns local index (not in range [j,ns])
           imax = idxm (1) + j - 1                          ! correction for true index

           if (imax /= j) then                              ! swap rows of Jacobi matrix if needed
               col = 0                                      ! do this in column slices using the
               do i = 1,s                                   ! available yout vector
                  yout (1:n) = rk_Jacobi (imax,col+1:col+n)
                  rk_Jacobi (imax,col+1:col+n) = rk_Jacobi (j,col+1:col+n)
                  rk_Jacobi (j,col+1:col+n) = yout (1:n)
                  col = col + n
               end do
           end if

           idx (j) = imax           

           if (j /= ns) then
               rk_Jacobi (j+1:ns,j) = rk_Jacobi (j+1:ns,j) / rk_Jacobi (j,j)
           end if

        end do
!
!
!   ...Assemble the ns-dimensional function: F = h * f (y + a*k) - k.
!
!
        row = 0
        do i = 1,s
           rk_function (row+1:row+n) = h * f (x + h * rk_c (i), rk_function (row+1:row+n)) - rk_kVectors (1:n,i)
           row = row + n
        end do
!
!
!   ...Form correction to k-vectors by forming - J^(-1) * F using back and forward
!      substitution. F is destroyed and overwritten with the k-vector corrections.
!
!
        i = idx (1)
        temp = rk_function (i)
        rk_function (i) = rk_function (1)
        rk_function (1) = temp

        do j = 2,ns
           i = idx (j)
           temp = rk_function (i)
           rk_function (i) = rk_function (j)
           rk_function (j) = temp - sum (rk_Jacobi (j,1:j-1) * rk_function (1:j-1))
        end do

        rk_function (ns) = rk_function (ns) / rk_Jacobi (ns,ns)
        do j = ns-1,1,-1
           rk_function (j) = (rk_function (j) - sum (rk_Jacobi (j,j+1:ns) * rk_function (j+1:ns))) / rk_Jacobi (j,j)
        end do
!
!
!   ...Add corrections to the k-vectors and check for convergence.
!
!
        converged = .true.

        row = 0
        do i = 1,s
           rk_kVectors (1:n,i) = rk_kVectors (1:n,i) + rk_function (row+1:row+n)
           satisfied = all (abs (rk_function (row+1:row+n)) <= abs (rk_kVectors (1:n,i)) * rk_computationalEps)
           converged = converged .and. satisfied
           row = row + n
        end do

     end do kVectorLoop
!
!
!   ...The implict k-vectors are ready. Calculate error function and new dependent variables
!      vector. Readjust step size and repeat implicit RK step if needed.
!
!
     eout (1:n) = (rk_b (1,1) - rk_b (1,2)) * rk_kVectors (1:n,1)

     do i = 2,s
        eout (1:n) = eout (1:n) + (rk_b (i,1) - rk_b (i,2)) * rk_kVectors (1:n,i)
     end do

     hused   = h
     eMax    = maxval (abs (eout (1:n)) / eBase (1:n)) / eFrac           ! must 1st take abs of eout values
     badStep = (eMax > 1.0)

     if (badStep) then
         h = h * rk_stepSizeSafetyFactor * eMax ** ePower                ! decrease step size
     else
         yout (1:n) = y (1:n) + rk_b (1,1) * rk_kVectors (1:n,1)         ! add advancement vector

         do i = 2,s
            yout (1:n) = yout (1:n) + rk_b (i,1) * rk_kVectors (1:n,i)   ! add advancement vector
         end do

         h = h * rk_stepSizeSafetyFactor * max (eMin,eMax) ** ePower     ! increase step size

     end if

     hnext = h

  end do stepSizeLoop
!
!
!   ...Alert, if complete non-advancement of dependent variables. Note, that this check
!      has to be done AFTER you evaluated the new dependent variables. There is no
!      point in checking, separately, if the advancement vector for y (1:n) is equal
!      to zero, as the advancement vector can have tiny elements which get lost during
!      addition to y (1:n) due to finite working precision. 
!
!
  stagnation = (maxval (abs (y (1:n) - yout (1:n))) == 0.0)

  if (stagnation) then
      call Driver_abortFlash ('[rk_stepEA] ERROR: no advancement of dependent variables!')
  end if
!
!
!   ...Ready! 
!
!
  return
end subroutine rk_stepEA
