!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsTrace/pem_traceODEfunction3DRec
!!
!! NAME
!!
!!  pem_traceODEfunction3DRec
!!
!! SYNOPSIS
!!
!!  pem_traceODEfunction3DRec (real, intent (in) :: t,
!!                             real, intent (in) :: y (:))
!!
!! DESCRIPTION
!!
!!  Defines the proton trace ODE function in 3D rectangular coordinates to be used for Runge Kutta
!!  proton tracing.
!!
!! ARGUMENTS
!!
!!  t    : independent variable (time)
!!  y    : dependent variable array (px,py,pz,vx,vy,vz   position and velocity)
!!
!!***

function pem_traceODEfunction3DRec (t,y)

  use pem_traceODEfunctionData, ONLY : BxInvC, ByInvC, BzInvC, &
                                       Ex, Ey, Ez,             &
                                       Qm

  implicit none

  real, intent (in) :: t                             ! it is absolutely mandatory to
  real, intent (in) :: y (:)                         ! declare the variables and
                                                     ! array function in the way shown.
  real :: pem_traceODEfunction3DRec (1:size (y))     ! (compatible to Runge Kutta interfaces)

  real :: vx, vy, vz
!
!
!     ...Calculate the new ODE vector. The acceleration components are calculated
!        using the Lorentz force.
!
!
  vx = y (4)         ! the old x-component of the velocity
  vy = y (5)         ! the old y-component of the velocity
  vz = y (6)         ! the old z-component of the velocity

  pem_traceODEfunction3DRec (1) = vx
  pem_traceODEfunction3DRec (2) = vy
  pem_traceODEfunction3DRec (3) = vz
  pem_traceODEfunction3DRec (4) = Qm * (Ex + vy * BzInvC - vz * ByInvC)
  pem_traceODEfunction3DRec (5) = Qm * (Ey + vz * BxInvC - vx * BzInvC)
  pem_traceODEfunction3DRec (6) = Qm * (Ez + vx * ByInvC - vy * BxInvC)
!
!
!     ...Ready!
!
!
  return
end function pem_traceODEfunction3DRec
