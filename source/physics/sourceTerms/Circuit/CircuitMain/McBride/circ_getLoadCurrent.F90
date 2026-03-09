!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/circ_getLoadCurrent
!!
!! NAME
!!
!!  circ_getLoadCurrent
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(integer(IN) :: blockCount
!!                integer(IN) :: blockList
!!                   real(IN) :: stime, 
!!                   real(IN) :: dt, 
!!                   real(IN) :: Vt
!!                   real(OUT) :: IloadNew) 
!!
!! DESCRIPTION
!!  Calculates the current that is actually delivered to a load
!! in a Zpinch experiment with an open circuit input voltage
!!
!!  
!!
!! ARGUMENTS
!!
!!   stime -- current time (for step n)
!!   dt    -- current time step
!!   Vt    -- Target Voltage
!!  IloadNew -- load current at end of time step
!!
!!
!! NOTES
!!  Equations that we will be solving: 
!!  dIload/dt = (Vc-Vt)/L0
!!  dIstack/dt = (Voc - Vc - Z0*Istack)/L
!!  dVc/dt = (Istack - Iload)/C
!!
!!  Changes to time-discretized form:
!!  IloadNew = dt(Vc-Vt)/L0 + IloadOld
!!  IstackNew = dt(Voc - Vc - Z0*Istack)/L + IstackOld
!!  VcNew = dt(Istack - Iload)/C +VcOld
!!
!!  And to solve the equations
!!  at t=0, all old is zero, and Vt is zero
!!  Iload = (dt/L0)* Vc
!!  IstackNew = (dt/L) *( Voc - IloadNew * (L0/dt) - Z0*IstackNew)
!!  IloadNew = dt^2/(1-dt^2/(L*C)) IstackNew
!!
!!  Inputs needed that are static (McBride et al, 2010):
!!  Z0 (drive impedance)
!!  C (Capacitor value)
!!  L (outer MITL inductance)
!!  L0 (inner MITL inductance)
!!
!!  Input(s) that are time-dependent:
!!  Voc (input voltage) 
!!
!!  Input(s) that were previously calculated:
!!  IloadOld, IstackOld, VcOld
!!
!!  Input(s) that will be newly calculated:
!!  Vt
!!
!!***

subroutine circ_getLoadCurrent(stime, dt, Vt, IloadNew)
  use Circuit_data
  use circ_interface, ONLY : circ_getVoltage
#include "Flash_mpi_implicitNone.fh" 
#include "constants.h"
#include "Flash.h"

  real, intent(in) :: dt, Vt, stime
  real, intent(OUT) :: IloadNew
  character(len=MAX_STRING_LENGTH) :: fName
  logical :: fExists  
  integer :: fUnit
  integer :: ut_getFreeFileUnit
  logical, save :: firstCall = .true.
  real :: savedVtVar

  !! Static inputs
  real :: Z0, C, L, L0

  !! Will be calculated
  real :: fluxNew, Vopen
  real :: VcNew, Istacknew

  !! Temporary values
  real :: dtclz, dtcl, bot, dtzl

  if (.not. circ_useCircuit) return


  !!Z0 = 0.18  !! original value from paper
  Z0 = 0.19  !! value used by Paul Ney (MIFTI)
  C = 8.41e-9
  L = 6.64e-9
  L0 = 6.e-9  !! paper says value is between 4-6 nH
  Vopen = 0.0

  dtclz = dt / (C * (L + (Z0 * dt)))
  dtcl = dt / (C * L0)
  bot = 1. + dtclz * dt + dtcl * dt


!!! Backward Euler !!!
  call circ_getVoltage(stime+dt, Vopen)

  !! Calculate the new capacitor voltage 
  VcNew = (Vopen * (dt * dtclz) + Vt * (dtcl * dt) + circ_IstackOld * (dt / (C * (1. + (Z0 * dt ) / L))) &
          - circ_IloadOld * dt / C + circ_VcOld) / bot

  !! Calculate the new stack current
  !!  dIstack/dt = (Voc - Vc - Z0*Istack)/L
  IstackNew = (dtclz*C)*(Vopen - VcNew) + circ_IstackOld/(1. + (Z0*dt)/L)

  !! Calculate the new load current
  !!  dIload/dt = (Vc-Vt)/L0
  IloadNew = dt*(VcNew - Vt)/L0 + circ_IloadOld


!!! Crank-Nicolson (add Forward Euler contributions) !!!
  call circ_getVoltage(stime, Vopen)

  !! Calculate the new capacitor voltage 
  !!  VcNew = dt(Istack - Iload)/C +VcOld
  !VcNew = dt*(circ_IstackOld - circ_IloadOld)/C + circ_VcOld
  VcNew = 0.5*VcNew + 0.5*(dt*(circ_IstackOld - circ_IloadOld)/C + circ_VcOld)

  !! Calculate the new stack current
  !!  IstackNew = dt(Voc - Vc - Z0*Istack)/L + IstackOld
  !IstackNew = dt*(Vopen - circ_VcOld - Z0*circ_IstackOld)/L + circ_IstackOld
  IstackNew = 0.5*IstackNew + 0.5*(dt*(Vopen - circ_VcOld - Z0*circ_IstackOld)/L + circ_IstackOld)

  !! Calculate the new load current
  !!  IloadNew = dt(Vc-Vt)/L0 + IloadOld
  !IloadNew = dt*(circ_VcOld - Vt)/L0 + circ_IloadOld
  IloadNew = 0.5*IloadNew + 0.5*(dt*(circ_VcOld - Vt)/L0 + circ_IloadOld)



  !! Update old values, circ_IloadOld/New in particular are used outside this unit
  circ_IstackOld = IstackNew
  circ_VcOld = VcNew

  return

end subroutine circ_getLoadCurrent
