!!****if* source/physics/sourceTerms/Circuit/localAPI/circ_getLoadCurrent
!!
!! NAME
!!
!!  Circuit
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(integer(IN) :: blockCount
!!                integer(IN) :: blockList
!!                   real(IN) :: stime, 
!!                   real(IN) :: dt, 
!!                   real(IN) :: Vt) 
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

subroutine circ_getLoadCurrent(blockCount, blockList, stime, dt, Vt)
  use Circuit_data
  use Grid_interface, ONLY : Grid_getListOfBlocks
  use circ_interface, ONLY : circ_getVoltage, circ_getLoadVoltage
#include "Flash_mpi_implicitNone.fh" 
#include "constants.h"
#include "Flash.h"

  integer, intent(IN) :: blockCount
  integer, dimension(MAXBLOCKS), intent(IN) :: blockList
  real, intent(in) :: dt, Vt, stime

  return

end subroutine circ_getLoadCurrent
