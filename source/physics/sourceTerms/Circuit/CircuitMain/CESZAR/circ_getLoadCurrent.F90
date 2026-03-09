!!****if* source/physics/sourceTerms/Circuit/CircuitMain/CESZAR/circ_getLoadCurrent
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
!!   Equations that we will be solving: 
!!     dIs/dt = [Vc - Is*(Zs+R) + Il*R]/Ls
!!     dIl/dt = [Is*R - Il*(Zl+R) - Vt]/Ll
!!     dVc/dt = -Is/C
!!
!!***

subroutine circ_getLoadCurrent(stime, dt, Vt, IloadNew)
  use Circuit_data
  use circ_interface, ONLY : circ_getVoltage
#include "Flash_mpi_implicitNone.fh" 
#include "constants.h"
#include "Flash.h"

  real, intent(in) :: dt, stime, Vt
  real, intent(OUT) :: IloadNew
  character(len=MAX_STRING_LENGTH) :: fName

  !! Static inputs
  real :: Zs,Ls, Zl,Ll, R,C,V0



  !! Will be calculated
  real :: fluxNew
  real :: VcNew, IstackNew

  !! Matrix components
  real :: M00, M01, M10, M11, det, X0, X1, Y0, Y1


  if (.not. circ_useCircuit) return


  Zs = 15.e-3
  Ls = 9.e-9
  Zl = 6.e-3
  Ll = 10.e-9
  V0 = circ_CESZAR_V0 !115.e3
  R = 1.9
  C = 580.e-9

  circ_IstackOld = circ_IstackNew
  circ_VcOld   = circ_VcNew

  if (stime==0.) then
    circ_VcOld = V0
    if( circ_meshMe == MASTER_PE ) then
      print *, "Initialized circ_VcOld = ", circ_VcOld
    endif
  end if


  !! Solve Matrix system for currents (0/1 = Istack/Iload)
  !!   dIs/dt = [Vc - Is*(Zs+R) + Il*R]/Ls
  !!   dIl/dt = [Is*R - Il*(Zl+R) - Vt]/Ll

  M00 = 1 + (dt/Ls)*( Zs+R + (dt/C) )
  M01 = -(dt/Ls)*( R )
  M10 = -(dt/Ll)*( R )
  M11 = 1 + (dt/Ll)*( Zl+R )
  Y0 = circ_IstackOld + (dt/Ls)*( circ_VcOld )
  Y1 = circ_IloadOld  - (dt/Ll)*( Vt )
  det = M00*M11 - M01*M10
  if( det==0 ) then
    call Driver_abortFlash('[Circuit] ERROR: Determinant of currents matrix is zero')
  end if

  !! Cramer's rule
  IstackNew = ( Y0*M11 - M01*Y1 )/det
  IloadNew  = ( M00*Y1 - Y0*M10 )/det

  !! Calculate potential of discharging capacitor
  !!   dVc/dt = -Is/C
  VcNew = circ_VcOld - (dt/C)*( IstackNew )

  !! Update old values, circ_IloadOld/New in particular are used outside this unit
  circ_IstackNew  = IstackNew
  circ_VcNew   = VcNew
  circ_det     = det

  return

end subroutine circ_getLoadCurrent
