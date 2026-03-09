!!****h* source/physics/sourceTerms/Circuit/localAPI/circ_interface
!!
!! NAME
!!  circ_interface
!!
!! SYNOPSIS
!!   use circ_interface,ONLY: circ_getVoltage, circ_fluxCalc
!!
!! DESCRIPTION
!! This is the header file for the circuit module that defines its
!! local interfaces.
!!
!!***

Module circ_interface

#include "constants.h"

  interface 
    subroutine circ_getVoltage(time,voltage)
      real, intent(in) :: time
      real, intent(out) :: voltage
    end subroutine circ_getVoltage  
  end interface


  interface
    subroutine circ_fluxCalc(blkcnt, blklst, fluxNew)
      integer, intent(in) :: blkcnt
      integer, intent(in) :: blklst(blkcnt)
      real, intent(inout) :: fluxNew
    end subroutine circ_fluxCalc
  end interface


  interface
    subroutine circ_emagCalc(blkcnt, blklst, emagNew)
      integer, intent(in) :: blkcnt
      integer, intent(in) :: blklst(blkcnt)
      real, intent(inout) :: emagNew
    end subroutine circ_emagCalc
  end interface


  interface
    subroutine circ_getLoadVoltage(blkcnt, blklst, stime, dtOld, Vt)
      integer, intent(in) :: blkcnt
      integer, intent(in) :: blklst(blkcnt)
      real, intent(in) :: stime
      real, intent(in) :: dtOld
      real, intent(inout) :: Vt
    end subroutine circ_getLoadVoltage
  end interface

  interface
      subroutine circ_getLoadCurrent( stime, dt, Vt, IloadNew)
          real, intent(in) :: dt, Vt, stime
          real, intent(OUT) :: IloadNew
      end subroutine circ_getLoadCurrent
  end interface

  interface 
      subroutine circ_writeOutput(fName, stime, Vt)

          character(len=MAX_STRING_LENGTH) :: fName
          real, intent(IN) :: stime, Vt

      end subroutine circ_writeOutput
  end interface



end Module circ_interface
