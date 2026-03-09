!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/Driver_finalizeFlash
!!
!! NAME
!!
!!  Driver_finalizeFlash
!!
!! SYNOPSIS
!!
!!  Driver_finalizeFlash ()
!!
!! DESCRIPTION
!!
!!  Stripped down version from original for the X-ray imaging unit test.
!!
!!***
subroutine Driver_finalizeFlash ()

  use RuntimeParameters_interface, ONLY : RuntimeParameters_finalize
  use Grid_interface,              ONLY : Grid_finalize
  use Simulation_interface,        ONLY : Simulation_finalize
  use IO_interface,                ONLY : IO_finalize
  use XrayImaging_interface,       ONLY : XrayImaging_finalize
  use Timers_interface,            ONLY : Timers_finalize

#include "Mpi_implicitNone.fh"


  integer :: ierr
!
!
!     ...The 'Simulation_finalize' routine has to be called after
!        the 'XrayImaging_finalize' routine, because it eventually
!        needs to read the X-ray detector files, which must be closed
!        at that moment.
!
! 
  call RuntimeParameters_finalize ()
  call Grid_finalize              ()
  call XrayImaging_finalize       ()
  call Simulation_finalize        ()
  call Timers_finalize            ()
  call IO_finalize                ()
  call MPI_Finalize               (ierr)

  return
end subroutine Driver_finalizeFlash

