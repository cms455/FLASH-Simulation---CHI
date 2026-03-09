!!****h* source/diagnostics/XrayImaging/XrayImaging_interface
!!
!! NAME
!!
!!  XrayImaging_interface
!!
!! SYNOPSIS
!!
!!   use XrayImaging_interface
!!
!! DESCRIPTION
!!
!!  This is the header file for the X-ray imaging unit that defines its
!!  public interfaces.
!!
!!***

Module XrayImaging_interface

  interface
     subroutine XrayImaging (blockCount, blockList, timeStep, timeSimulation)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeStep
       real,    intent (in) :: timeSimulation
     end subroutine XrayImaging
  end interface

  interface
     subroutine XrayImaging_finalize ()    
     end subroutine XrayImaging_finalize
  end interface

  interface
     subroutine XrayImaging_init ()
     end subroutine XrayImaging_init
  end interface

end Module XrayImaging_interface
