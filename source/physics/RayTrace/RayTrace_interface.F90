!!****h* source/physics/RayTrace/RayTrace_interface
!!
!! NAME
!!
!!  RayTrace_interface
!!
!! SYNOPSIS
!!
!!   use RayTrace_interface
!!
!! DESCRIPTION
!!
!!  This is the header file for the RayTrace unit that defines its
!!  public interfaces.
!!
!!***

Module RayTrace_interface

  interface
     subroutine RayTrace (blockCount, blockList, timeStep, timeSimulation, passSplitDriver)
       integer, intent (in)           :: blockCount
       integer, intent (in)           :: blockList (1:blockCount)
       real,    intent (in)           :: timeStep
       real,    intent (in)           :: timeSimulation
       integer, intent (in), optional :: passSplitDriver
     end subroutine RayTrace
  end interface

  interface
     subroutine RayTrace_finalize ()    
     end subroutine RayTrace_finalize
  end interface

  interface
     subroutine RayTrace_init ()
     end subroutine RayTrace_init
  end interface

end Module RayTrace_interface
