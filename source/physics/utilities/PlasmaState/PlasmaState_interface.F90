!!****h* source/physics/utilities/PlasmaState/PlasmaState_interface
!!
!! NAME
!!
!!  PlasmaState_interface
!!
!! SYNOPSIS
!!
!!   use PlasmaState_interface
!!
!! DESCRIPTION
!!
!!  This is the header file for the PlasmaState unit that defines its
!!  public interfaces.
!!
!!***

Module PlasmaState_interface

  interface
     subroutine PlasmaState (blockCount, blockList, timeStep, timeSimulation, passSplitDriver)
       integer, intent (in)           :: blockCount
       integer, intent (in)           :: blockList (1:blockCount)
       real,    intent (in)           :: timeStep
       real,    intent (in)           :: timeSimulation
       integer, intent (in), optional :: passSplitDriver
     end subroutine PlasmaState
     subroutine PlasmaState_getComposition(vecZ, vecA, vecFrac, nFrac, solnState)
       implicit none

       real, intent(OUT), dimension(:) :: vecZ, vecA, vecFrac
       integer, intent(OUT)            :: nFrac
       real, intent(IN),  dimension(:) :: solnState

     end subroutine PlasmaState_getComposition
  end interface

  interface
     subroutine PlasmaState_finalize ()    
     end subroutine PlasmaState_finalize
  end interface

  interface
     subroutine PlasmaState_init ()
     end subroutine PlasmaState_init
  end interface

  interface
     subroutine PlasmaState_logLambda(comp, tele, tion, nele, mion, zbar, ll, spitzer)
       implicit none
       integer, intent(in) :: comp ! logLambda component (ee, ei, or ii)
       real, intent(in)  :: tele   ! electron temperature [K]
       real, intent(in)  :: tion   ! ion temperature [K]
       real, intent(in)  :: nele   ! electron number density [cm^-3]
       real, intent(in)  :: mion   ! ion mass (g)
       real, intent(in)  :: zbar   ! the average ionization state [unitless]
       real, intent(out) :: ll     ! the coulomb logarithm [unitless]
       logical, optional, intent(in) :: spitzer  ! does simpler Spitzer calculation
     end subroutine PlasmaState_logLambda
  end interface

  interface
     subroutine PlasmaState_tau(comp, temp, ll, z, n, tau, mion)
       implicit none
       integer, intent(in)        :: comp   ! logLambda component (ee, ei, or ii)
       real, intent(in)           :: temp   ! temperature [K]
       real, intent(in)           :: ll     ! the coulomb logarithm [unitless]
       real, intent(in)           :: Z      ! atomic number
       real, intent(in)           :: n      ! number density [cm^-3]
       real, intent(out)          :: tau    ! collision time [s]
       real, intent(in),optional  :: mion   ! ion mass [g]
     end subroutine PlasmaState_tau
  end interface

  interface
     subroutine PlasmaState_ieEquilTime(tele, tion, ll, zbar, nion, mion, eqtime)
       implicit none
       real, intent(in)           :: tele   ! electron temperature [K]
       real, intent(in)           :: tion   ! ion temperature [K]
       real, intent(in)           :: ll     ! the coulomb logarithm [unitless]
       real, intent(in)           :: zbar   ! average ionization state
       real, intent(in)           :: nion   ! ion number density [cm^-3]
       real, intent(in)           :: mion   ! ion mass [g]
       real, intent(out)          :: eqtime ! equilibration time [s]
     end subroutine PlasmaState_ieEquilTime
  end interface


end Module PlasmaState_interface
