!!****if* source/Simulation/SimulationMain/RadSlab/Simulation_adjustEvolution
!!
!! NAME
!!  Simulation_adjustEvolution
!!
!!
!! SYNOPSIS
!!  Simulation_adjustEvolution( integer(IN) :: blkcnt,
!!                              integer(IN) :: blklst(blkcnt),
!!                              integer(IN) :: nstep,
!!                              real(IN) :: dt,
!!                              real(IN) :: stime )
!!
!! DESCRIPTION
!!  This routine is called every cycle. It can be used to adjust
!!  the simulation while it is running.
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  nstep - current cycle number
!!  dt - current time step length
!!  stime - current simulation time
!!
!!***
subroutine Simulation_adjustEvolution(blkcnt, blklst, nstep, dt, stime)
  use Simulation_data
  use RadTrans_interface, ONLY : RadTrans_mgdSetBc, RadTrans_mgdUFromT


#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  integer, intent(in) :: nstep
  real, intent(in) :: dt
  real, intent(in) :: stime

  integer :: n, nG, f
  real :: trad, urad(sim_nGroups)
  real :: tmax, tmin, peak, fwhm, sigm

  nG = sim_nGroups

  if (stime < sim_radSourceStart .or. stime >= sim_radSourceStop) then
     !! force the dirichlet boundary to be reflecting
     do f=1, 2*NDIM
        if (sim_mgdDomainBC(f) == DIRICHLET) then
           do n=1, nG
              call RadTrans_mgdSetBc(ig=n, f=f, bcType=REFLECTING)
           end do
        end if
     end do
  else
     !! set a multi-group Dirichlet condition with nG groups.
     tmax = sim_radSourceTMax * 11604.5221

     select case (sim_radSourceType)
     case(0)
        trad = tmax
     case(1)
        tmin = sim_radSourceTMin * 11604.5221
        peak = sim_radSourcePeak
        fwhm = sim_radSourceFWHM
        sigm = fwhm / (2.*sqrt(2.*log(2.)))
        trad = (tmax-tmin)*exp(-(stime-peak)**2/(2.*sigm**2)) + tmin
     end select

     call RadTrans_mgdUFromT(trad,urad)
     do f=1, 2*NDIM
        if (sim_mgdDomainBC(f) == DIRICHLET) then
           do n=1, nG
              call RadTrans_mgdSetBc(ig=n, f=f, bcType=DIRICHLET, bcValue=urad(n))
           end do
        end if
     end do
  end if

  return

end subroutine Simulation_adjustEvolution

