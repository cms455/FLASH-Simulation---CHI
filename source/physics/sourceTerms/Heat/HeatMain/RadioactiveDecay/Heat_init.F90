!!****if* source/physics/sourceTerms/Heat/HeatMain/RadioactiveDecay/Heat_init
!!
!! NAME
!!  
!!  Heat_init
!!
!!
!! SYNOPSIS
!! 
!!  call Heat_init()
!!
!!  
!! DESCRIPTION
!!
!!  Perform various initializations (apart from the problem-dependent ones)
!!  for the heat module.
!!
!!
!! ARGUMENTS
!!
!!   
!!
!!***
subroutine Heat_init()

  use Heat_data, ONLY: ht_x0, ht_y0, ht_z0,&
       ht_stat, ht_q, ht_sig, ht_tstar, ht_t0, ht_tau, ht_tmin, &
       useHeat, ht_meshMe, ht_numProcs, ht_meshComm, &
       ht_iprimeVar, ht_depoVar, ht_heatAccumVar, ht_applyHeating

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use Driver_interface, ONLY : Driver_getMype,Driver_getNumProcs,Driver_getComm

  implicit none

#include "constants.h"
#include "Flash.h"

  ! Everybody should know theseb

  call Driver_getMype(MESH_COMM,ht_meshMe)
  call Driver_getNumProcs(MESH_COMM, ht_numProcs)
  call Driver_getComm(MESH_COMM, ht_meshComm)


  call RuntimeParameters_get("statheat", ht_stat)
  call RuntimeParameters_get("qheat", ht_q)
  call RuntimeParameters_get("x0heat", ht_x0)
  call RuntimeParameters_get("y0heat", ht_y0)
  call RuntimeParameters_get("z0heat", ht_z0)
  call RuntimeParameters_get("sigheat", ht_sig)
  call RuntimeParameters_get("tstar", ht_tstar)
  call RuntimeParameters_get("t0heat", ht_t0)
  call RuntimeParameters_get( "tau", ht_tau)
  call RuntimeParameters_get("theatmin", ht_tmin)
  call RuntimeParameters_get("useHeat",useHeat)
  call RuntimeParameters_get("ht_applyHeating",ht_applyHeating)
  if (.not. useHeat) then
     write(6,*)'WARNING:  You have included the Heat unit but have set '
     write(6,*)'   the runtime parameter useHeat to FALSE'
     write(6,*)'   No heating will occur but Heat_init will continue.'
  end if

#ifdef DEPO_VAR
  ht_depoVar = DEPO_VAR
#else
  ht_depoVar = -1
#endif

#ifdef IPRI_MSCALAR
  ht_iprimeVar = IPRI_MSCALAR
#else
  ht_iprimeVar = -1
#endif

#ifdef HTAC_MSCALAR
  ht_heatAccumVar = HTAC_MSCALAR
#else
  ht_heatAccumVar = -1
#endif


  return
end subroutine Heat_init
