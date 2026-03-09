!!****if* source/physics/RadTrans/RadTransMain/MGD/RadTrans_mgdUFromT
!!
!!  NAME 
!!
!!  RadTrans_mgdUFromT
!!
!!  SYNOPSIS
!!
!!  call RadTrans_mgdUFromT( real(IN)    :: trad,
!!                           real(INOUT)   :: urad(:))
!!
!!  DESCRIPTION 
!!
!!  This routine uses a radiation temperature to get the group
!!  radiation energy densities for all of the groups owned by this
!!  process. It also gets the total radiation energy density.
!!
!!  This routine was created to make it easy to initialize the group
!!  energies from a temperature for a Dirichlet BC in Simulation_init.
!!
!!  ARGUMENTS
!!
!!    trad       : The radiation temperature (K)
!!    urad       : Radiation energy densities for each group (erg/cc)
!!***
subroutine RadTrans_mgdUFromT(trad, urad)
  use RadTrans_data, ONLY: rt_boltz, rt_speedlt, rt_radconst, rt_acrossMe, &
       rt_meshCopyCount, rt_useRadTrans
  use rt_data, ONLY: rt_mgdNumGroups
  
  use RadTrans_interface, ONLY: RadTrans_mgdGetBound, RadTrans_planckInt
  use Driver_interface, ONLY : Driver_abortFlash
  implicit none

#include "constants.h"
#include "Flash.h"

  ! Arguments:
  real,    intent(in) :: trad
  real, dimension(:), intent(inout) :: urad

  ! Local Variables:
  integer :: n        ! Loop counter for number of groups
  integer :: g        ! The group number
  integer :: ig       ! The group unk index
  real    :: eg       ! energy for group boundary g
  real    :: egp1     ! energy for group boundary g+1
  real    :: xg       ! h nu/k Te for group boundary g
  real    :: xgp1     ! h nu/k Te for group boundary g+1
  real    :: pxg      ! Planck integral for group boundary g
  real    :: pxgp1    ! Planck integral for group boundary g+1
  real    :: urad_tot ! Total radiation energy density (ergs/cc)

  ! Physical constants:
  real :: C  ! Speed of light [cm/s]
  real :: A  ! Radiation constant [ergs/cm^3/K^4]
  real :: KB ! Boltzmann constant [ergs/K]  

  if(.not. rt_useRadTrans) then 
     return 
  end if

  !if (size(urad) > rt_mgdNumGroups) then
  !   call Driver_abortFlash("RadTrans_getUFromT Error: trying to get energies for more groups than exist")
  !end if

  KB = rt_boltz
  C  = rt_speedlt
  A  = rt_radconst

  urad_tot = 0.0
  do n = 1, NONREP_NLOCS(rt_acrossMe, rt_meshCopyCount, rt_mgdNumGroups)
     ! Get the group number for this group:
     g = NONREP_LOC2GLOB(n, rt_acrossMe, rt_meshCopyCount)
     ig = MGDR_NONREP_LOC2UNK(n)

     call RadTrans_mgdGetBound(g, eg)
     call RadTrans_mgdGetBound(g+1, egp1)
     xg   = eg / (KB*trad)
     xgp1 = egp1 / (KB*trad)
     call RadTrans_planckInt(xg, pxg)
     call RadTrans_planckInt(xgp1, pxgp1)
     pxg = pxg * 15.0/PI**4
     pxgp1 = pxgp1 * 15.0/PI**4

     urad(g) = A * trad**4 * (pxgp1 - pxg)

     urad_tot = urad_tot + urad(g)
  end do

  return

end subroutine RadTrans_mgdUFromT
