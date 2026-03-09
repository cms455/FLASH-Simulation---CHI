!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/DaviesWen/res_davieswen_data
!!
!! NAME
!!
!!  res_davieswen_data
!!
!! SYNOPSIS
!!
!!  use res_davieswen_data
!!
!! DESCRIPTION
!!
!!  Stores the local data for the DaviesWen MagneticResistivity implementation.
!!
!!
!!***

Module res_davieswen_data

  implicit none

#include "Flash.h"

  ! Storage for some physical constants:
  real, save :: res_dw_mele       ! Electron mass (grams)
  real, save :: res_dw_qele       ! Proton charge (esu)
  real, save :: res_dw_navo       ! Avogadros number
  real, save :: res_dw_speedlt    ! Speed of light (cm/s)

  logical, save :: res_dw_addAnomRes          ! switch to add anomalous resistivity to classic calculation
  real   , save :: res_dw_anomCoef               ! coefficient for anomalous resistivity

#ifdef RES_UNITTEST
  real, save :: res_dw_z
  real, save :: res_dw_chi
#endif

end Module res_davieswen_data
