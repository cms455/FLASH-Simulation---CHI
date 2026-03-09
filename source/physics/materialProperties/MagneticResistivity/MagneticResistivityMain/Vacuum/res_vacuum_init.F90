!!****f* source/physics/materialProperties/MagneticResistivity/Vacuum/res_vacuum_init
!!
!! NAME
!!  res_vacuum_init
!!
!! SYNOPSIS
!!  res_vacuum_init()
!!                            
!!
!! DESCRIPTION
!!  Initialize vacuum resistivity model
!!
!! ARGUMENTS
!!
!!
!!***

subroutine res_vacuum_init()

  use MagneticResistivity_data, ONLY: res_vac_vacuumModel, &
       res_vacDensConducting, res_vacDensInsulating
  
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  
  implicit none

#include "constants.h"
#include "Flash.h"

  call RuntimeParameters_get('res_vacuumModel', res_vac_vacuumModel)
  res_vac_vacuumModel = adjustl(res_vac_vacuumModel)

  call RuntimeParameters_get('res_vacDens', res_vacDensConducting)
  call RuntimeParameters_get('res_vacDensInsulating', res_vacDensInsulating)

end subroutine res_vacuum_init
