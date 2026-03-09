!!****f* source/physics/materialProperties/MagneticResistivity/Multitype/res_multitype_init
!!
!! NAME
!!  res_multitype_init
!!
!! SYNOPSIS
!!  res_multitype_init()
!!                            
!!
!! DESCRIPTION
!!  Initialize multitype resistivity model
!!
!! ARGUMENTS
!!
!!
!!***

subroutine res_multitype_init()

  use MagneticResistivity_data, ONLY: res_mt_materialModel
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  
  implicit none
#include "constants.h"
#include "Flash.h"
#include "magres.h"
  character (len = MAX_STRING_LENGTH) :: matModel

  call RuntimeParameters_get('res_mt_materialModel', matModel)
  matModel = adjustl(matModel)
  select case(matModel)
  case("Constant")
     res_mt_materialModel = CONSTANT
  case("SpitzerHighZ")
     res_mt_materialModel = SPITZERHIGHZ
  case("DaviesWen")
     res_mt_materialModel = DAVIESWEN
  case DEFAULT
     call Driver_abortFlash("[res_multitype] ERROR: res_mt_materialModel not recognized")
  end select

end subroutine res_multitype_init
