subroutine MagneticResistivity_init

  use MagneticResistivity_data
  use res_interface, ONLY: res_constant_init, res_spitzerhighz_init, &
       res_davieswen_init, res_multitype_init, res_vacuum_init
  use Simulation_interface, ONLY: Simulation_mapStrToInt
  use RuntimeParameters_interface, ONLY: RuntimeParameters_get
  
  implicit none

#include "constants.h"
#include "Flash.h"
  
  ! Processor rank
  call Driver_getMype(MESH_COMM,res_meshMe)

  call RuntimeParameters_get("UnitSystem", res_unit)
  call RuntimeParameters_get("res_maxRes", res_maxRes)
  if (res_maxRes < 0.0) then
     res_maxRes = HUGE(res_maxRes) ! Disable ceiling if RP res_maxRes is given as a negative number
  end if

  call RuntimeParameters_get("res_vacSpec", res_vacSpec)
  call RuntimeParameters_get("res_vacDens", res_vacDens)
  call RuntimeParameters_get("res_vacFrac", res_vacFrac)
  call RuntimeParameters_get("res_vacRes", res_vacRes)
  call RuntimeParameters_get("res_useVac", res_useVac)
#ifdef SPECIES_SETUPVAR
  call Simulation_mapStrToInt(trim(res_vacSpec),res_vacSpecVar,MAPBLOCK_UNK)     
#else
  res_vacSpecVar = NONEXISTENT
#endif

  res_onlySHZ = .false.

  ! Individual model initializations
  !    These are stub implementations by default
  call res_constant_init()
  call res_spitzerhighz_init()
  call res_davieswen_init()
  call res_multitype_init()
  call res_vacuum_init()
  
end subroutine MagneticResistivity_init
