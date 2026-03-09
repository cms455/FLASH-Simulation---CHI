
module MagneticResistivity_data

  ! Use individual model data modules
  !   N.b. - stub implementations used unless model is required via config
  use res_constant_data
  use res_spitzerhighz_data
  use res_davieswen_data
  use res_multitype_data
  use res_vacuum_data
  
  implicit none

#include "constants.h"
#include "Flash.h"

  integer, save :: res_meshMe
  
  ! Storage for some physical constants:
  real, save :: res_mele       ! Electron mass (grams)
  real, save :: res_qele       ! Proton charge (esu)
  real, save :: res_navo       ! Avogadros number
  real, save :: res_speedlt    ! Speed of light (cm/s)
  real, save :: res_boltz      ! Boltzmann's constant (ergs/K)
  real, save :: res_ieTimeCoef ! Ion/electron equilibration time coefficient
  real, save :: res_coef       ! Resistivity scaling coefficient

  character(4), save :: res_unit ! Unit system

  ! Multiplier
  
  ! Floors and ceilings
  real, save :: res_maxRes     ! Ceiling value

  ! Vacuum flags
  logical, save :: res_useVac
  character(len=MAX_STRING_LENGTH), save :: res_vacSpec    ! species for which cells are treated as vacuum
  integer, save :: res_vacSpecVar          ! species index in UNK array for which cells are treated as vacuum
  real, save :: res_vacDens    ! density at which cells are treated as vacuum
  real, save :: res_vacFrac    ! mass fraction at which cells are treated as vacuum
  real, save :: res_vacRes     ! vacuum resistivity added to total
  real, save :: res_maxZ       ! maximum ionization for single species


  integer, save :: res_resistivitySolver

  logical, save :: res_onlySHZ

#ifdef RES_UNITTEST
  real, save :: res_z
  real, save :: res_chi
#endif

  
end module MagneticResistivity_data
