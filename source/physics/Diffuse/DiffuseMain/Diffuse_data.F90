!!****if* source/physics/Diffuse/DiffuseMain/Diffuse_data
!!
!! NAME
!!
!!  Diffuse_data
!!
!! SYNOPSIS
!!  use Diffuse_data
!!
!! DESCRIPTION
!!
!!  Defines and stores the local data for Unit Diffuse. All the variables
!!  defined here are initialized in Diffuse_init() by calling 
!!  RuntimeParameters_get subroutine. These data variables are for 
!!  Unit Scope ->  Diffuse, and used by all three major diffuse subroutines,
!!  Diffuse_species(for mass diffuzivity), Diffuse_therm (for 
!!  thermal Conductivity), and Diffuse_visc (for viscosity).
!!  
!!***


Module Diffuse_data

  implicit none

#include "constants.h"

  integer, save :: diff_meshMe, diff_meshNumProcs, diff_meshComm
  logical, save :: useDiffuseTherm,useDiffuseVisc,useDiffuseMagneticResistivity,&
                   useDiffuseSpecies,useDiffuse
  logical, save :: useDiffuseComputeDtTherm,useDiffuseComputeDtVisc,useDiffuseComputeDtMagnetic,&
                   useDiffuseComputeDtSpecies
  logical, save :: diff_useEleCond
  logical, save :: diff_useIonCond
  logical, save :: diff_useCrossCond
  integer, save :: thermal_diff_method
  real,    save :: dt_diff_factor, diffusion_cutoff_density
  logical, save :: diff_geometricMeanDiff
  integer, save :: diff_geometry
  integer, save, dimension(MDIM) :: diff_dirGeom

  type diff_dbgContext_t
     integer :: component
     integer :: group
  end type diff_dbgContext_t

  ! Structure that holds context information on the current operation,
  ! for debugging
  type(diff_dbgContext_t), save :: diff_dbgContext

  real, save :: diff_scaleFactThermFlux
  real, save :: diff_singleSpeciesZ
  real, save :: diff_singleSpeciesA

  integer, save :: diff_eleFlMode ! Flux limiter mode for electrons
  integer, save :: diff_ionFlMode ! Flux limiter mode for ions
  integer, save :: diff_magFlMode ! Flux limiter mode for magnetic diffusion
  real, save :: diff_eleFlCoef ! Electron flux limiter coefficient
  real, save :: diff_ionFlCoef ! Ion flux limiter coefficient
  real, save :: diff_magFlCoef ! magnetic flux limiter coefficient

  ! Physical constants:
  real, save :: diff_asol ! Radiation constant
  real, save :: diff_mele ! Electron mass
  real, save :: diff_speedlt ! Speed of light
  real, save :: diff_boltz ! Boltzmann constant
  real, save :: diff_avo ! Avogadros number

  logical, save :: diff_anisoCondForEle = .FALSE.

  integer, save :: diff_resistivitySolver
  integer, save :: diff_resistivityForm
  integer,    save :: diff_resVar
  logical, save :: diff_useAnisoMagRes


  ! Viscosity variables (these are initialized in diff_viscInit)

  ! A generic parabolic PDE can be written as 
  ! A_i d/dt v_i = d_k B_ijkl d_l V_j + C_ij v_j + D_i
  ! (where d_j is the derivative in the j-th direction)
  ! and v_i is the i-th variable

  ! The coefficient arrays A_i and D_i and the matrix C_ij and vector B_ijkl can all be written as the product of
  ! entries pre-calculated and stored in solnvec - with numerical constants
  ! For instance, A_i =  solnvec(iFactorAVisc(i))   * FactorAVisc(i)
  ! For instance, C_ij = solnvec(iFactorCVisc(i,j)) * FactorCVisc(i,j)
  ! For instance, D_i =  solnvec(iFactorDVisc(i))   * FactorDVisc(i)

  !! For Dirichlet BC:
  real, save :: diff_elebcValues(2,6)
  real, save :: diff_ionbcValues(2,6)
  real, save :: diff_magbcValues(2,6,3)
  ! The B coefficients - or 'transport coefficients' need to be calculated (and reused) at zone boundaries 
  ! So there is an additional mapping between the transport coefficients (Wherever they appear in solnvec) 
  ! with some ordering in iFactorBVisc.

  ! So instead of B_ijkl = solnvec(            iFactorBVisc(i,j,k,l) ) * FactorBVisc(i,j,k,l)
  ! we have ----- B_ijkl = solnvec(iFactorBMap(iFactorBVisc(i,j,k,l))) * FactorBVisc(i,j,k,l)

  ! In addition we impose flux limiters such that each variable v_i has a maximum flux F_i
  ! B_ijkl d_l v_j < F_i 
  ! Where F_i (like B) requires an additional mapping
  ! F_i = solnvec(iFluxMapVisc(iFluxVisc)) * FluxVisc(i)

  ! The manner in which the flux of v_i (B_ijkl d_l v_j) approaches F_i is determined by modeVisc(i)

  
  integer, dimension(:),       allocatable :: iFactorAVisc    ! Stores indices into solnvec for LHS term (weighting factors)
  real,    dimension(:),       allocatable :: FactorAVisc     ! Constant coefficient for LHS term (weighting factor)
  real,    dimension(:,:,:),   allocatable :: FactorEVisc     ! Constant coefficients for transport/gradient terms involving geometric source terms
  real,    dimension(:,:,:),   allocatable :: FactorFVisc     ! Constant coefficients for transport/gradient terms involving geometric source terms

  integer, dimension(:,:,:,:), allocatable :: iFactorBVisc    ! Indices in iFactorBMapVisc for transport coefficients
  real,    dimension(:,:,:,:), allocatable :: FactorBVisc     ! Constant coefficients for transport/gradient terms
  integer, dimension(:),       allocatable :: iFactorBMapVisc ! Unique indices in solnvec for transport coefficients 
  integer, dimension(:,:),     allocatable :: iFactorCVisc    ! Indices in solnvec with inter variable coupling coefficients
  real,    dimension(:,:),     allocatable :: FactorCVisc     ! Constant coefficients for coupling coefficients
  integer, dimension(:),       allocatable :: iFactorDVisc    ! Indices in solnvec to map to
  real,    dimension(:),       allocatable :: FactorDVisc     ! Constant coefficient for each variable to multiply constant source
  integer, dimension(:),       allocatable :: iVarVisc        ! Stores indices into solnvec for variables to solve
  real,    dimension(:),       allocatable :: FluxVisc        ! Stores indices in iFluxMapVisc for each variable's maximum flux
  integer, dimension(:),       allocatable :: iFluxVisc       ! Stores indices in iFluxMapVisc for each variable's maximum flux
  integer, dimension(:),       allocatable :: iFluxMapVisc    ! Stores unique indices into solnvec
  integer, dimension(:),       allocatable :: modeVisc        ! Flux limiter mode to use for each variable  
  integer, dimension(:,:,:),   allocatable :: bcTypesVisc     ! Boundary condition flag
  real,    dimension(:,:,:),   allocatable :: bcValuesVisc    ! Value or slope at boundary - when using Neumann or Dirichlet BC's
  real :: thetaVisc = 1.0 !Implicitness of solve


  

end Module Diffuse_data
