!!****if* source/numericalTools/RungeKutta/RungeKuttaMain/Implicit/RungeKutta_data
!!
!! NAME
!!
!!  RungeKutta_data
!!
!! SYNOPSIS
!!
!!  use RungeKutta_data
!!  
!! DESCRIPTION
!!
!!  Data module for implicit RungeKutta ODE integration
!!  ---------------------------------------------------
!!   
!!   Legend: (P) means data that is set as (P)arameters
!!           (G) means data that is (G)et from other units (driver, physical constants, etc ...)
!!           (R) means data that is supplied as input through (R)untime parameters
!!           (C) means data that is (C)alculated internally by the Runge Kutta code
!!           (I) means data that is (I)nitialized internally by the Runge Kutta code
!!
!!   rk_a                            (C) : Pointers for a(i,j)
!!   rk_aTableauGaussLeg34           (I) : Stores a(i,j) for the Gauss Legendre 3(4) method
!!   rk_aTableauGaussLeg56           (I) : Stores a(i,j) for the Gauss Legendre 5(6) method
!!   rk_b                            (C) : Pointers for b(i), b*(i)
!!   rk_bTableauGaussLeg34           (I) : Stores b(i), b*(i) for the Gauss Legendre 3(4) method
!!   rk_bTableauGaussLeg56           (I) : Stores b(i), b*(i) for the Gauss Legendre 5(6) method
!!   rk_c                            (C) : Pointers for c(i)
!!   rk_cTableauGaussLeg34           (I) : Stores c(i) for the Gauss Legendre 3(4) method
!!   rk_cTableauGaussLeg56           (I) : Stores c(i) for the Gauss Legendre 5(6) method
!!   rk_computationalEps           (C,I) : Computational epsilon value (1. + [value < compEps] = 1.)
!!   rk_cubeRootMacheps            (C,I) : Cube root of the machine epsilon value
!!   rk_function                     (C) : NS-dimensional vector to be used to store intermediate data
!!   rk_Jacobi                       (C) : NS x NS matrix to store 1st order derivative data
!!   rk_kVectors                     (C) : Stores the intermediate k vectors
!!   rk_machepsAmplificationFactor   (R) : This x the machine epsilon value = computational epsilon value
!!   rk_maxButcherTableauDimension   (P) : Maximum size of the implicit (n x n) Butcher tableau
!!   rk_maxNumberDependentVariables  (P) : Maximum number of dependent variables
!!   rk_maxNS                        (P) : Maximum size of the implicit Runge Kutta methods
!!   rk_stepSizeConfinementFactor    (R) : Reduction factor for step size reduction for confined RK runs
!!   rk_stepSizeSafetyFactor         (R) : Build in safety factor for new step size estimate
!!
!! NOTES
!!
!!  1) The maximum number of variables and Butcher tableaus that the Runge-Kutta can
!!     handle is 'hardwired' as parameters. This is done in order to create threadsave
!!     working arrays and pointers for possible multithreaded applications. The attribute
!!     'threadprivate' is only allowed on arrays that have NOT been allocated right
!!     before a multithreaded region opens up. Hence these arrays must not be allocated
!!     during initialization of the Runge-Kutta unit. An allocation/deallocation pair
!!     for each Runge-Kutta step is prohibitive due to performance reasons.
!!
!!***

Module RungeKutta_data

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, parameter :: rk_maxButcherTableauDimension  = 3
  integer, parameter :: rk_maxNumberDependentVariables = 20
  integer, parameter :: rk_maxNS = rk_maxNumberDependentVariables * rk_maxButcherTableauDimension

  real, save :: rk_computationalEps
  real, save :: rk_cubeRootMacheps
  real, save :: rk_machepsAmplificationFactor
  real, save :: rk_stepSizeConfinementFactor
  real, save :: rk_stepSizeSafetyFactor

  real, target, save :: rk_aTableauGaussLeg34 (1:2,1:2)
  real, target, save :: rk_aTableauGaussLeg56 (1:3,1:3)

  real, target, save :: rk_bTableauGaussLeg34 (1:2,1:2)
  real, target, save :: rk_bTableauGaussLeg56 (1:3,1:2)

  real, target, save :: rk_cTableauGaussLeg34 (1:2)
  real, target, save :: rk_cTableauGaussLeg56 (1:3)

  real, pointer :: rk_c (:)
  real, pointer :: rk_b (:,:)
  real, pointer :: rk_a (:,:)

  real, save :: rk_function  (1:rk_maxNS)
  real, save :: rk_Jacobi    (1:rk_maxNS,1:rk_maxNS)
  real, save :: rk_kVectors  (1:rk_maxNumberDependentVariables,1:rk_maxButcherTableauDimension)

  !$omp threadprivate (rk_a, rk_b, rk_c, rk_function, rk_kVectors, rk_Jacobi)

end Module RungeKutta_data
