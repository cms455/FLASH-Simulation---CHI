!!****if* source/diagnostics/ProtonEmission/localAPI/pem_PoissonRandomNumber
!!
!! NAME
!!
!!  pem_PoissonRandomNumber
!!
!! SYNOPSIS
!!
!!  pem_PoissonRandomNumber (real (in) :: a)
!!
!! DESCRIPTION
!!
!!  Given the average number of integer events 'a', the function returns a random
!!  integer, such that when the functions is called many times a Poisson distribution
!!  of integer values is obtained with average 'a'. We distinguish 2 cases: 1) low
!!  a in the range [0-12] and 2) high a in the range > 12.
!!
!!  Procedure:
!!
!!  1) Low a in the range [0-12]. In these cases a direct algorithm is used due
!!     to Knuth:
!!
!!                   Set L = exp (-a), k = 0. and p = 1.
!!                   do while (p > L)
!!                      k = k + 1.
!!                      generate uniform random number u = [0,1]
!!                      p = p * u
!!                   end do
!!                   Poisson Random Number = k - 1.
!!
!!  2) High a > 12. Here we first approximate the Poisson distribution function
!!     PDF (a,k) = a^k e^(-a) / k! using Stirling's formula for k! for large k:
!!
!!               PDF (a,k) = 1 / sqrt (2*Pi*k) * (a/k)^k * e^(k-a)
!!
!!     We will use the rejection method using a rectangular area engulfing most
!!     of the PDF (a,k) bell. A close upper bound UB for PDF (a,k) can be given:
!!
!!                   UB = 1 / sqrt (2 * Pi * (a-1/2)) > PDF (a,k)
!!
!!     For the 2 side bounds SBL and SBU we look at the following PDF graph:
!!
!!
!!        UB |------------------------------------------------------                            
!!           |             | Rectangle   **             |
!!           |             |   Area     *  *            |
!!           |             |           *    *           |
!!           |             |          *      *          |
!!           |             |         *        *         |
!!           |             |        *          *        |
!!           |             |      *              *      |
!!           |             |   *      Area PDF      *   |
!!           |             *                            *
!!          ---------------|-------------|--------------|------------> k
!!                        a-b            a             a+b
!!                        SBL                          SBU
!!
!!
!!     If we want the rectangular area to be M times the PDF area, we use a little trick
!!     by assuming this to be equal to the total PDF area, which is = 1. The width of
!!     the rectangle is 2b and hence we require:
!!
!!                                       UB * 2b = M
!!
!!     In the code we chose M = 2 (this gives an average point rejection rate of 1/2),
!!     which gives for b:
!!
!!                              b = 1/UB = sqrt (2 * Pi * (a-1/2))
!!
!!     The maximum of PDF (a,k) occurs around k = a - 1/2, hence we will take our lower
!!     and upper side bounds as:
!!
!!                      SBL =   Floor (a) - Ceiling (b)
!!                      SBU = Ceiling (a) + Ceiling (b)
!!
!!     The uniform scale [0-1] is subdivided into SBU - SBL + 1 evenly spaced bins and
!!     the first a random uniform number is associated with the corresponding bin giving
!!     the random drawm integer k. A second random unifom number is drawn, multiplied by
!!     UB and the result checked, if it lies in the PDF area. If yes, accept current k
!!     value and return. If no, repeat the search for another randomly drawn k.
!!  
!! ARGUMENTS
!!
!!  a : the Poisson average number of integer events
!!
!! NOTES
!!        
!!  Evaluation of the large k rescaled (by sqrt (2*Pi)) PDF approximation
!!  1 / sqrt (k) * (a/k)^k * e^(k-a) is done transforming it into
!!  1 / sqrt (k) * [(a/k) * e^((k-a)/k)]^k to avoid over and underflows.
!!
!!  Needs the (seeded) random number generator as provided in the FLASH
!!  untilities directory. The random number generator has to be inititalized
!!  (seeded) in order to be able to use this routine.
!!
!!***

real function pem_PoissonRandomNumber (a)

  implicit none

  real, intent (in) :: a

  pem_PoissonRandomNumber = 0.0

  return
end function pem_PoissonRandomNumber
