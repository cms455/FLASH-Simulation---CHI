!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_parabolicPathLength3D
!!
!! NAME
!!
!!  thsc_parabolicPathLength3D
!!
!! SYNOPSIS
!!
!!  thsc_parabolicPathLength3D (real (in) :: vx,
!!                              real (in) :: vy,
!!                              real (in) :: vz,
!!                              real (in) :: ax,
!!                              real (in) :: ay,
!!                              real (in) :: az,
!!                              real (in) :: T)
!!
!! DESCRIPTION
!!
!!  This function calculates the 3D path length traveled by an object in a certain time
!!  under conditions of constant velocity and acceleration vector. This path length is not
!!  the distance between the initital point and the end point of travel, but rather the
!!  length of the total curve traveled by the object. This path is determined solely by
!!  the velocity and acceleration. The initial position of the object is irrelevant.
!!
!!  The path length L is calculated as an integral:
!!
!!                         T
!!                    L = int |a * t + v| dt
!!                         0
!!
!!  where |a*t+v| is the length of the vector a*t+v at time t. This leads to an integral
!!  involving a square root:
!!
!!                         T
!!                    L = int sqrt (|a|^2 t^2 + 2 a.v t + |v|^2) dt
!!                         0
!!
!!  whose general solution can be stated as:
!!
!!       L =    (1/2) |a*T+v|T
!!            + (1/2) |v|/|a| * cos * (|a*T+v|-|v|)
!!            + (1/2) |v|^2/|a| * (1 - cos^2) * Ln [1 + (|a*T+v|+|a|T-|v|) / (|v|(1 + cos))]
!!
!!  where
!!                 cos = a.v / |a||v|
!!
!!  Note, that the argument of the natural logarithm is always >= 1, because always
!!  |a*T+v|+|a|T-|v| >= 0 (triangle inequality) and also |v|(1 + cos) > 0 for cos.ne.-1
!!  and |v| > 0. The code below enforces the natural logarithm argument to be >= 1.
!!  Also it is made sure that the cos value is strictly in the range [-1,+1], even
!!  if its calculation due to roundoff errors happens to be slightly off this range.
!!
!!  Several special cases must be considered for computational stability reasons
!!  (E = machine epsilon -> 1.0 + E is different from 1.0):
!!
!!    1) |a|T >= 2|v|/E: In this case the acceleration term |a|T dominates over the
!!                       velocity term |v|, such that the maximum (when cos = 1) and
!!                       minimum (when cos = -1) first order correction of |v|T to
!!                       the distance |a|T^2/2 cannot be accomodated into the mantissa.
!!                       Hence in this case to within computational accuracy:
!!
!!                                L = |a|T^2/2
!!
!!    2) |a|T =< 2E|v|:  Here the velocity term |v| dominates over the acceleration
!!                       term |a|T^2/2, such that the maximum (when cos = 1) and
!!                       minimum (when cos = -1) first order correction of |a|T^2/2 to
!!                       the distance |v|T cannot be accomodated into the mantissa.
!!                       Hence in this case to within computational accuracy:
!!
!!                                L = |v|T
!!
!!    3) cos = 1:  The velocity and acceleration vector are colinear pointing
!!                 in the same direction. The distance is:
!!
!!                                L = |v|T + |a|T^2/2
!!
!!    4) cos = -1: The velocity and acceleration vector are colinear pointing
!!                 in the opposite direction. The distance depends on the size
!!                 of |a|T versus |v|:
!!
!!                  |v| >= |a|T   L = |v|T - |a|T^2/2
!!                  |v| =< |a|T   L = |a|T^2/2 - |v|T + |v|^2/|a|
!!
!!  Cases 1) to 4) are checked in that order and if not present, the general formula
!!  is used.
!!
!!  Algorithm:
!!  ---------
!!
!!  In order to avoid costly divisions, the fist two cases are actually checked as:
!!
!!            1) |a|T*E >= 2|v|   and   2) |a|T =< 2E*|v|
!!
!!  Note that evaluation of the distance requires as a minimum the evaluation of
!!  2 square roots (for calculating |v| and |a|) and an additional square root
!!  (for evaluation of |a*T+v|) and natural logarithm evaluation in cases where
!!  the general formula must be used.
!!
!! ARGUMENTS
!!
!!  vx : the object's x-component velocity
!!  vy : the object's y-component velocity
!!  vz : the object's z-component velocity
!!  ax : the object's x-component acceleration
!!  ay : the object's y-component acceleration
!!  az : the object's z-component acceleration
!!  T  : the object's travelling time
!!
!! NOTES
!!        
!!  none
!!
!!***

real function thsc_parabolicPathLength3D (vx,vy,vz,ax,ay,az,T)

  use ThomsonScattering_data, ONLY : thsc_unitRoundoff

  implicit none

  real, intent (in) :: vx,vy,vz
  real, intent (in) :: ax,ay,az
  real, intent (in) :: T

  real :: a,c,L,v,x,y,z
  real :: aT,aTv
!
!
!     ...Check the case present and calculate the 3D parabolic path length.
!
!
  v = sqrt (vx * vx + vy * vy + vz * vz)
  a = sqrt (ax * ax + ay * ay + az * az)

  aT = a * T

  if (aT <= thsc_unitRoundoff * (v + v)) then    ! this covers the case aT,v = 0 as well
      L = v * T
  else if (aT * thsc_unitRoundoff >= v + v) then
      L = 0.5 * aT * T
  else
      c = (vx * ax + vy * ay + vz * az) / (a * v)
      c = min ( 1.0,c)                           ! make sure the cosine is strictly
      c = max (-1.0,c)                           ! in the [-1,+1] range

      if (c == 1.0) then
          L = (v + 0.5 * aT) * T
      else if (c == -1.0) then
          if (v >= aT) then
              L = (v - 0.5 * aT) * T
          else
              L = (0.5 * aT - v) * T + v * v / a
          end if
      else
          x = ax * T + vx
          y = ay * T + vy
          z = az * T + vz
          aTv = sqrt (x * x + y * y + z * z)
          y = aTv - v
          z = 1.0 + (y + aT) / (v * (1.0 + c))
          z = max (1.0,z)                        ! make sure that Ln argument is >= 1
          z = v * (1.0 - c * c) * log (z)
          y = c * y
          L = 0.5 * (aTv * T + v * (y + z) / a)
      end if
  end if

  thsc_parabolicPathLength3D = L
!
!
!     ...Ready!
!
!
  return
end function thsc_parabolicPathLength3D
