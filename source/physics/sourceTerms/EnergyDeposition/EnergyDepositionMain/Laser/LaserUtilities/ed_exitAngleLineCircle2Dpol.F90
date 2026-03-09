!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserUtilities/ed_exitAngleLineCircle2Dpol
!!
!! NAME
!!
!!  ed_exitAngleLineCircle2Dpol
!!
!! SYNOPSIS
!!
!!  ed_exitAngleLineCircle2Dpol (real (in) :: posP
!!                               real (in) :: dirR,
!!                               real (in) :: dirP)
!!
!! DESCRIPTION
!!
!!  This function determines the exit angle of an object crossing a circle at 2D polar
!!  angle posP and travelling in a straight line with 2D polar radial and tangential
!!  angular directions dirR and dirP. The exit angle is independent of the size of the
!!  circle and depends on the relation between the radial and tangential angular
!!  directions:
!!
!!
!!                                O       O    O
!!                               /       /    /    O
!!                              /       /    /    /
!!                             /   +  +/ +  /    /       O
!!                            / +     /    /+   /       /
!!                           /+      /    /   +/       /
!!                          +       /    /    / +     /
!!                         +       /    /    /   +   /
!!                        +       /    /    /     + /
!!                       /+  I   /    +----/------+/------R
!!                      / +     / II /    /       +
!!                     /   +   /    / III/       +
!!                    /     + /    /    /  IV   +
!!                   /       /+   /    /      +/
!!                  1       /   +/    /     + /
!!                         /    /  + /+  +   /
!!                        2    /    /       /
!!                            3    4       5
!!
!!
!!  In this picture, the object is travelling from O to 1,2,3,4 and 5, encompassing
!!  4 different regions I,II,II and IV (see below). All these five cases have
!!  different entry angles as well as radial and tangential angle directions. Case 3
!!  goes through the center of the circle and has dirP = 0. The exit angle P is given
!!  by the formula:
!!
!!              P  =  posP  +  arctan (2 * dirR * dirP / (dirR^2 - dirP^2)),
!!
!!  however, direct implementation of this formula is asking for trouble, due to
!!  the possibility of zero or near zero of the denominator inside the arctan.
!!  Division of both nominator and denominator by dirR^2 and dirP^2 gives, after
!!  using the arctan addition formula:
!!
!!           P  =  posP  +  2 * arctan (dirP / dirR)    using division by dirR^2
!!           P  =  posP  -  2 * arctan (dirR / dirP)    using division by dirP^2
!!
!!  which can be used depending on the size relations between dirR and dirP. We
!!  distinguish 4 line-circle crossing regions (see picture above):
!!
!!    Region   I:  dirR  <= 0            dirR/dirP ranges from 0 to -1
!!                 dirP  >  0        --> add 0 up to pi/2 radians
!!                |dirP| >= |dirR|       add: - 2 * arctan (dirR/dirP)
!!
!!    Region  II:  dirR  <  0            dirP/dirR ranges from -1 to 0
!!                 dirP  >= 0        --> add pi/2 up to pi radians
!!                |dirR| >= |dirP|       add: pi + 2 * arctan (dirP/dirR)
!!
!!    Region III:  dirR  <  0            dirP/dirR ranges from 0 to +1
!!                 dirP  <= 0        --> add pi up to 3pi/2 radians
!!                |dirR| >= |dirP|       add: pi + 2 * arctan (dirP/dirR)
!!
!!    Region IV:   dirR  <= 0            dirR/dirP ranges from +1 to 0
!!                 dirP  <  0        --> add 3pi/2 up to 2pi radians
!!                |dirP| >= |dirR|       add: 2 * (pi - arctan (dirR/dirP))
!!
!!
!! ARGUMENTS
!!
!!  posP : the objects initial angular position
!!  dirR : the objects radial direction
!!  dirP : the objects tangential angular direction
!!
!! NOTES
!!        
!!  1) If dirR >= 0, then the line does not cross the circle and the exit angle
!!     is set equal to the entry angle.
!!
!!  2) The exit angle returned is within the range [0 - 2pi]
!!
!!***

real function ed_exitAngleLineCircle2Dpol (posP, dirR, dirP)

  implicit none

#include "constants.h"

  real, intent (in) :: posP, dirR, dirP

  real :: P
  real, parameter :: twoPi = 2 * PI
!
!
!     ...Select the region and proceed.
!
!
  if (dirR < 0.0) then
      if (abs (dirP) >= abs (dirR)) then
          if (dirP > 0.0) then
              P = posP - 2 * atan (dirR / dirP)            ! region I
          else
              P = posP + 2 * (PI - atan (dirR / dirP))     ! region IV
          end if
      else
          P = posP + PI + 2 * atan (dirP / dirR)           ! region II and III
      end if
  else
      P = posP                                             ! line does not cross circle
  end if
!
!
!     ...Return the exit angle within range [0 - 2pi].
!
!
  if (P > twoPi) then
      ed_exitAngleLineCircle2Dpol = P - twoPi
  else
      ed_exitAngleLineCircle2Dpol = P
  end if
!
!
!     ...Ready!
!
!
  return
end function ed_exitAngleLineCircle2Dpol
