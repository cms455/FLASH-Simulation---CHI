!!****if* source/physics/sourceTerms/EnergyDeposition/localAPI/ed_time2FacesLinearPath1D
!!
!! NAME
!!
!!  ed_time2FacesLinearPath1D
!!
!! SYNOPSIS
!!
!!  ed_time2FacesLinearPath1D (real (in) :: pos,
!!                             real (in) :: vel,
!!                             real (in) :: minFace,
!!                             real (in) :: maxFace,
!!                             real (in) :: noFaceTime)
!!
!! DESCRIPTION
!!
!!  Given the position and velocity of an abstract object and the position of the minimum
!!  and maximum face in 1D, the function calculates the shortest time (excluding a zero time)
!!  the object needs to reach one of the two faces. The underlying path of the object is
!!  linear in nature:
!!
!!                         r (t) = r0 + v0 * t
!!
!!  where r0 and v0 are the objects position and velocity at time zero and r (t) is the
!!  position of the object at time t. If the object will never hit one of the two faces,
!!  the returned time is the so called 'no face' time, which has to be supplied by the caller.
!!  This enables a time handle for the calling routine in case it needs to check for successful
!!  face hits.
!!
!! ARGUMENTS
!!
!!  pos        : the object's position
!!  vel        : the object's velocity
!!  minFace    : minimum face position
!!  maxFace    : maximum face position
!!  noFaceTime : the 'no face' time (handle)
!!
!! NOTES
!!        
!!  1) No check is being performed for proper minFace and maxFace values (minFace =< maxFace).
!!
!!  2) The one face case (minFace = maxFace) is allowed and gives the correct hitting time.
!!
!!  3) The position of the object does not have to be between the two faces. It can be
!!     outside of the faces as well.
!!
!!***

real function ed_time2FacesLinearPath1D (pos, vel, minFace, maxFace, noFaceTime)

  implicit none

  real, intent (in) :: pos, vel
  real, intent (in) :: minFace, maxFace
  real, intent (in) :: noFaceTime

  ed_time2FacesLinearPath1D = 0.0

  return
end function ed_time2FacesLinearPath1D
