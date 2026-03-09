!!****if* source/physics/sourceTerms/EnergyDeposition/localAPI/ed_createRays3DCyl
!!
!! NAME
!!
!!  ed_createRays3DCyl
!!
!! SYNOPSIS
!!
!!  call ed_createRays3DCyl (integer, intent (in) :: blockCount,
!!                           integer, intent (in) :: blockList (:),
!!                           real,    intent (in) :: timeStep,
!!                           real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates 3D cartesian rays and places them in their initial 3D blocks for 3D cylindrical
!!  geometries.
!!
!!  The 3D cylindrical domain is oriented with its z-direction along the global z-axis and
!!  its (r,phi) space along the global (x,y) plane. Global ray positions (x,y,z) and
!!  velocities (vx,vy,vz) get translated to 3D cylindrical positions (r,z,phi) and velocities
!!  (vr,vz,vphi) upon entering the 3D cylindrical domain. Note the order of (r,z,phi)
!!  corresponding to the computational 3D cylindrical axes (IAXIS,JAXIS,ZAXIS).
!!
!!  Since the global z-axis coincides with the 3D cylindrical domain z-axis, the radial position
!!  is defined as x^2 + y^2 from the 3D cylindrical domain center and the angular position is
!!  defined as the counterclockwise rotation angle (in radians) around the z-axis from the
!!  global x-axis.
!!
!!  On exit, all rays hitting the 3D cylindrical domain boundary have been generated for the
!!  current processor. Their 3D cylindrical block ID's are not ordered as the outer loop is over
!!  all beams.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : current timestep value
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!  Contains real function phiRad (x,y,r,delta), which calculates phi angle values in radians
!!  in the range [0,2pi] from an input x,y-coordinate pair and its corresponding radius r =x*x+y*y.
!!  In case r = 0, the tiny delta is used as radius to avoid NaN's.
!!
!!***

subroutine ed_createRays3DCyl (blockCount, blockList, timeStep, timeSimulation)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  return
end subroutine ed_createRays3DCyl
