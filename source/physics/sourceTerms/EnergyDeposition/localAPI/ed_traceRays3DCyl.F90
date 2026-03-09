!!****if* source/physics/sourceTerms/EnergyDeposition/localAPI/ed_traceRays3DCyl
!!
!! NAME
!!
!!  ed_traceRays3DCyl
!!
!! SYNOPSIS
!!
!!  call ed_traceRays3DCyl (real, intent (in) :: timeStep)
!!
!! DESCRIPTION
!!
!!  Processes all rays on the collection of blocks on the current processor for
!!  3D cylindrical geometries. On exit, each ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has been absorbed -> is nonexistent
!!          iii)  has reached the domain boundary and exited -> is nonexistent.
!!
!! ARGUMENTS
!!
!!  timeStep : Current timestep value
!!
!! NOTES
!!
!!  The use of threading is possible for tracing the rays through each block. 
!!  The block indices i,j,k are associated as follows:
!!
!!                    i -> radial part
!!                    j -> z-direction part
!!                    k -> angular part
!!
!!***

subroutine ed_traceRays3DCyl (timeStep)

  implicit none

  real, intent (in) :: timeStep

  return
end subroutine ed_traceRays3DCyl
