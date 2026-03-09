!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserBeams/ed_beam3DGridPointsStatistical
!!
!! NAME
!!
!!  ed_beam3DGridPointsStatistical
!!
!! SYNOPSIS
!!
!!  call ed_beam3DGridPointsStatistical (integer, intent (in)    :: beam,
!!                                       real,    intent (in)    :: semiAxisMajor,
!!                                       real,    intent (in)    :: semiAxisMinor,
!!                                       real,    intent (in)    :: seed,
!!                                       integer, intent (in)    :: targetTotalGridPoints,
!!                                       logical, intent (inout) :: startGrid,
!!                                       integer, intent (in)    :: maxGridPoints,
!!                                       logical, intent (out)   :: moreGridPoints,
!!                                       integer, intent (out)   :: nGridPoints,
!!                                       real,    intent (out)   :: xGrid (1:maxGridPoints),
!!                                       real,    intent (out)   :: yGrid (1:maxGridPoints))
!!
!! DESCRIPTION
!!
!!  Returns a collection of statistical grid points for a 3D beam. The statistical grid has
!!  to be set up beforehand to be able to use this routine. The total number of statistical
!!  grid points of the statistical grid is cut into several equally sized arrays, each of which
!!  is returned consecutively by a call to this routine.
!!
!! ARGUMENTS
!!
!!  beam                  : the 3D beam ID
!!  semiAxisMajor         : the elliptical major semiaxis of the 3D beam
!!  semiAxisMinor         : the elliptical minor semiaxis of the 3D beam
!!  seed                  : the seed value defining the statistical grid (random number sequence)
!!  targetTotalGridPoints : the complete number of grid points wanted
!!  startGrid             : if true, the grid points will start from the beginning 
!!  maxGridPoints         : the maximum number of grid points that can be returned
!!  moreGridPoints        : if true, more grid points are expected
!!  nGridPoints           : the actual number of grid points returned
!!  xGrid                 : the major semiaxis based coordinates of the grid points
!!  yGrid                 : the minor semiaxis based coordinates of the grid points
!!
!! NOTES
!!
!!  The current algorithm uses the arrays reserved for the final grid points for harvesting
!!  the random numbers needed. Since some of these numbers lay not within the ellipsoidal grid,
!!  the number of accepted grid points per random number harvesting step is always approximately
!!  pi/4 or 3/4 less than the maximum number of random points harvested. In order for this
!!  procedure to be efficient in collecting all the grid points, the size of the grid arrays
!!  should not be too small.
!!
!!  Needs the random number generator as provided in the FLASH untilities directory.
!!
!!***

subroutine ed_beam3DGridPointsStatistical (beam,                               &
                                           semiAxisMajor,                      &
                                           semiAxisMinor,                      &
                                           seed,                               &
                                           targetTotalGridPoints,              &
                                           startGrid,                          &
                                           maxGridPoints,                      &
                                                               moreGridPoints, &
                                                               nGridPoints,    &
                                                               xGrid,          &
                                                               yGrid           )

  use Driver_interface,      ONLY : Driver_abortFlash
  use EnergyDeposition_data, ONLY : ed_beams
  use ut_randomInterface,    ONLY : ut_randomNumber, &
                                    ut_randomSeed

  implicit none

  integer, intent (in)    :: beam
  real,    intent (in)    :: semiAxisMajor
  real,    intent (in)    :: semiAxisMinor
  integer, intent (in)    :: seed
  integer, intent (in)    :: targetTotalGridPoints
  logical, intent (inout) :: startGrid
  integer, intent (in)    :: maxGridPoints
  logical, intent (out)   :: moreGridPoints
  integer, intent (out)   :: nGridPoints
  real,    intent (out)   :: xGrid (1:maxGridPoints)
  real,    intent (out)   :: yGrid (1:maxGridPoints)

  logical       :: fullGrid
  logical       :: inGrid
  logical       :: noRadialContraction

  integer, save :: collectedGridPoints     ! save for next call
  integer       :: p
  integer       :: seedArraySize

  real          :: a, b, f, n, t, x, y
  real          :: ainv, binv, Rinv
  real          :: C, Cx, Cy
  real          :: na
  real          :: notUsed
  real          :: PC
  real          :: xa, yb
  real          :: xC, yC

  integer, allocatable :: seedArray (:)
!
!
!     ...If requested, start the statistical grid points using the seed value.
!
!
  if (startGrid) then

      call ut_randomSeed    (ut_size = seedArraySize) ! get compiler dependent seed array size
      allocate (seedArray   (1:seedArraySize))        ! allocate properly sized seed array
      seedArray (:) = seed                            ! set the seed array
      call ut_randomSeed    (ut_put  = seedArray)     ! same seed values ensure the same sequence of random #'s
      call ut_randomNumber  (notUsed)                 ! for consecutive seeds -> 1st random # almost identical 
      deallocate (seedArray)                          ! deallocate the seed array

      collectedGridPoints = 0 
      startGrid = .false.
  end if
!
!
!     ...Retrieve the current array of grid points.
!
!
  call random_number (xGrid)   ! get as many random numbers for x-coordinate as possible
  call random_number (yGrid)   ! get as many random numbers for y-coordinate as possible

  noRadialContraction = .not. ed_beams (beam) % radial3Dcontraction
!
!
!     ...Retrieve a simple non-contracted grid.
!
!
  if (noRadialContraction) then

      nGridPoints = 0

      do p = 1,maxGridPoints

         x = xGrid (p)                     ! random number between [0,1]
         y = yGrid (p)                     ! random number between [0,1]
         x = x + x - 1.0                   ! shift to random number between [-1,1]
         y = y + y - 1.0                   ! shift to random number between [-1,1]
         inGrid = (x * x + y * y <= 1.0)   ! check, if in elliptical grid

         if (inGrid) then

             nGridPoints = nGridPoints + 1
             xGrid (nGridPoints) = x
             yGrid (nGridPoints) = y
             collectedGridPoints = collectedGridPoints + 1

             fullGrid = (collectedGridPoints == targetTotalGridPoints)

             if (fullGrid) then
                 xGrid (1:nGridPoints) = semiAxisMajor * xGrid (1:nGridPoints)
                 yGrid (1:nGridPoints) = semiAxisMinor * yGrid (1:nGridPoints)
                 moreGridPoints = .false.
                 return
             end if
         end if
      end do

      if (nGridPoints > 0) then
          xGrid (1:nGridPoints) = semiAxisMajor * xGrid (1:nGridPoints)
          yGrid (1:nGridPoints) = semiAxisMinor * yGrid (1:nGridPoints)
      end if

      moreGridPoints = .true.

  else
!
!
!     ...Retrieve a radially contracted grid.
!
!
      Cx = ed_beams (beam) % radial3DcenterX
      Cy = ed_beams (beam) % radial3DcenterY
      t  = ed_beams (beam) % radial3DtiltingFactor
      a  = semiAxisMajor
      b  = semiAxisMinor
      C  = sqrt (Cx * Cx + Cy * Cy) / a

      if (C < 0.908592) then
          n = 0.5 * (C + 1.0 + sqrt (1.0 + 6.0 * C - 7.0 * C * C))
      else
          n =   (((14.38636 * C - 5.87737) * C - 4.59544) * C + 1.24434) &
              / (((11.74635 * C - 5.99668) * C - 2.92286) * C + 1.0)
      end if

      na   = n * a
      ainv = 1.0 / a
      binv = 1.0 / b
      Rinv = 1.0 / (a * (C + n))

      nGridPoints = 0

      do p = 1,maxGridPoints

         x  = xGrid (p)                              ! random number between [0,1]
         y  = yGrid (p)                              ! random number between [0,1]
         x  = na * (x + x - 1.0)                     ! shift to random number between [-na,+na]
         y  = na * (y + y - 1.0)                     ! shift to random number between [-na,+na]
         xC = x - Cx
         yC = y - Cy
         PC = sqrt (xC * xC + yC * yC)               ! distance of point to contraction center
         f  = t * (1.0 - PC * Rinv)                  ! contraction factor
         x  = x - f * xC                             ! radially contracted x coordinate
         y  = y - f * yC                             ! radially contracted y coordinate
         xa = x * ainv                               ! x in units of ellipse semiaxis major
         yb = y * binv                               ! y in units of ellipse semiaxis minor

         inGrid = (xa * xa + yb * yb <= 1.0)         ! check, if in elliptical grid

         if (inGrid) then

             nGridPoints = nGridPoints + 1
             xGrid (nGridPoints) = x
             yGrid (nGridPoints) = y
             collectedGridPoints = collectedGridPoints + 1

             fullGrid = (collectedGridPoints == targetTotalGridPoints)

             if (fullGrid) then
                 moreGridPoints = .false.
                 return
             end if
         end if
      end do

      moreGridPoints = .true.

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine ed_beam3DGridPointsStatistical
