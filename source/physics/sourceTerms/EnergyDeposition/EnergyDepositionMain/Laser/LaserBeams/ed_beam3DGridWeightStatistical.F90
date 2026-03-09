!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserBeams/ed_beam3DGridWeightStatistical
!!
!! NAME
!!
!!  ed_beam3DGridWeightStatistical
!!
!! SYNOPSIS
!!
!!  call ed_beam3DGridWeightStatistical (integer,           intent (in)  :: beam,
!!                                       real,              intent (in)  :: semiAxisMajor,
!!                                       real,              intent (in)  :: semiAxisMinor,
!!                                       character (len=*), intent (in)  :: crossSectionFunctionType,
!!                                       real,              intent (in)  :: gaussianExponent,
!!                                       real,              intent (in)  :: gaussianRadiusMajor,
!!                                       real,              intent (in)  :: gaussianRadiusMinor,
!!                                       real,              intent (in)  :: gaussianCenterMajor,
!!                                       real,              intent (in)  :: gaussianCenterMinor,
!!                                       integer,           intent (in)  :: seed,
!!                                       integer,           intent (in)  :: totalGridPoints,
!!                                       real,              intent (out) :: gridWeight)
!!
!! DESCRIPTION
!!
!!  Calculates the weight for the 3D beam statistical grid, which is defined as the sum of the
!!  individual statistical grid point weights. The statistical grid must have been set up for the
!!  grid points to be ready for retrieval. If the number of grid points processed mismatches the
!!  total number of grid points of the beam grid, the program is aborted with a message.
!!
!! ARGUMENTS
!!
!!  beam                     : the 3D beam ID
!!  semiAxisMajor            : the elliptical major semiaxis of the 3D beam
!!  semiAxisMinor            : the elliptical minor semiaxis of the 3D beam 
!!  crossSectionFunctionType : the cross section function type defining the grid point weigths
!!  gaussianExponent         : the gaussian exponent
!!  gaussianRadiusMajor      : the gaussian radius along the major semiaxis
!!  gaussianRadiusMinor      : the gaussian radius along the minor semiaxis
!!  gaussianCenterMajor      : the gaussian center location along the major semiaxis
!!  gaussianCenterMinor      : the gaussian center location along the minor semiaxis
!!  seed                     : the seed value defining the statistical grid (random number sequence)
!!  totalGridPoints          : the total number of grid points of the beam grid
!!  gridWeight               : the value of the grid weight
!!
!! NOTES
!!
!!***

subroutine ed_beam3DGridWeightStatistical (beam,                             &
                                           semiAxisMajor,                    &
                                           semiAxisMinor,                    &
                                           crossSectionFunctionType,         &
                                           gaussianExponent,                 &
                                           gaussianRadiusMajor,              &
                                           gaussianRadiusMinor,              &
                                           gaussianCenterMajor,              &
                                           gaussianCenterMinor,              &
                                           seed,                             &
                                           totalGridPoints,                  &
                                                                  gridWeight )

  use Driver_interface,             ONLY : Driver_abortFlash
  use EnergyDeposition_data,        ONLY : ed_beams
  use ed_interface,                 ONLY : ed_beam3DGridPointsStatistical
  use ed_beamCrossSectionFunctions, ONLY : ed_beamCrossSectionWeight

  implicit none

#include "EnergyDeposition.h"

  integer,           intent (in)  :: beam
  real,              intent (in)  :: semiAxisMajor
  real,              intent (in)  :: semiAxisMinor
  character (len=*), intent (in)  :: crossSectionFunctionType
  real,              intent (in)  :: gaussianExponent
  real,              intent (in)  :: gaussianRadiusMajor
  real,              intent (in)  :: gaussianRadiusMinor
  real,              intent (in)  :: gaussianCenterMajor
  real,              intent (in)  :: gaussianCenterMinor
  integer,           intent (in)  :: seed
  integer,           intent (in)  :: totalGridPoints
  real,              intent (out) :: gridWeight

  logical :: moreGridPoints
  logical :: noRadialContraction
  logical :: startGrid

  integer :: maxGridPoints
  integer :: n
  integer :: nGridPoints
  integer :: usedGridPoints

  real    :: radial3DcenterX, radial3DcenterY, radial3DtiltingFactor
  real    :: weightCrossSection, weightContraction
  real    :: x,y

  real, allocatable :: xGrid (:)
  real, allocatable :: yGrid (:)
!
!
!     ...Calculate the grid weight.
!
!
  gridWeight     =  0.0

  startGrid      = .true.
  moreGridPoints = .true.
  usedGridPoints =  0
  maxGridPoints  =  BEAM_GRID_ARRAYSIZE

  allocate (xGrid (1:maxGridPoints))
  allocate (yGrid (1:maxGridPoints))

  do while (moreGridPoints)

     call ed_beam3DGridPointsStatistical (beam,                          &
                                          semiAxisMajor,                 &
                                          semiAxisMinor,                 &
                                          seed,                          &
                                          totalGridPoints,               &
                                          startGrid,                     &
                                          maxGridPoints,                 &
                                                         moreGridPoints, &
                                                         nGridPoints,    &
                                                         xGrid,          &
                                                         yGrid           )

     noRadialContraction = .not. ed_beams (beam) % radial3Dcontraction

     if (noRadialContraction) then

         do n = 1, nGridPoints
            x = xGrid (n)
            y = yGrid (n)

            weightCrossSection = ed_beamCrossSectionWeight (crossSectionFunctionType, &
                                                            x  = x,                   &
                                                            y  = y,                   &
                                                            Cx = gaussianCenterMajor, &
                                                            Cy = gaussianCenterMinor, &
                                                            Rx = gaussianRadiusMajor, &
                                                            Ry = gaussianRadiusMinor, &
                                                            P  = gaussianExponent     )
            gridWeight = gridWeight + weightCrossSection
         end do

     else

         radial3DcenterX       = ed_beams (beam) % radial3DcenterX
         radial3DcenterY       = ed_beams (beam) % radial3DcenterY
         radial3DtiltingFactor = ed_beams (beam) % radial3DtiltingFactor

         do n = 1, nGridPoints
            x = xGrid (n)
            y = yGrid (n)

            weightCrossSection = ed_beamCrossSectionWeight (crossSectionFunctionType, &
                                                            x  = x,                   &
                                                            y  = y,                   &
                                                            Cx = gaussianCenterMajor, &
                                                            Cy = gaussianCenterMinor, &
                                                            Rx = gaussianRadiusMajor, &
                                                            Ry = gaussianRadiusMinor, &
                                                            P  = gaussianExponent     )

            weightContraction  = ed_beamCrossSectionWeight ('radialweighted2D',        &
                                                            x  = x,                    &
                                                            y  = y,                    &
                                                            Cx = radial3DcenterX,      &
                                                            Cy = radial3DcenterY,      &
                                                            P  = radial3DtiltingFactor )

            gridWeight = gridWeight + weightCrossSection * weightContraction
         end do

     end if

     usedGridPoints = usedGridPoints + nGridPoints

  end do

  if (usedGridPoints /= totalGridPoints) then
      call Driver_abortFlash ("ed_beam3DGridWeightStatistical: # of used and total grid points mismatch !")
  end if

  deallocate (xGrid)
  deallocate (yGrid)
!
!
!     ...Ready!
!
!
  return
end subroutine ed_beam3DGridWeightStatistical
