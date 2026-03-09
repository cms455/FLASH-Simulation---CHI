!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserRayTrace/CellAverage/ed_blockData3DCyl
!!
!! NAME
!!
!!  ed_blockData3DCyl
!!
!! SYNOPSIS
!!
!!  call ed_blockData3DCyl (integer (in) :: blockID,
!!                          integer (in) :: iminBlock,
!!                          integer (in) :: imaxBlock,
!!                          integer (in) :: jminBlock,
!!                          integer (in) :: jmaxBlock,
!!                          integer (in) :: kminBlock,
!!                          integer (in) :: kmaxBlock,
!!                          integer (in) :: iminData,
!!                          integer (in) :: imaxData,
!!                          integer (in) :: jminData,
!!                          integer (in) :: jmaxData,
!!                          integer (in) :: kminData,
!!                          integer (in) :: kmaxData,
!!                          integer (in) :: iminDerv,
!!                          integer (in) :: imaxDerv,
!!                          integer (in) :: jminDerv,
!!                          integer (in) :: jmaxDerv,
!!                          integer (in) :: kminDerv,
!!                          integer (in) :: kmaxDerv,
!!                          real    (in) :: deltaR,
!!                          real    (in) :: deltaZ,
!!                          real    (in) :: deltaP,
!!                          real    (in) :: deltaInvR,
!!                          real    (in) :: deltaInvZ,
!!                          real    (in) :: deltaInvP,
!!                          real    (in) :: blockData (:,:,:,:))
!!
!! DESCRIPTION
!!
!!  Computes cell data for one specific block for 3D cylindrical geometries. The block is
!!  specified through its number ID and the blockData array, which contains the needed data
!!  for the block. The following is computed and stored into specific arrays:
!!
!!     1) the cell Densities
!!     2) the cell Volumes
!!     3) the cell Zbar values
!!     4) the cell center Nele (electron number density) values
!!     5) the cell center Tele (electron temperature) values
!!     6) the cell center gradients of Nele, using adjacent cell center Nele info
!!     7) the cell center gradients of Tele, using adjacent cell center Tele info
!!
!!  The necessary arrays for storage must have been allocated before calling this routine.
!!  No checks are done on the passed cell index limits. This is done before calling this
!!  routine.
!!
!! ARGUMENTS
!!
!!  blockID   : the block ID number
!!  iminBlock : minimum cell i-index limit defining the interior block
!!  imaxBlock : maximum cell i-index limit defining the interior block
!!  jminBlock : minimum cell j-index limit defining the interior block
!!  jmaxBlock : maximum cell j-index limit defining the interior block
!!  kminBlock : minimum cell k-index limit defining the interior block
!!  kmaxBlock : maximum cell k-index limit defining the interior block
!!  iminData  : minimum cell i-index limit needed for evaluating Nele and Tele values
!!  imaxData  : maximum cell i-index limit needed for evaluating Nele and Tele values
!!  jminData  : minimum cell j-index limit needed for evaluating Nele and Tele values
!!  jmaxData  : maximum cell j-index limit needed for evaluating Nele and Tele values
!!  kminData  : minimum cell k-index limit needed for evaluating Nele and Tele values
!!  kmaxData  : maximum cell k-index limit needed for evaluating Nele and Tele values
!!  iminDerv  : minimum cell i-index limit needed for evaluating gradients (derivatives) of Nele and Tele
!!  imaxDerv  : maximum cell i-index limit needed for evaluating gradients (derivatives) of Nele and Tele
!!  jminDerv  : minimum cell j-index limit needed for evaluating gradients (derivatives) of Nele and Tele
!!  jmaxDerv  : maximum cell j-index limit needed for evaluating gradients (derivatives) of Nele and Tele
!!  kminDerv  : minimum cell k-index limit needed for evaluating gradients (derivatives) of Nele and Tele
!!  kmaxDerv  : maximum cell k-index limit needed for evaluating gradients (derivatives) of Nele and Tele
!!  deltaR    : the cell's radial dimension
!!  deltaZ    : the cell's z-dimension
!!  deltaP    : the cell's angular phi-dimension
!!  deltaInvR : inverse of the cell's radial dimension
!!  deltaInvZ : inverse of the cell's z-dimension
!!  deltaInvP : inverse of the cell's amgular phi-dimension
!!  blockData : four-dimensional array containing the block data
!!
!! NOTES
!!
!!  The block indices i,j,k are associated as follows:
!!
!!                    i -> radial part
!!                    j -> z-direction part
!!                    k -> angular part
!!
!!***

subroutine ed_blockData3DCyl (blockID,                         &
                              iminBlock, imaxBlock,            &
                              jminBlock, jmaxBlock,            &
                              kminBlock, kmaxBlock,            &
                              iminData , imaxData,             &
                              jminData , jmaxData,             &
                              kminData , kmaxData,             &
                              iminDerv , imaxDerv,             &
                              jminDerv , jmaxDerv,             &
                              kminDerv , kmaxDerv,             &
                              deltaR   , deltaZ   , deltaP,    &
                              deltaInvR, deltaInvZ, deltaInvP, &
                              blockData                        )

  use Driver_interface,         ONLY : Driver_abortFlash

  use Eos_interface,            ONLY : Eos_getAbarZbar

  use Grid_interface,           ONLY : Grid_getSingleCellVol

  use ed_slopeLimiters,         ONLY : ed_mc

  use EnergyDeposition_data,    ONLY : ed_Avogadro,            &
                                       ed_cellDensity,         &
                                       ed_cellGradNele,        &
                                       ed_cellGradTele,        &
                                       ed_cellNele,            &
                                       ed_cellTele,            &
                                       ed_cellVolume,          &
                                       ed_cellZbar,            &
                                       ed_cellWallThickness,   &
                                       ed_computeGradNeleR,    &
                                       ed_computeGradNeleZ,    &
                                       ed_computeGradNeleP,    &
                                       ed_enforcePositiveNele, &
                                       ed_enforcePositiveTele, &
                                       ed_gradOrder

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockID
  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  integer, intent (in) :: kminBlock, kmaxBlock
  integer, intent (in) :: iminData , imaxData
  integer, intent (in) :: jminData , jmaxData
  integer, intent (in) :: kminData , kmaxData
  integer, intent (in) :: iminDerv , imaxDerv
  integer, intent (in) :: jminDerv , jmaxDerv
  integer, intent (in) :: kminDerv , kmaxDerv
  real,    intent (in) :: deltaR   , deltaZ   , deltaP
  real,    intent (in) :: deltaInvR, deltaInvZ, deltaInvP
  real,    intent (in) :: blockData (:,:,:,:)

  logical :: inBlock

  integer :: i,j,k

  real    :: abar, zbar
  real    :: cellDensity
  real    :: cellVolume
  real    :: DelLeftR,  DelLeftZ,  DelLeftP
  real    :: DelRightR, DelRightZ, DelRightP
  real    :: gradNeleR, gradNeleZ, gradNeleP
  real    :: gradTeleR, gradTeleZ, gradTeleP
  real    :: halfDeltaR, halfDeltaZ, halfDeltaP
  real    :: Nele, Tele
  real    :: maxDiff
  real    :: scalingFactor

  integer :: cellIndex (1:3)
!
!
!     ...Compute all needed cell quantities for the # of electrons.
!
!             In block cells: Density, Volume, Zbar and Nele.
!             In guard cells: Nele.
!
!
  do k = kminData,kmaxData
     do j = jminData,jmaxData
        do i = iminData,imaxData

           cellDensity = blockData (DENS_VAR,i,j,k)
           call Eos_getAbarZbar (blockData (:,i,j,k),    abar, zbar)

           ed_cellNele (i,j,k) = cellDensity * ed_Avogadro * zbar / abar

           inBlock =       (i >= iminBlock) &
                     .and. (i <= imaxBlock) &
                     .and. (j >= jminBlock) &
                     .and. (j <= jmaxBlock) &
                     .and. (k >= kminBlock) &
                     .and. (k <= kmaxBlock)

           if (inBlock) then

               cellIndex (1) = i
               cellIndex (2) = j
               cellIndex (3) = k

               call Grid_getSingleCellVol (blockID, EXTERIOR, cellIndex, cellVolume)

               ed_cellDensity (i,j,k) = cellDensity
               ed_cellVolume  (i,j,k) = cellVolume
               ed_cellZbar    (i,j,k) = zbar

           end if

        enddo
     enddo
  enddo
!
!
!     ...Compute all needed cell quantities for the electron temperature.
!
!             In guard cells: Tele.
!
!
  do k = kminData,kmaxData
     do j = jminData,jmaxData
        do i = iminData,imaxData
           ed_cellTele (i,j,k) = blockData (TELE_VAR,i,j,k)
        enddo
     enddo
  enddo
!
!
!     ...Next calculate the gradients. We must set the gradients for at least one extra layer
!        of guard cells (the rays are entering the block through a specific guard cell next
!        to the interior cell).
!
!
  if (ed_gradOrder == 1) then

      ed_cellGradNele (:,iminDerv:imaxDerv,jminDerv:jmaxDerv,kminDerv:kmaxDerv) = 0.0
      ed_cellGradTele (:,iminDerv:imaxDerv,jminDerv:jmaxDerv,kminDerv:kmaxDerv) = 0.0

  else if (ed_gradOrder == 2) then
!
!
!     ...2nd order 3D cylindrical radial component of electron number density gradient
!        (if requested). ed_mc is a slope limiting function. The units of the radial
!        electron number density gradient are: # electrons / cm^4.
!
!
      if (ed_computeGradNeleR) then
          do k = kminDerv,kmaxDerv
             do j = jminDerv,jmaxDerv
                do i = iminDerv,imaxDerv
                   DelLeftR  = ed_cellNele (i  ,j,k) - ed_cellNele (i-1,j,k)
                   DelRightR = ed_cellNele (i+1,j,k) - ed_cellNele (i  ,j,k)
                   ed_cellGradNele (1,i,j,k) = ed_mc (DelLeftR,DelRightR) * deltaInvR
                enddo
             enddo
          enddo
      else
          ed_cellGradNele (1,iminDerv:imaxDerv,jminDerv:jmaxDerv,kminDerv:kmaxDerv) = 0.0
      end if
!
!
!     ...2nd order 3D cylindrical z-component of electron number density gradient (if requested).
!        The units of the z-component electron number density gradient are: # electrons / cm^4.
!
!
      if (ed_computeGradNeleZ) then
          do k = kminDerv,kmaxDerv
             do j = jminDerv,jmaxDerv
                do i = iminDerv,imaxDerv
                   DelLeftZ  = ed_cellNele (i,j,  k) - ed_cellNele (i,j-1,k)
                   DelRightZ = ed_cellNele (i,j+1,k) - ed_cellNele (i,j  ,k)
                   ed_cellGradNele (2,i,j,k) = ed_mc (DelLeftZ,DelRightZ) * deltaInvZ
                enddo
             enddo
          enddo
      else
          ed_cellGradNele (2,iminDerv:imaxDerv,jminDerv:jmaxDerv,kminDerv:kmaxDerv) = 0.0
      end if
!
!
!     ...2nd order 3D cylindrical angular component of electron number density gradient
!        (if requested). The units of the angular electron number density gradient are:
!        # electrons / (rad cm^3).
!
!
      if (ed_computeGradNeleP) then
          do k = kminDerv,kmaxDerv
             do j = jminDerv,jmaxDerv
                do i = iminDerv,imaxDerv
                   DelLeftP  = ed_cellNele (i,j,k  ) - ed_cellNele (i,j,k-1)
                   DelRightP = ed_cellNele (i,j,k+1) - ed_cellNele (i,j,k  )
                   ed_cellGradNele (3,i,j,k) = ed_mc (DelLeftP,DelRightP) * deltaInvP
                enddo
             enddo
          enddo
      else
          ed_cellGradNele (3,iminDerv:imaxDerv,jminDerv:jmaxDerv,kminDerv:kmaxDerv) = 0.0
      end if
!
!
!     ...2nd order electron temperature gradient (all components). Units are: 1) for
!        the radial and z-component -> K/cm and 2) for the angular component -> K.
!
!
      do k = kminDerv,kmaxDerv
         do j = jminDerv,jmaxDerv
            do i = iminDerv,imaxDerv

               DelLeftR  = ed_cellTele (i  ,j  ,k  ) - ed_cellTele (i-1,j  ,k  )
               DelLeftZ  = ed_cellTele (i  ,j  ,k  ) - ed_cellTele (i  ,j-1,k  )
               DelLeftP  = ed_cellTele (i  ,j  ,k  ) - ed_cellTele (i  ,j  ,k-1)
               DelRightR = ed_cellTele (i+1,j  ,k  ) - ed_cellTele (i  ,j  ,k  )
               DelRightZ = ed_cellTele (i  ,j+1,k  ) - ed_cellTele (i  ,j  ,k  )
               DelRightP = ed_cellTele (i  ,j  ,k+1) - ed_cellTele (i  ,j  ,k  )
               ed_cellGradTele (1,i,j,k) = ed_mc (DelLeftR,DelRightR) * deltaInvR
               ed_cellGradTele (2,i,j,k) = ed_mc (DelLeftZ,DelRightZ) * deltaInvZ
               ed_cellGradTele (3,i,j,k) = ed_mc (DelLeftP,DelRightP) * deltaInvP
            enddo
         enddo
      enddo
!
!
!     ...If positive Nele needs to be enforced, do so now.
!
!
      if (ed_enforcePositiveNele) then

          halfDeltaR = 0.5 * (deltaR + ed_cellWallThickness)      ! to exclude tiny -ve Nele
          halfDeltaZ = 0.5 * (deltaZ + ed_cellWallThickness)      ! numbers due to rounding
          halfDeltaP = 0.5 * (deltaP + ed_cellWallThickness)      ! errors

          do k = kminDerv,kmaxDerv
             do j = jminDerv,jmaxDerv
                do i = iminDerv,imaxDerv
                   Nele      = ed_cellNele       (i,j,k)
                   gradNeleR = ed_cellGradNele (1,i,j,k)
                   gradNeleZ = ed_cellGradNele (2,i,j,k)
                   gradNeleP = ed_cellGradNele (3,i,j,k)
                   maxDiff   =   abs (gradNeleR) * halfDeltaR &
                               + abs (gradNeleZ) * halfDeltaZ &
                               + abs (gradNeleP) * halfDeltaP

                   if (maxDiff > Nele) then
                       scalingFactor = Nele / maxDiff
                       ed_cellGradNele (1:3,i,j,k) = scalingFactor * ed_cellGradNele (1:3,i,j,k)
                   end if

                enddo
             enddo
          enddo
      end if
!
!
!     ...Likewise, if positive Tele needs to be enforced.
!
!
      if (ed_enforcePositiveTele) then

          halfDeltaR = 0.5 * (deltaR + ed_cellWallThickness)      ! to exclude tiny -ve Tele
          halfDeltaZ = 0.5 * (deltaZ + ed_cellWallThickness)      ! numbers due to rounding
          halfDeltaP = 0.5 * (deltaP + ed_cellWallThickness)      ! errors

          do k = kminDerv,kmaxDerv
             do j = jminDerv,jmaxDerv
                do i = iminDerv,imaxDerv
                   Tele      = ed_cellTele       (i,j,k)
                   gradTeleR = ed_cellGradTele (1,i,j,k)
                   gradTeleZ = ed_cellGradTele (2,i,j,k)
                   gradTeleP = ed_cellGradTele (3,i,j,k)
                   maxDiff   =   abs (gradTeleR) * halfDeltaR &
                               + abs (gradTeleZ) * halfDeltaZ &
                               + abs (gradTeleP) * halfDeltaP

                   if (maxDiff > Tele) then
                       scalingFactor = Tele / maxDiff
                       ed_cellGradTele (1:3,i,j,k) = scalingFactor * ed_cellGradTele (1:3,i,j,k)
                   end if

                enddo
             enddo
          enddo
      end if

  else
      call Driver_abortFlash ("ed_blockData3DCyl: No code for gradient order > 2")
  endif
!
!
!     ...Ready!
!
!
  return
end subroutine ed_blockData3DCyl
