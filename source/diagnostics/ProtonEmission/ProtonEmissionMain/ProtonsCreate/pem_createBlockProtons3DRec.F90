!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsCreate/pem_createBlockProtons3DRec
!!
!! NAME
!!
!!  pem_createBlockProtons3DRec
!!
!! SYNOPSIS
!!
!!  call pem_createBlockProtons3DRec (integer, intent (in)    :: blockID,
!!                                    integer, intent (in)    :: iminBlock,
!!                                    integer, intent (in)    :: imaxBlock,
!!                                    integer, intent (in)    :: jminBlock,
!!                                    integer, intent (in)    :: jmaxBlock,
!!                                    integer, intent (in)    :: kminBlock,
!!                                    integer, intent (in)    :: kmaxBlock,
!!                                    real   , intent (in)    :: timeStep,
!!                                    real   , intent (in)    :: cellVolume,
!!                                    logical, intent (in)    :: countOnly,
!!                                    real   , intent (inout) :: blockData (:,:,:,:),
!!                                    logical, intent (inout) :: blockIncomplete)
!!
!! DESCRIPTION
!!
!!  Creates emission protons for each cell inside the block. On exit, a set of emmision
!!  protons has been added to the overall set of emission protons on the current processor.
!!  Each emission proton will have a position (center of a cell) and velocity components
!!  in the direction of emission.
!!
!!  The space of emission is defined as a spherical cone with origin each cell center and
!!  a specific direction position. The spherical cone is further characterized by its
!!  half apex angle and can have a range from 0 degrees to 180 degrees. A half apex angle
!!  of 180 is identical with a complete 3D sphere. In this case the protons are emitted
!!  statistically around the entire 3D space.
!!
!!  The user is able to define emission boxes from which emission of protons are allowed
!!  to take place. If no such boxes were specified, the whole domain acts as emission source.
!!  This emission boxes option has been created to allow exclusion of certain regions of
!!  the domain, which can be useful for diagnostic or debugging purposes.
!!
!! ARGUMENTS
!!
!!  blockID         : The block ID number
!!  iminBlock       : Minimum cell i-index limit defining the interior block
!!  imaxBlock       : Maximum cell i-index limit defining the interior block
!!  jminBlock       : Minimum cell j-index limit defining the interior block
!!  jmaxBlock       : Maximum cell j-index limit defining the interior block
!!  kminBlock       : Minimum cell k-index limit defining the interior block
!!  kmaxBlock       : Maximum cell k-index limit defining the interior block
!!  timeStep        : The current time step duration
!!  cellVolume      : The volume of each cell in the block
!!  countOnly       : Should the protons only be counted and not created?
!!  blockData       : Four-dimensional array containing the block data
!!  blockIncomplete : If true, some cells of the block have not been processed
!!
!!***

subroutine pem_createBlockProtons3DRec (blockID,              &
                                        iminBlock, imaxBlock, &
                                        jminBlock, jmaxBlock, &
                                        kminBlock, kmaxBlock, &
                                        timeStep,             &
                                        cellVolume,           &
                                        countOnly,            &
                                        blockData,            &
                                        blockIncomplete       )

  use Driver_interface,     ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_Avogadro,                    &
                                   pem_cellCentersX,                &
                                   pem_cellCentersY,                &
                                   pem_cellCentersZ,                &
                                   pem_cellFuelFraction,            &
                                   pem_emissionAmplificationFactor, &
                                   pem_emissionConeAngleCos,        &
                                   pem_emissionConeAngleSin,        &
                                   pem_emissionConeCenterX,         &
                                   pem_emissionConeCenterY,         &
                                   pem_emissionConeCenterZ,         &
                                   pem_emissionConeSphereFraction,  &
                                   pem_globalMe,                    &
                                   pem_Kelvin2keV,                  &
                                   pem_maxProtonCount,              &
                                   pem_protonCount,                 &
                                   pem_protonReactionCount,         &
                                   pem_protonReactionSpeed,         &
                                   pem_protons,                     &
                                   pem_speciesFuelFraction

  use pem_interface,        ONLY : pem_activeEmissionRegion,       &
                                   pem_avReactivityDdpT,           &
                                   pem_avReactivityHe3dpHe4,       &
                                   pem_PoissonRandomNumber,        &
                                   pem_rotationMatrix3DaxisZ,      &
                                   pem_statisticalXYZunitSphconeZ

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "ProtonEmission.h"


  integer, intent (in)    :: blockID
  integer, intent (in)    :: iminBlock, imaxBlock
  integer, intent (in)    :: jminBlock, jmaxBlock
  integer, intent (in)    :: kminBlock, kmaxBlock
  real,    intent (in)    :: timeStep
  real,    intent (in)    :: cellVolume
  logical, intent (in)    :: countOnly
  real,    intent (inout) :: blockData (:,:,:,:)
  logical, intent (inout) :: blockIncomplete

  logical :: Deuterium
  logical :: Helium3
  logical :: insufficientMemory

  integer :: i,j,k,n
  integer :: nReturned, nWanted
  integer :: nProtons
  integer :: protonCount
  integer :: reaction
  integer :: species
  integer :: unkIndex

  integer, save :: iStart        ! retain info for next call to subroutine
  integer, save :: jStart        ! retain info for next call to subroutine
  integer, save :: kStart        ! retain info for next call to subroutine

  real    :: Cx,Cy,Cz
  real    :: Ex,Ey,Ez
  real    :: Nion, NionD, NionHe3
  real    :: protonRate, protonSpeed
  real    :: Rxx,Rxy,Rxz,Ryx,Ryy,Ryz,Rzx,Rzy,Rzz
  real    :: speciesCellFraction
  real    :: T
  real    :: velX, velY, velZ

  real    :: x (1:EMCONE_ARRAYSIZE)
  real    :: y (1:EMCONE_ARRAYSIZE)
  real    :: z (1:EMCONE_ARRAYSIZE)
!
!
!     ...Loop over all cells in block.
!
!
  if (.not.blockIncomplete) then
      iStart = iminBlock
      jStart = jminBlock
      kStart = kminBlock
  end if

  do k = kStart, kmaxBlock
     Cz = pem_cellCentersZ (k)
     Ez = pem_emissionConeCenterZ - Cz
     do j = jStart, jmaxBlock
        Cy = pem_cellCentersY (j)
        Ey = pem_emissionConeCenterY - Cy
        do i = iStart, imaxBlock
           Cx = pem_cellCentersX (i)
           Ex = pem_emissionConeCenterX - Cx
!
!
!     ...Check, if current cell is an active proton emission cell. If yes, proceed
!        with emission. If not, take next cell.
!
!
           if (.not. pem_activeEmissionRegion (Cx,Cy,Cz)) then
                cycle
           end if
!
!
!     ...For the present cell, loop over all species and collect total proton fuel fractions
!        for each fuel in the cell. From these fractions calculate the total proton count
!        for each reaction. Since each proton reaction has its specific proton speed, the
!        proton count must be stored for each proton reaction individually. Next, adjust the
!        proton count to the emission cone size and the amplification factor. Finally, emulate
!        an integer Poisson distribution of events with the proton counts as averages. The
!        final proton counts for each reaction are integer real values.
!
!
           T    = blockData (TION_VAR,i,j,k) * pem_Kelvin2keV
           Nion = blockData (DENS_VAR,i,j,k) * blockData (SUMY_MSCALAR,i,j,k) * pem_Avogadro

           pem_cellFuelFraction (1:EMPROTON_FUEL_COUNT) = 0.0

           do species = 1, NSPECIES
              unkIndex = SPECIES_BEGIN + species - 1
              speciesCellFraction = blockData (unkIndex,i,j,k)
              pem_cellFuelFraction (:) = pem_cellFuelFraction    (:)                                &
                                       + pem_speciesFuelFraction (:,species) * speciesCellFraction
           end do

           if (any (pem_cellFuelFraction (:) > 1.0 .or. pem_cellFuelFraction (:) < 0.0)) then
               call Driver_abortFlash ("pem_createBlockProtons3DRec: Cell fuel fraction not in range [0-1]!")
           end if

           pem_protonReactionCount (1:EMPROTON_REACTION_COUNT) = 0.0

           Deuterium = pem_cellFuelFraction (EMPROTON_FUEL_D  ) > 0.0
           Helium3   = pem_cellFuelFraction (EMPROTON_FUEL_HE3) > 0.0

           if (Deuterium) then
               NionD       = pem_cellFuelFraction (EMPROTON_FUEL_D) * Nion
               protonRate  = 0.5 * NionD * NionD * pem_avReactivityDdpT (T)
               blockData (EMSS_VAR,i,j,k) = protonRate   ! temporary, will be removed later
               pem_protonReactionCount (EMPROTON_REACTION_DDPT) = protonRate * timeStep * cellVolume
           end if

           if (Deuterium .and. Helium3) then
               NionD       = pem_cellFuelFraction (EMPROTON_FUEL_D  ) * Nion
               NionHe3     = pem_cellFuelFraction (EMPROTON_FUEL_HE3) * Nion
               protonRate  = NionD * NionHe3 * pem_avReactivityHe3dpHe4 (T)
               pem_protonReactionCount (EMPROTON_REACTION_HE3DPHE4) = protonRate * timeStep * cellVolume
           end if

           pem_protonReactionCount (:) = pem_protonReactionCount (:) * pem_emissionConeSphereFraction
           pem_protonReactionCount (:) = pem_protonReactionCount (:) * pem_emissionAmplificationFactor

           do reaction = 1, EMPROTON_REACTION_COUNT
              pem_protonReactionCount (:) = pem_PoissonRandomNumber (pem_protonReactionCount (reaction))
           end do
!
!
!     ...If only counting the protons is required, do so and skip the creation.
!
!
           if (countOnly) then
               pem_protonCount = pem_protonCount + sum (int (pem_protonReactionCount (:)))
               cycle
           end if
!
!
!     ...Loop over all proton reactions. The real proton counts for each reaction are now
!        transformed to integer values.
!
!
           call  pem_rotationMatrix3DaxisZ (Ex,Ey,Ez,              &
                                                      Rxx,Rxy,Rxz, &
                                                      Ryx,Ryy,Ryz, &
                                                      Rzx,Rzy,Rzz  )

           do reaction = 1, EMPROTON_REACTION_COUNT

              protonCount = int (pem_protonReactionCount (reaction))
              protonSpeed =      pem_protonReactionSpeed (reaction)

              if (pem_protonCount + protonCount > pem_maxProtonCount) then

                  insufficientMemory =       blockIncomplete   &    ! catches the very rare situation in which
                                       .and.   i == iStart     &    ! the number of protons emitted in one cell
                                       .and.   j == jStart     &    ! is larger than the proton array memory
                                       .and.   k == kStart          ! available

                  if (insufficientMemory) then
                      call Driver_abortFlash ("pem_createBlockProtons3DRec: Insufficient processor proton memory!")
                  end if

                  iStart = i
                  jStart = j
                  kStart = k
                  blockIncomplete = .true.

                  return

              end if

              nProtons = 0
              do while (nProtons < protonCount)
                 nWanted = protonCount - nProtons

                 call  pem_statisticalXYZunitSphconeZ (pem_emissionConeAngleCos, &
                                                       pem_emissionConeAngleSin, &
                                                       EMCONE_ARRAYSIZE,         &
                                                       nWanted,                  &
                                                                      nReturned, &
                                                                      x,y,z      )

                 do n = 1, nReturned

                    velX = protonSpeed * (Rxx * x (n) + Ryx * y (n) + Rzx * z (n))
                    velY = protonSpeed * (Rxy * x (n) + Ryy * y (n) + Rzy * z (n))
                    velZ = protonSpeed * (Rxz * x (n) + Ryz * y (n) + Rzz * z (n))

                    pem_protonCount = pem_protonCount + 1

                    pem_protons (EMPROTON_POSX, pem_protonCount) = Cx
                    pem_protons (EMPROTON_POSY, pem_protonCount) = Cy
                    pem_protons (EMPROTON_POSZ, pem_protonCount) = Cz
                    pem_protons (EMPROTON_VELX, pem_protonCount) = velX
                    pem_protons (EMPROTON_VELY, pem_protonCount) = velY
                    pem_protons (EMPROTON_VELZ, pem_protonCount) = velZ
                    pem_protons (EMPROTON_BLCK, pem_protonCount) = real (blockID)
                    pem_protons (EMPROTON_PROC, pem_protonCount) = real (pem_globalMe)

                 enddo

                 nProtons = nProtons + nReturned

              enddo              ! proton counting loop
           enddo                 ! reaction loop
        enddo                    ! cells in x-direction loop
        iStart = iminBlock
     enddo                       ! cells in y-direction loop
     jStart = jminBlock
  enddo                          ! cells in z-direction loop

  blockIncomplete = .false.
!
!
!     ...Ready!
!
!
  return
end subroutine pem_createBlockProtons3DRec
