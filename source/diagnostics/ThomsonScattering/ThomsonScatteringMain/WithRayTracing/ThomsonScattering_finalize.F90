!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ThomsonScattering_finalize
!!
!! NAME
!!  
!!  ThomsonScattering_finalize
!!
!! SYNOPSIS
!! 
!!  call ThomsonScattering_finalize ()
!!
!! DESCRIPTION
!!
!!  Finalizes the ThomsonScattering unit. Deallocates all pointers, arrays and closes all potentially
!!  still open files.
!!
!! ARGUMENTS
!!
!!***
subroutine ThomsonScattering_finalize ()

  use ThomsonScattering_data, ONLY: thsc_atomicAvalues,            &
                                    thsc_atomicZvalues,            &
                                    thsc_atomName,                 &
                                    thsc_atomWeight,               &
                                    thsc_cellCenters,              &
                                    thsc_cellDensity,              &
                                    thsc_cellEdges,                &
                                    thsc_cellGradNele,             &
                                    thsc_cellGradTele,             &
                                    thsc_cellIR,                   &
                                    thsc_cellIRrayCountI,          &
                                    thsc_cellIRrayCountS,          &
                                    thsc_cellIRrayI,               &
                                    thsc_cellIRrayS,               &
                                    thsc_cellIRstored,             &
                                    thsc_cellNele,                 &
                                    thsc_cellTele,                 &
                                    thsc_cellVolume,               &
                                    thsc_cellZbar,                 &
                                    thsc_detectorFilesID,          &
                                    thsc_detectorFilesName,        &
                                    thsc_detectors,                &
                                    thsc_energyProfileFileName,    &
                                    thsc_laserBeamDepositedEnergy, &
                                    thsc_laserBeams,               &
                                    thsc_monitorFileName,          &
                                    thsc_numberOfDetectors,        &
                                    thsc_pulseNumberOfSections,    &
                                    thsc_pulses,                   &
                                    thsc_rayBlockID,               &
                                    thsc_rayNumberBlockID,         &
                                    thsc_rays,                     &
                                    thsc_scatteredPower,           &
                                    thsc_speciesAtomicAvalues,     &
                                    thsc_speciesAtomicNFractions,  &
                                    thsc_speciesAtomicZvalues,     &
                                    thsc_speciesAvaluesInverse,    &
                                    thsc_speciesNumberOfAtoms,     &
                                    thsc_speciesUniqueAtoms

#include "constants.h"
#include "Flash.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: fileOpen
  logical :: omegas, omegasBin
  logical :: scatteredPower
  logical :: wavelengths

  integer :: detector
  integer :: fileUnit
!
!
!   ...Deallocate first all pointers used.
!
!
  do detector = 1, thsc_numberOfDetectors
     omegas            = associated (thsc_detectors (detector) % omegas)
     omegasBin         = associated (thsc_detectors (detector) % omegasBin)
     scatteredPower    = associated (thsc_detectors (detector) % scatteredPower)
     wavelengths       = associated (thsc_detectors (detector) % wavelengths)
     if (omegas)         deallocate (thsc_detectors (detector) % omegas)
     if (omegasBin)      deallocate (thsc_detectors (detector) % omegasBin)
     if (scatteredPower) deallocate (thsc_detectors (detector) % scatteredPower)
     if (wavelengths)    deallocate (thsc_detectors (detector) % wavelengths)
  end do
!
!
!   ...Close all potentially open files.
!
!
  fileName = thsc_energyProfileFileName
  fileName = trim (adjustl (fileName))
  inquire (file = fileName, number = fileUnit, opened = fileOpen)
  if (fileOpen) close (fileUnit)

  fileName = thsc_monitorFileName
  fileName = trim (adjustl (fileName))
  inquire (file = fileName, number = fileUnit, opened = fileOpen)
  if (fileOpen) close (fileUnit)

  do detector = 1, thsc_numberOfDetectors
     fileName = thsc_detectorFilesName (detector)
     fileName = trim (adjustl (fileName))
     inquire (file = fileName, number = fileUnit, opened = fileOpen)
     if (fileOpen) close (fileUnit)
  end do
!
!
!   ...Deallocate all arrays that might still be allocated.
!
!
  if (allocated (thsc_atomicZvalues)           ) deallocate (thsc_atomicZvalues)
  if (allocated (thsc_atomName)                ) deallocate (thsc_atomName)
  if (allocated (thsc_atomWeight)              ) deallocate (thsc_atomWeight)
  if (allocated (thsc_cellCenters)             ) deallocate (thsc_cellCenters)
  if (allocated (thsc_cellDensity)             ) deallocate (thsc_cellDensity)
  if (allocated (thsc_cellEdges)               ) deallocate (thsc_cellEdges)
  if (allocated (thsc_cellGradNele)            ) deallocate (thsc_cellGradNele)
  if (allocated (thsc_cellGradTele)            ) deallocate (thsc_cellGradTele)
  if (allocated (thsc_cellIR)                  ) deallocate (thsc_cellIR)
  if (allocated (thsc_cellIRrayCountI)         ) deallocate (thsc_cellIRrayCountI)
  if (allocated (thsc_cellIRrayCountS)         ) deallocate (thsc_cellIRrayCountS)
  if (allocated (thsc_cellIRrayI)              ) deallocate (thsc_cellIRrayI)
  if (allocated (thsc_cellIRrayS)              ) deallocate (thsc_cellIRrayS)
  if (allocated (thsc_cellIRstored)            ) deallocate (thsc_cellIRstored)
  if (allocated (thsc_cellNele)                ) deallocate (thsc_cellNele)
  if (allocated (thsc_cellTele)                ) deallocate (thsc_cellTele)
  if (allocated (thsc_cellVolume)              ) deallocate (thsc_cellVolume)
  if (allocated (thsc_cellZbar)                ) deallocate (thsc_cellZbar)
  if (allocated (thsc_detectorFilesID)         ) deallocate (thsc_detectorFilesID)
  if (allocated (thsc_detectorFilesName)       ) deallocate (thsc_detectorFilesName)
  if (allocated (thsc_detectors)               ) deallocate (thsc_detectors)
  if (allocated (thsc_laserBeamDepositedEnergy)) deallocate (thsc_laserBeamDepositedEnergy)
  if (allocated (thsc_laserBeams)              ) deallocate (thsc_laserBeams)
  if (allocated (thsc_pulseNumberOfSections)   ) deallocate (thsc_pulseNumberOfSections)
  if (allocated (thsc_pulses)                  ) deallocate (thsc_pulses)
  if (allocated (thsc_rayBlockID)              ) deallocate (thsc_rayBlockID)
  if (allocated (thsc_rayNumberBlockID)        ) deallocate (thsc_rayNumberBlockID)
  if (allocated (thsc_rays)                    ) deallocate (thsc_rays)
  if (allocated (thsc_scatteredPower)          ) deallocate (thsc_scatteredPower)
  if (allocated (thsc_speciesAtomicAvalues)    ) deallocate (thsc_speciesAtomicAvalues)
  if (allocated (thsc_speciesAtomicNFractions) ) deallocate (thsc_speciesAtomicNFractions)
  if (allocated (thsc_speciesAtomicZvalues)    ) deallocate (thsc_speciesAtomicZvalues)
  if (allocated (thsc_speciesAvaluesInverse)   ) deallocate (thsc_speciesAvaluesInverse)
  if (allocated (thsc_speciesNumberOfAtoms)    ) deallocate (thsc_speciesNumberOfAtoms)
  if (allocated (thsc_speciesUniqueAtoms)      ) deallocate (thsc_speciesUniqueAtoms)
!
!
!    ...Ready!
!
!  
  return
end subroutine ThomsonScattering_finalize
