!!****ih* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_interface
!!
!! NAME
!!
!!  thsc_interface
!!
!! SYNOPSIS
!!
!!   use thsc_interface
!!
!! DESCRIPTION
!!
!!  This is the header file for the Thomson Scattering unit that defines its
!!  private interfaces.
!!
!!***

#include "constants.h"

Module thsc_interface

  interface
     subroutine thsc_addSpectrum2Detector (detector)
       integer, intent (in) :: detector
     end subroutine thsc_addSpectrum2Detector
  end interface

  interface
     subroutine thsc_assembleSpectrum (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)
       integer, intent (in) :: laserBeam
       integer, intent (in) :: detector
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeStep
       real,    intent (in) :: timeSimulation
     end subroutine thsc_assembleSpectrum
  end interface

  interface
     subroutine thsc_beam3DGridPoints (semiAxisMajor,                      &
                                       semiAxisMinor,                      &
                                       seed,                               &
                                       targetTotalGridPoints,              &
                                       startGrid,                          &
                                       maxGridPoints,                      &
                                                           moreGridPoints, &
                                                           nGridPoints,    &
                                                           xGrid,          &
                                                           yGrid           )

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
     end subroutine thsc_beam3DGridPoints
  end interface

  interface
     subroutine thsc_beam3DGridWeight (semiAxisMajor,                    &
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
     end subroutine thsc_beam3DGridWeight
  end interface

  interface
     subroutine thsc_blockData3DRec (iminBlock, imaxBlock,            &
                                     jminBlock, jmaxBlock,            &
                                     kminBlock, kmaxBlock,            &
                                     iminData , imaxData,             &
                                     jminData , jmaxData,             &
                                     kminData , kmaxData,             &
                                     iminDerv , imaxDerv,             &
                                     jminDerv , jmaxDerv,             &
                                     kminDerv , kmaxDerv,             &
                                     deltaI   , deltaJ   , deltaK,    &
                                     deltaInvI, deltaInvJ, deltaInvK, &
                                     blockData                        )

       integer, intent (in) :: iminBlock, imaxBlock
       integer, intent (in) :: jminBlock, jmaxBlock
       integer, intent (in) :: kminBlock, kmaxBlock
       integer, intent (in) :: iminData , imaxData
       integer, intent (in) :: jminData , jmaxData
       integer, intent (in) :: kminData , kmaxData
       integer, intent (in) :: iminDerv , imaxDerv
       integer, intent (in) :: jminDerv , jmaxDerv
       integer, intent (in) :: kminDerv , kmaxDerv
       real,    intent (in) :: deltaI   , deltaJ   , deltaK
       real,    intent (in) :: deltaInvI, deltaInvJ, deltaInvK
       real,    intent (in) :: blockData (:,:,:,:)
     end subroutine thsc_blockData3DRec
  end interface

  interface
     subroutine thsc_cellAtomNumberFractions (cellState, cellAtomNF)
       real, intent (in)  :: cellState  (:)
       real, intent (out) :: cellAtomNF (:)
     end subroutine thsc_cellAtomNumberFractions
  end interface

  interface
     subroutine thsc_closeEnergyProfileFile ()
     end subroutine thsc_closeEnergyProfileFile
  end interface

  interface
     subroutine thsc_closeMonitorFile ()
     end subroutine thsc_closeMonitorFile
  end interface

  interface
     subroutine thsc_computeBeamPower (timeStep, timeSimulation, pulseNumber, beamPower)
       real,    intent (in)  :: timeStep
       real,    intent (in)  :: timeSimulation
       integer, intent (in)  :: pulseNumber
       real,    intent (out) :: beamPower
     end subroutine thsc_computeBeamPower
  end interface

  interface
     real function thsc_CoulombFactor (Z,e,k,T,Ne)
       real, intent (in) :: Z
       real, intent (in) :: e
       real, intent (in) :: k
       real, intent (in) :: T
       real, intent (in) :: Ne
     end function thsc_CoulombFactor
  end interface

  interface
     subroutine thsc_countIRcells3DRec (blockCount, blockList)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
     end subroutine thsc_countIRcells3DRec
  end interface

  interface
     subroutine thsc_countIRcells (blockCount, blockList)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
     end subroutine thsc_countIRcells
  end interface

  interface
     subroutine thsc_createDetectorRays3DRec (detector, blockCount, blockList)
       integer, intent (in) :: detector
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
     end subroutine thsc_createDetectorRays3DRec
  end interface

  interface
     subroutine thsc_createDetectorRays (detector, blockCount, blockList)
       integer, intent (in) :: detector
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
     end subroutine thsc_createDetectorRays
  end interface

  interface
     subroutine thsc_createLaserRays3DRec (laserBeam, blockCount, blockList, timeStep, timeSimulation)
       integer, intent (in) :: laserBeam
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeStep
       real,    intent (in) :: timeSimulation
     end subroutine thsc_createLaserRays3DRec
  end interface

  interface
     subroutine thsc_createLaserRays (laserBeam, blockCount, blockList, timeStep, timeSimulation)
       integer, intent (in) :: laserBeam
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeStep
       real,    intent (in) :: timeSimulation
     end subroutine thsc_createLaserRays
  end interface

  interface
     subroutine thsc_createRayTags ()
     end subroutine thsc_createRayTags
  end interface

  interface
     subroutine thsc_detectorsCheck3DRec ()
     end subroutine thsc_detectorsCheck3DRec
  end interface

  interface
     subroutine thsc_detectorsCheck ()
     end subroutine thsc_detectorsCheck
  end interface

  interface
     subroutine thsc_detectorsInfo3DRec ()
     end subroutine thsc_detectorsInfo3DRec
  end interface

  interface
     subroutine thsc_detectorsInfo ()
     end subroutine thsc_detectorsInfo
  end interface

  interface
     subroutine thsc_dZFunction (x, dZreal, dZimag)
       real, intent (in)  :: x
       real, intent (out) :: dZreal
       real, intent (out) :: dZimag
     end subroutine thsc_dZFunction
  end interface

  interface
     subroutine thsc_findInteractionRegion (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)
       integer, intent (in) :: laserBeam
       integer, intent (in) :: detector
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeStep
       real,    intent (in) :: timeSimulation
     end subroutine thsc_findInteractionRegion
  end interface

  interface
     subroutine thsc_formGlobalSpectrum ()
     end subroutine thsc_formGlobalSpectrum
  end interface

  interface
     subroutine thsc_formLocalSpectrum (laserBeam, detector)
       integer, intent (in) :: laserBeam
       integer, intent (in) :: detector
     end subroutine thsc_formLocalSpectrum
  end interface

  interface
     subroutine thsc_initializeDetectors ()
     end subroutine thsc_initializeDetectors
  end interface

  interface
     subroutine thsc_initializeLaserBeams ()
     end subroutine thsc_initializeLaserBeams
  end interface

  interface
     real function thsc_inverseBremsstrahlungRate (Z,e,Me,k,T,Ne,Nc,lnLambda)
       real, intent (in) :: Z
       real, intent (in) :: e
       real, intent (in) :: Me
       real, intent (in) :: k
       real, intent (in) :: T
       real, intent (in) :: Ne
       real, intent (in) :: Nc
       real, intent (in) :: lnLambda
     end function thsc_inverseBremsstrahlungRate
  end interface

  interface
     subroutine thsc_laserBeamsCheck3DRec ()
     end subroutine thsc_laserBeamsCheck3DRec
  end interface

  interface
     subroutine thsc_laserBeamsCheck ()
     end subroutine thsc_laserBeamsCheck
  end interface

  interface
     subroutine thsc_laserBeamsInfo3DRec ()
     end subroutine thsc_laserBeamsInfo3DRec
  end interface

  interface
     subroutine thsc_laserBeamsInfo ()
     end subroutine thsc_laserBeamsInfo
  end interface

  interface
     subroutine thsc_loadExternalData ()
     end subroutine thsc_loadExternalData
  end interface

  interface
     subroutine thsc_monitorIRstatistics (laserBeam, detector)
       integer, intent (in) :: laserBeam
       integer, intent (in) :: detector
     end subroutine thsc_monitorIRstatistics
  end interface

  interface
     subroutine thsc_openEnergyProfileFile ()
     end subroutine thsc_openEnergyProfileFile
  end interface

  interface
     subroutine thsc_openMonitorFile ()
     end subroutine thsc_openMonitorFile
  end interface

  interface
     real function thsc_parabolicPathLength3D (vx,vy,vz,ax,ay,az,T)
       real, intent (in) :: vx,vy,vz
       real, intent (in) :: ax,ay,az
       real, intent (in) :: T
     end function thsc_parabolicPathLength3D
  end interface

  interface
     subroutine thsc_printBlockVariable (blockID, variable, fileUnit)
       integer, intent (in) :: blockID
       integer, intent (in) :: variable
       integer, intent (in) :: fileUnit
     end subroutine thsc_printBlockVariable
  end interface

  interface
     subroutine thsc_printDetectorsData ()
     end subroutine thsc_printDetectorsData
  end interface

  interface
     subroutine thsc_printEnergyStamp (timeStep, timeSimulation)
       real, intent (in) :: timeStep
       real, intent (in) :: timeSimulation
     end subroutine thsc_printEnergyStamp
  end interface

  interface
     subroutine thsc_printLaserBeamsData ()
     end subroutine thsc_printLaserBeamsData
  end interface

  interface
     subroutine thsc_printMainData ()
     end subroutine thsc_printMainData
  end interface

  interface
     subroutine thsc_printMatrix (fileUnit,                   &
                                  title,                      &
                                  rowMinMatrix, rowMaxMatrix, &
                                  colMinMatrix, colMaxMatrix, &
                                  rowMinPrint , rowMaxPrint,  &
                                  colMinPrint , colMaxPrint,  &
                                  matrix                      )

       integer,           intent (in) :: fileUnit
       character (len=*), intent (in) :: title
       integer,           intent (in) :: rowMinMatrix, rowMaxMatrix
       integer,           intent (in) :: colMinMatrix, colMaxMatrix
       integer,           intent (in) :: rowMinPrint , rowMaxPrint
       integer,           intent (in) :: colMinPrint , colMaxPrint
       real,              intent (in) :: matrix (rowMinMatrix : rowMaxMatrix , colMinMatrix : colMaxMatrix)
     end subroutine thsc_printMatrix
  end interface

  interface
     subroutine thsc_printPulsesData ()
     end subroutine thsc_printPulsesData
  end interface

  interface
     subroutine thsc_printRaysData (fileLabel, processorID)
       character (len=*), intent (in) :: fileLabel
       integer,           intent (in) :: processorID
     end subroutine thsc_printRaysData
  end interface

  interface
     subroutine thsc_printSpeciesData ()
     end subroutine thsc_printSpeciesData
  end interface

  interface
     subroutine thsc_raysBlockIDInfo ()
     end subroutine thsc_raysBlockIDInfo
  end interface

  interface
     subroutine thsc_recordSpectrumCell (tagIR,            &
                                         Nele, Tele, Tion, &
                                         cenX, cenY, cenZ, &
                                         velX, velY, velZ, &
                                         cellState         )

       integer, intent (in) :: tagIR
       real,    intent (in) :: Nele
       real,    intent (in) :: Tele
       real,    intent (in) :: Tion
       real,    intent (in) :: cenX
       real,    intent (in) :: cenY
       real,    intent (in) :: cenZ
       real,    intent (in) :: velX
       real,    intent (in) :: velY
       real,    intent (in) :: velZ
       real,    intent (in) :: cellState  (:)
     end subroutine thsc_recordSpectrumCell
  end interface

  interface
     subroutine thsc_recordSpectrumRay (tagIR, rayType, rayPower, velX, velY, velZ, length)
       integer, intent (in) :: tagIR
       integer, intent (in) :: rayType
       real,    intent (in) :: rayPower
       real,    intent (in) :: velX
       real,    intent (in) :: velY
       real,    intent (in) :: velZ
       real,    intent (in) :: length
     end subroutine thsc_recordSpectrumRay
  end interface

  interface
     subroutine thsc_setAtomNames ()
     end subroutine thsc_setAtomNames
  end interface

  interface
     subroutine thsc_setAtomWeights ()
     end subroutine thsc_setAtomWeights
  end interface

  interface
     subroutine thsc_setDetectorFileNames ()
     end subroutine thsc_setDetectorFileNames
  end interface

  interface
     subroutine thsc_setupDetectors ()
     end subroutine thsc_setupDetectors
  end interface

  interface
     subroutine thsc_setupLaserBeams ()
     end subroutine thsc_setupLaserBeams
  end interface

  interface
     subroutine thsc_setupPulses ()
     end subroutine thsc_setupPulses
  end interface

  interface
     subroutine thsc_setupRays ()
     end subroutine thsc_setupRays
  end interface

  interface
     subroutine thsc_setupSpecies ()
     end subroutine thsc_setupSpecies
  end interface

  interface
     real function thsc_time2FacesParabolicPath1D (pos, vel, acc, minFace, maxFace, noFaceTime)
       real, intent (in) :: pos, vel, acc
       real, intent (in) :: minFace, maxFace
       real, intent (in) :: noFaceTime
     end function thsc_time2FacesParabolicPath1D
  end interface

  interface
     subroutine thsc_traceBlockRays3DRec (timeStep,                          &
                                          countRays,                         &
                                          deflectRays,                       &
                                          powerLossRays,                     &
                                          depositEnergy,                     &
                                          recordSpectrumRays,                &
                                          rayFirst,  rayLast,                &
                                          iminBlock, imaxBlock,              &
                                          jminBlock, jmaxBlock,              &
                                          kminBlock, kmaxBlock,              &
                                          xminBlock, xmaxBlock,              &
                                          yminBlock, ymaxBlock,              &
                                          zminBlock, zmaxBlock,              &
                                          deltaX, deltaY, deltaZ,            &
                                          deltaInvX, deltaInvY, deltaInvZ,   &
                                          blockReflectMinX,                  &
                                          blockReflectMaxX,                  &
                                          blockReflectMinY,                  &
                                          blockReflectMaxY,                  &
                                          blockReflectMinZ,                  &
                                          blockReflectMaxZ,                  &
                                          blockData,                         &
                                                            cellRayCount,    &
                                                            cellEnergyDepot  ) 

       real,    intent (in)    :: timeStep
       logical, intent (in)    :: countRays
       logical, intent (in)    :: deflectRays
       logical, intent (in)    :: powerLossRays
       logical, intent (in)    :: depositEnergy
       logical, intent (in)    :: recordSpectrumRays
       integer, intent (in)    :: rayFirst,  rayLast   
       integer, intent (in)    :: iminBlock, imaxBlock
       integer, intent (in)    :: jminBlock, jmaxBlock
       integer, intent (in)    :: kminBlock, kmaxBlock
       real,    intent (in)    :: xminBlock, xmaxBlock
       real,    intent (in)    :: yminBlock, ymaxBlock
       real,    intent (in)    :: zminBlock, zmaxBlock
       real,    intent (in)    :: deltaX, deltaY, deltaZ
       real,    intent (in)    :: deltaInvX, deltaInvY, deltaInvZ
       logical, intent (in)    :: blockReflectMinX
       logical, intent (in)    :: blockReflectMaxX
       logical, intent (in)    :: blockReflectMinY
       logical, intent (in)    :: blockReflectMaxY
       logical, intent (in)    :: blockReflectMinZ
       logical, intent (in)    :: blockReflectMaxZ
       real,    intent (in)    :: blockData (:,:,:,:)
       integer, intent (inout) :: cellRayCount    (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock,1:2)
       real,    intent (inout) :: cellEnergyDepot (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock)
     end subroutine thsc_traceBlockRays3DRec
  end interface

  interface
     subroutine thsc_traceRays3DRec (timeStep,         &
                                     countRays,        &
                                     deflectRays,      &
                                     powerLossRays,    &
                                     depositEnergy,    &
                                     recordSpectrumRays)

       real,    intent (in) :: timeStep
       logical, intent (in) :: countRays
       logical, intent (in) :: deflectRays
       logical, intent (in) :: powerLossRays
       logical, intent (in) :: depositEnergy
       logical, intent (in) :: recordSpectrumRays
     end subroutine thsc_traceRays3DRec
  end interface

  interface
     subroutine thsc_traceRays (timeStep,         &
                                countRays,        &
                                deflectRays,      &
                                powerLossRays,    &
                                depositEnergy,    &
                                recordSpectrumRays)

       real,    intent (in) :: timeStep
       logical, intent (in) :: countRays
       logical, intent (in) :: deflectRays
       logical, intent (in) :: powerLossRays
       logical, intent (in) :: depositEnergy
       logical, intent (in) :: recordSpectrumRays
     end subroutine thsc_traceRays
  end interface

  interface
     subroutine thsc_updateEnergy ()
     end subroutine thsc_updateEnergy
  end interface

  interface
     subroutine thsc_updatePlasma (blockCount,blockList)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
     end subroutine thsc_updatePlasma
  end interface

  interface
     subroutine thsc_updateRays (doMove)
       logical, intent (in) :: doMove
     end subroutine thsc_updateRays
  end interface

  interface
     subroutine thsc_writeSpectra2Disk ()
     end subroutine thsc_writeSpectra2Disk
  end interface

  interface
     subroutine thsc_writeTimeStepSpectrum2Disk (detector, timeSimulation)
       integer, intent (in) :: detector
       real,    intent (in) :: timeSimulation
     end subroutine thsc_writeTimeStepSpectrum2Disk
  end interface

end Module thsc_interface
