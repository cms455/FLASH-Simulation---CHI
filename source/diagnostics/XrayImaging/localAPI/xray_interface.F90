!!****ih* source/diagnostics/XrayImaging/localAPI/xray_interface
!!
!! NAME
!!
!!  xray_interface
!!
!! SYNOPSIS
!!
!!   use xray_interface
!!
!! DESCRIPTION
!!
!!  This is the header file for the X-ray imaging unit that defines its
!!  private interfaces.
!!
!!***

Module xray_interface

  interface
     subroutine xray_adjustRadialXY (x,y,dx,dy,r,rold)
       real, intent (inout)        :: x,y
       real, intent (in)           :: dx,dy
       real, intent (in)           :: r
       real, intent (in), optional :: rold
     end subroutine xray_adjustRadialXY
  end interface

  interface
     subroutine xray_atomicOpacity (Z,eV,opacity)
       integer, intent (in)  :: Z
       real,    intent (in)  :: eV
       real,    intent (out) :: opacity
     end subroutine xray_atomicOpacity
  end interface

  interface
     subroutine xray_blockData2DRec (iminBlock, imaxBlock, &
                                     jminBlock, jmaxBlock, &
                                     blockData             )

       integer, intent (in) :: iminBlock, imaxBlock
       integer, intent (in) :: jminBlock, jmaxBlock
       real,    intent (in) :: blockData (:,:,:)
     end subroutine xray_blockData2DRec
  end interface

  interface
     subroutine xray_blockData3DRec (iminBlock, imaxBlock, &
                                     jminBlock, jmaxBlock, &
                                     kminBlock, kmaxBlock, &
                                     blockData             )

       integer, intent (in) :: iminBlock, imaxBlock
       integer, intent (in) :: jminBlock, jmaxBlock
       integer, intent (in) :: kminBlock, kmaxBlock
       real,    intent (in) :: blockData (:,:,:,:)
     end subroutine xray_blockData3DRec
  end interface

  interface
     subroutine xray_calculateCellData (coordMin, coordMax, indexMin, indexMax, delta, coords)
       real,    intent (in)  :: coordMin, coordMax
       integer, intent (in)  :: indexMin, indexMax
       real,    intent (out) :: delta
       real,    intent (out) :: coords (indexMin:indexMax+1)
     end subroutine xray_calculateCellData
  end interface

  interface
     subroutine xray_closeDetectorFiles ()
     end subroutine xray_closeDetectorFiles
  end interface

  interface
     subroutine xray_closeMonitorFile ()
     end subroutine xray_closeMonitorFile
  end interface

  interface
     subroutine xray_createXrays2DCyl3D (blockCount, blockList, timeSimulation)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeSimulation
     end subroutine xray_createXrays2DCyl3D
  end interface

  interface
     subroutine xray_createXrays3DRec (blockCount, blockList, timeSimulation)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeSimulation
     end subroutine xray_createXrays3DRec
  end interface

  interface
     subroutine xray_createXrays (blockCount, blockList, timeSimulation)
       integer, intent (in) :: blockCount
       integer, intent (in) :: blockList (1:blockCount)
       real,    intent (in) :: timeSimulation
     end subroutine xray_createXrays
  end interface

  interface
     subroutine xray_createXrayTags ()
     end subroutine xray_createXrayTags
  end interface

  interface
     subroutine xray_detectorsCheck2DCyl3D () 
     end subroutine xray_detectorsCheck2DCyl3D
  end interface

  interface
     subroutine xray_detectorsCheck3DRec () 
     end subroutine xray_detectorsCheck3DRec
  end interface

  interface
     subroutine xray_detectorsCheck () 
     end subroutine xray_detectorsCheck
  end interface

  interface
     subroutine xray_detectorsInfo3DRec () 
     end subroutine xray_detectorsInfo3DRec
  end interface

  interface
     subroutine xray_detectorsInfo () 
     end subroutine xray_detectorsInfo
  end interface

  interface
     subroutine xray_finalizeBiggsLighthill ()
     end subroutine xray_finalizeBiggsLighthill
  end interface

  interface
     subroutine xray_flushScreenXrays2Disk () 
     end subroutine xray_flushScreenXrays2Disk
  end interface

  interface
     subroutine xray_initBiggsLighthill ()
     end subroutine xray_initBiggsLighthill
  end interface

  interface
     subroutine xray_openDetectorFiles (timeSimulation)
       real, intent (in) :: timeSimulation
     end subroutine xray_openDetectorFiles
  end interface

  interface
     subroutine xray_openMonitorFile ()
     end subroutine xray_openMonitorFile
  end interface

  interface
     subroutine xray_printBlockVariable (blockID, variable, fileUnit)
       integer, intent (in) :: blockID
       integer, intent (in) :: variable
       integer, intent (in) :: fileUnit
     end subroutine xray_printBlockVariable
  end interface

  interface
     subroutine xray_printDetectorsData () 
     end subroutine xray_printDetectorsData
  end interface

  interface
     subroutine xray_printMainData () 
     end subroutine xray_printMainData
  end interface

  interface
     subroutine xray_printMatrix (fileUnit,                   &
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
     end subroutine xray_printMatrix
  end interface

  interface
     subroutine xray_printSpeciesData () 
     end subroutine xray_printSpeciesData
  end interface

  interface
     subroutine xray_printXraysData (detectorsBatchNr, processorID, timeSimulation, fileTagNumber) 
       integer, intent (in)           :: detectorsBatchNr
       integer, intent (in)           :: processorID
       real,    intent (in)           :: timeSimulation
       integer, intent (in), optional :: fileTagNumber
     end subroutine xray_printXraysData
  end interface

  interface
     subroutine xray_recordXrayOnScreen (pixelI, pixelJ, attenuation, detector)
       real,    intent (in) :: pixelI, pixelJ
       real,    intent (in) :: attenuation
       integer, intent (in) :: detector
     end subroutine xray_recordXrayOnScreen
  end interface

  interface
     subroutine xray_setAtomNames ()
     end subroutine xray_setAtomNames
  end interface

  interface
     subroutine xray_setAtomWeights ()
     end subroutine xray_setAtomWeights
  end interface

  interface
     subroutine xray_setPEarrayJmax ()
     end subroutine xray_setPEarrayJmax
  end interface

  interface
     subroutine xray_setPEcoeffsAij4atomsZ100 ()
     end subroutine xray_setPEcoeffsAij4atomsZ100
  end interface

  interface
     subroutine xray_setPEcoeffsAij4atomsZ43 ()
     end subroutine xray_setPEcoeffsAij4atomsZ43
  end interface

  interface
     subroutine xray_setPEcoeffsAij4atomsZ73 ()
     end subroutine xray_setPEcoeffsAij4atomsZ73
  end interface

  interface
     subroutine xray_setPEcoeffsAij4 ()
     end subroutine xray_setPEcoeffsAij4
  end interface

  interface
     subroutine xray_setPEenergyRangeAtomsZ100 ()
     end subroutine xray_setPEenergyRangeAtomsZ100
  end interface

  interface
     subroutine xray_setPEenergyRangeAtomsZ43 ()
     end subroutine xray_setPEenergyRangeAtomsZ43
  end interface

  interface
     subroutine xray_setPEenergyRangeAtomsZ73 ()
     end subroutine xray_setPEenergyRangeAtomsZ73
  end interface

  interface
     subroutine xray_setPEenergyRange ()
     end subroutine xray_setPEenergyRange
  end interface

  interface
     subroutine xray_setupDetectors () 
     end subroutine xray_setupDetectors
  end interface

  interface
     subroutine xray_setupScreenXrays () 
     end subroutine xray_setupScreenXrays
  end interface

  interface
     subroutine xray_setupSpeciesData () 
     end subroutine xray_setupSpeciesData
  end interface

  interface
     subroutine xray_setupXrays () 
     end subroutine xray_setupXrays
  end interface

  interface
     subroutine xray_traceBlockXrays2DCyl3D (xrayFirst, xrayLast,  &
                                             iminBlock, imaxBlock, &
                                             jminBlock, jmaxBlock, &
                                             rminBlock, rmaxBlock, &
                                             zminBlock, zmaxBlock, &
                                             deltaInvR, deltaInvZ  ) 

       integer, intent (in) :: xrayFirst, xrayLast
       integer, intent (in) :: iminBlock, imaxBlock
       integer, intent (in) :: jminBlock, jmaxBlock
       real,    intent (in) :: rminBlock, rmaxBlock
       real,    intent (in) :: zminBlock, zmaxBlock
       real,    intent (in) :: deltaInvR, deltaInvZ
     end subroutine xray_traceBlockXrays2DCyl3D
  end interface

  interface
     subroutine xray_traceBlockXrays3DRec (xrayFirst, xrayLast,           &
                                           iminBlock, imaxBlock,          &
                                           jminBlock, jmaxBlock,          &
                                           kminBlock, kmaxBlock,          &
                                           xminBlock, xmaxBlock,          &
                                           yminBlock, ymaxBlock,          &
                                           zminBlock, zmaxBlock,          &
                                           deltaInvX, deltaInvY, deltaInvZ) 

       integer, intent (in) :: xrayFirst, xrayLast
       integer, intent (in) :: iminBlock, imaxBlock
       integer, intent (in) :: jminBlock, jmaxBlock
       integer, intent (in) :: kminBlock, kmaxBlock
       real,    intent (in) :: xminBlock, xmaxBlock
       real,    intent (in) :: yminBlock, ymaxBlock
       real,    intent (in) :: zminBlock, zmaxBlock
       real,    intent (in) :: deltaInvX, deltaInvY, deltaInvZ
     end subroutine xray_traceBlockXrays3DRec
  end interface

  interface
     subroutine xray_traceXrays2DCyl3D () 
     end subroutine xray_traceXrays2DCyl3D
  end interface

  interface
     subroutine xray_traceXrays3DRec () 
     end subroutine xray_traceXrays3DRec
  end interface

  interface
     subroutine xray_traceXrays () 
     end subroutine xray_traceXrays
  end interface

  interface
     subroutine xray_updateXrays (doMove)
       logical, intent (in) :: doMove
     end subroutine xray_updateXrays
  end interface

  interface
     subroutine xray_vectorBoxIntersection3D (Dx, Dy, Dz,                     &
                                              Ox, Oy, Oz,                     &
                                              xmin, ymin, zmin,               &
                                              xmax, ymax, zmax,               &
                                              boxWallThickness,               &
                                                                Ix, Iy, Iz,   &
                                                                noIntersection)
       real,    intent (in)  :: Dx, Dy, Dz
       real,    intent (in)  :: Ox, Oy, Oz
       real,    intent (in)  :: xmin, ymin, zmin
       real,    intent (in)  :: xmax, ymax, zmax
       real,    intent (in)  :: boxWallThickness
       real,    intent (out) :: Ix, Iy, Iz
       logical, intent (out) :: noIntersection
     end subroutine xray_vectorBoxIntersection3D
  end interface

  interface
     subroutine xray_vectorTorusIntersection3D (Dx, Dy, Dz,                         &
                                                Ox, Oy, Oz,                         &
                                                rmin, zmin,                         &
                                                rmax, zmax,                         &
                                                torusWallThickness,                 &
                                                                    Ir, Ix, Iy, Iz, &
                                                                    noIntersection  )
       real,    intent (in)  :: Dx, Dy, Dz
       real,    intent (in)  :: Ox, Oy, Oz
       real,    intent (in)  :: rmin, zmin
       real,    intent (in)  :: rmax, zmax
       real,    intent (in)  :: torusWallThickness
       real,    intent (out) :: Ir, Ix, Iy, Iz
       logical, intent (out) :: noIntersection
     end subroutine xray_vectorTorusIntersection3D
  end interface

  interface
     subroutine xray_write2DetectorFile (detector, recordCount, bucketCount, bucket)
       integer, intent (in) :: detector
       integer, intent (in) :: recordCount
       integer, intent (in) :: bucketCount
       real,    intent (in) :: bucket (1:recordCount,1:bucketCount)
     end subroutine xray_write2DetectorFile
  end interface

  interface
     subroutine xray_writeCompletePEdata ()
     end subroutine xray_writeCompletePEdata
  end interface

  interface
     subroutine xray_xraysBlockIDInfo ()
     end subroutine xray_xraysBlockIDInfo
  end interface

end Module xray_interface
