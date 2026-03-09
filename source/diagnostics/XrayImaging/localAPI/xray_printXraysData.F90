!!****if* source/diagnostics/XrayImaging/localAPI/xray_printXraysData
!!
!! NAME
!!
!!  xray_printXraysData
!!
!! SYNOPSIS
!!
!!  call xray_printXraysData (integer, intent (in)           :: detectorsBatchNr,
!!                            integer, intent (in)           :: processorID,
!!                            real,    intent (in)           :: timeSimulation,
!!                            integer, intent (in), optional :: fileTagNumber)
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all X-rays
!!  during the current detectors batch nr. The information is written out to a file named:
!!
!!   <basenm> printXraysDetBatch <detectorsBatchNr> Proc <processorID> _ <timeSimulation>.txt
!!
!!  where <basenm> is the runtime parameter for output file names, <detectorsBatchNr> is
!!  the current detectors batch number,  <processorID> is the processor ID and <timeSimulation>
!!  is the current simulation time. An optional file tag number can be appended as _<fileTagNumber>,
!!  for cases where several calls to this printing routine needs to be made for the same detector
!!  batch and time simulation (for example to check different X-ray attenuation values).
!!
!! ARGUMENTS
!!
!!  detectorsBatchNr : current detectors batch number
!!  processorID      : processor identification number
!!  timeSimulation   : current simulation time
!!  fileTagNumber    : optional tag number for distinction
!!
!!***

subroutine xray_printXraysData (detectorsBatchNr, processorID, timeSimulation, fileTagNumber)

  implicit none
   
  integer, intent (in)           :: detectorsBatchNr
  integer, intent (in)           :: processorID
  real,    intent (in)           :: timeSimulation
  integer, intent (in), optional :: fileTagNumber

  return
end subroutine xray_printXraysData
