!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_printRaysData
!!
!! NAME
!!
!!  thsc_printRaysData
!!
!! SYNOPSIS
!!
!!  call thsc_printRaysData (character (len=*), intent (in) :: fileLabel,
!!                           integer,           intent (in) :: processorID)
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all Thomson
!!  rays on the current processor to a text file. The information is written out to a file named
!!  <basenm><fileLabel><processorID>.txt, where <basenm> is the runtime parameter for output
!!  file names, <fileLabel> the chosen label of the file and <processorID> is the current
!!  processor. The use of different labels for <fileLabel> allows printing of the ray data
!!  at different stages of the simulation, without losing previous printed ray data.
!!
!! ARGUMENTS
!!
!!  fileLabel   : the label of the printout file
!!  processorID : processor identification number
!!
!!***

subroutine thsc_printRaysData (fileLabel, processorID)

  implicit none
   
  character (len=*), intent (in) :: fileLabel
  integer,           intent (in) :: processorID

  return
end subroutine thsc_printRaysData
