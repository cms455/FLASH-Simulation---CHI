!!****if* source/physics/materialProperties/Opacity/OpacityMain/Multispecies/method/Tabulated/op_browseTopsTables
!!
!! NAME
!!
!!  op_browseTopsTables
!!
!! SYNOPSIS
!!
!!  call op_browseTopsTables (character (in)  :: tableName (len=80),
!!                              logical   (in)  :: needPATable,
!!                              logical   (in)  :: needPETable,
!!                              logical   (in)  :: needROTable,
!!                              integer   (out) :: nstepsDensityPA,
!!                              integer   (out) :: nstepsDensityPE,
!!                              integer   (out) :: nstepsDensityRO,
!!                              integer   (out) :: nstepsTemperaturePA,
!!                              integer   (out) :: nstepsTemperaturePE,
!!                              integer   (out) :: nstepsTemperatureRO)
!!
!! DESCRIPTION
!!
!!  This routine browses through the tabulated opacities from an TOPS datafile output in
!!  order to extract the number of steps for both the density and the temperature grid with
!!  which the TOPS tables were generated.
!!
!! ARGUMENTS
!!
!!  tableName           : the name of the TOPS file
!!  needPATable         : if yes, Planck Absorption Opacities are needed from the TOPS table
!!  needPETable         : if yes, Planck   Emission Opacities are needed from the TOPS table
!!  needROTable         : if yes,         Rosseland Opacities are needed from the TOPS table
!!  nstepsDensityPA     : the size of the Planck Absorption density grid returned
!!  nstepsDensityPE     : the size of the Planck   Emission density grid returned
!!  nstepsDensityRO     : the size of the         Rosseland density grid returned
!!  nstepsTemperaturePA : the size of the Planck Absorption temperature grid returned
!!  nstepsTemperaturePE : the size of the Planck   Emission temperature grid returned
!!  nstepsTemperatureRO : the size of the         Rosseland temperature grid returned
!!
!!***

#include "constants.h"

subroutine op_browseTopsTables (tableName,                        &
                                  needPATable,                      &
                                  needPETable,                      &
                                  needROTable,                      &
                                               nstepsDensityPA,     &
                                               nstepsDensityPE,     &
                                               nstepsDensityRO,     &
                                               nstepsTemperaturePA, &
                                               nstepsTemperaturePE, &
                                               nstepsTemperatureRO  )

  use Driver_interface,  ONLY : Driver_abortFlash
  use Opacity_data,  ONLY : op_globalMe

  implicit none

  character (len=80), intent (in)  :: tableName
  logical,            intent (in)  :: needPATable
  logical,            intent (in)  :: needPETable
  logical,            intent (in)  :: needROTable
  integer,            intent (out) :: nstepsDensityPA
  integer,            intent (out) :: nstepsDensityPE
  integer,            intent (out) :: nstepsDensityRO
  integer,            intent (out) :: nstepsTemperaturePA
  integer,            intent (out) :: nstepsTemperaturePE
  integer,            intent (out) :: nstepsTemperatureRO

  logical :: fileExists

  integer :: fileUnit
  integer :: nstepsDensity
  integer :: nstepsTemperature
  integer :: ut_getFreeFileUnit
  integer :: idx1, idx2
  character (len=80) :: dummyLine
!
!
!   ...Check and open the TOPS opacity file.
!
!
  inquire (file = tableName , exist = fileExists)

  if (.not.fileExists) then
     if (op_globalMe==MASTER_PE) &
          print*,'[op_browseTopsTables] ERROR: TOPS file not found: ',tableName 
       call Driver_abortFlash ('[op_browseTopsTables] ERROR: no TOPS file found')
  end if

  fileUnit = ut_getFreeFileUnit ()
  open (unit = fileUnit , file = tableName)
!
!
!   ...Read the temperature and density grids. Abort the calculation,
!      if any of the grids is not found.
!
!
! line format contains density and temperature grid points as "Number of T = NT"
!                                                             "Number of rho = Nd"           
  read (fileUnit,'(A80)')  dummyLine
  !search for index of temp grid points
  idx1 = index(dummyLine, 'Number of T = ') + len('Number of T = ')
  idx2 = index(dummyLine(idx1:), 'Number')-2+idx1
  read(dummyLine(idx1:idx2), '(I10)') nstepsTemperature
  !search for index of dens grid points
  idx1 = index(dummyLine, 'Number of rho = ') + len('Number of rho = ')
  idx2 = index(dummyLine(idx1:), 'Number')-2+idx1
  read(dummyLine(idx1:idx2), '(I10)') nstepsDensity
  


  if (nstepsTemperature <= 0) then
      call Driver_abortFlash ('[op_browseTopsTables] ERROR: no TOPS temperature grid found')
  end if

  if (nstepsDensity <= 0) then
      call Driver_abortFlash ('[op_browseTopsTables] ERROR: no TOPS density grid found')
  end if
!
!
!   ...For the TOPS tables the grids are the same for all three Planck Absorption,
!      Planck Emission and Rosseland Transporation tables.
!
!
  nstepsDensityPA = nstepsDensity
  nstepsDensityPE = nstepsDensity
  nstepsDensityRO = nstepsDensity

  nstepsTemperaturePA = nstepsTemperature
  nstepsTemperaturePE = nstepsTemperature
  nstepsTemperatureRO = nstepsTemperature
!
!
!   ...Close the TOPS file.
!
!
  close (fileUnit)
!
!
!   ...Ready! 
!
!
  return
end subroutine op_browseTopsTables
