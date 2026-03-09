!!****if* source/physics/Eos/EosMain/Tabulated/eos_tabBrowseSesameTables
!!
!! NAME
!!
!!  eos_tabBrowseSesameTables
!!
!! SYNOPSIS
!!
!!  call eos_tabBrowseSesameTables (character (in)  :: tableName (len=80),
!!                              logical   (in)  :: needZFTable,
!!                              logical   (in)  :: needENTable,
!!                              logical   (in)  :: needHCTable,
!!                              integer   (out) :: nstepsDensityZF,
!!                              integer   (out) :: nstepsDensityEN,
!!                              integer   (out) :: nstepsDensityHC,
!!                              integer   (out) :: nstepsTemperatureZF,
!!                              integer   (out) :: nstepsTemperatureEN,
!!                              integer   (out) :: nstepsTemperatureHC)
!!
!! DESCRIPTION
!!
!!  This routine browses through the tabulated opacities from an Sesame datafile output in
!!  order to extract the number of steps for both the density and the temperature grid with
!!  which the Sesame tables were generated.
!!
!!  THis routine can be be used on SESAME tables.
!!
!! ARGUMENTS
!!
!!  tableName           : the name of the SESAME file
!!  needZFTable         : if yes, average ionization data are needed from the SESAME table
!!  needENTable         : if yes, internal energy data are needed from the SESAME table
!!  needHCTable         : if yes,        specific heat data are needed from the SESAME table
!!  nstepsDensityZF     : the size of the average ionization density grid returned
!!  nstepsDensityEN     : the size of the internal energy density grid returned
!!  nstepsDensityHC     : the size of the        specific heat density grid returned
!!  nstepsTemperatureZF : the size of the average ionization temperature grid returned
!!  nstepsTemperatureEN : the size of the internal energy temperature grid returned
!!  nstepsTemperatureHC : the size of the        specific heat temperature grid returned
!!
!!
!! NOTES
!!
!!  True, up to now the code is identical to that for IONMIX/IONMIX4 class of TEOS readers.
!!  Maybe that will change.
!!
!!***

#include "constants.h"

subroutine eos_tabBrowseSesameTables (tableName,                   &
                                      needZFTable,                 &
                                      needENTable,                 &
                                      needHCTable,                 &
                                      needEntrTable,               &
                                              nstepsDensityZF,     &
                                              nstepsDensityEN,     &
                                              nstepsDensityHC,     &
                                              nstepsDensityEntr,   &
                                              nstepsTemperatureZF, &
                                              nstepsTemperatureEN, &
                                              nstepsTemperatureHC, &
                                              nstepsTemperatureEntr)

use Driver_interface,  ONLY : Driver_abortFlash
use Eos_data,  ONLY : eos_meshMe

implicit none

logical,            intent (in)  :: needZFTable
logical,            intent (in)  :: needENTable
logical,            intent (in)  :: needHCTable
logical,            intent (in)  :: needEntrTable
integer,            intent (out) :: nstepsDensityZF
integer,            intent (out) :: nstepsDensityEN
integer,            intent (out) :: nstepsDensityHC
integer,            intent (out) :: nstepsDensityEntr
integer,            intent (out) :: nstepsTemperatureZF
integer,            intent (out) :: nstepsTemperatureEN
integer,            intent (out) :: nstepsTemperatureHC
integer,            intent (out) :: nstepsTemperatureEntr
character (len=80), intent (in)  :: tableName

logical :: fileExists

integer :: fileUnit
integer :: nstepsDensity
integer :: nstepsTemperature
integer :: ut_getFreeFileUnit
!
!
!   ...Check and open the SESAME file.
!   This subroutine will not read through any
!   data from file, since SESAME files require
!   editing for FLASH.
!
!   All files will have the extension .ses.
!
!
  inquire (file = tableName , exist = fileExists)

  if (.not.fileExists) then
     if (eos_meshMe==MASTER_PE) &
          print*,'[eos_tabBrowseSesameTables] ERROR: SESAME file not found: ',tableName
     call Driver_abortFlash ('[eos_tabBrowseSesameTables] ERROR: no SESAME file found')
  else if (eos_meshMe==MASTER_PE) then
     print*,'[eos_tabBrowseSesameTables] SESAME file found: ',tableName
  end if
!
!
!   ...For the SESAME tables the grids are the same for all three tables, namely, average ionization,
!      internal energy, and specific heat tables. Resolution is fixed at 100 points for interpolation.
!
! 
  nstepsDensity = 100
  nstepsTemperature = 100

  nstepsDensityZF = nstepsDensity
  nstepsDensityEN = nstepsDensity
  nstepsDensityHC = nstepsDensity            !! Not for Sesame per se; FLASH requires it for logic in initTabulated
  nstepsDensityEntr = nstepsDensity          !! Not for Sesame per se; FLASH requires it for logic in initTabulated

  nstepsTemperatureZF = nstepsTemperature
  nstepsTemperatureEN = nstepsTemperature
  nstepsTemperatureHC = nstepsTemperature    !! Not for Sesame per se; FLASH requires it for logic in initTabulated
  nstepsTemperatureEntr = nstepsTemperature  !! Not for Sesame per se; FLASH requires it for logic in initTabulated
!
!
!   ...Ready! 
!
!
  return
end subroutine eos_tabBrowseSesameTables
