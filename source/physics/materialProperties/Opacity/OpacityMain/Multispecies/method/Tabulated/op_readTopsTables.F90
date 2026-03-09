!!****if* source/physics/materialProperties/Opacity/OpacityMain/Multispecies/method/Tabulated/op_readTopsTables
!!
!! NAME
!!
!!  op_readTopsTables
!!
!! SYNOPSIS
!!
!!  call op_readTopsTables (character (in) :: tableName (len=80),
!!                             logical   (in) :: needPATable,
!!                             logical   (in) :: needPETable,
!!                             logical   (in) :: needROTable,
!!                             integer   (in) :: indexPA,
!!                             integer   (in) :: indexPE,
!!                             integer   (in) :: indexRO)
!!
!! DESCRIPTION
!!
!!  Reads tabulated opacities from an TOPS datafile output. The tabulated opacities
!!  will be stored into the 4-dimensional arrays:
!!
!!             op_PlanckAbsorptionTables (t,d,g,indexPA)  (in cm^2/g)
!!             op_PlanckEmissionTables   (t,d,g,indexPE)  (in cm^2/g)
!!             op_RosselandTables        (t,d,g,indexRO)  (in cm^2/g)
!!
!!    where:   t = temperature (K) index
!!             d = ion number density (# ions/cm^3) index
!!             g = energy group (eV) index
!!       indexXX = table counting index for Opacity kind XX (XX = PA,PE,RO)
!!
!!  The number of temperature and density indices will be stored in the 1-dimensional arrays: 
!!
!!             op_nstepsDensityPA  (indexPA)
!!             op_nstepsDensityPE  (indexPE)
!!             op_nstepsDensityRO  (indexRO)
!!
!!             op_nstepsTemperaturePA  (indexPA)
!!             op_nstepsTemperaturePE  (indexPE)
!!             op_nstepsTemperatureRO  (indexRO)
!!
!!  The actual temperatures and densities will be stored in the 2-dimensional arrays:
!!
!!           op_tableDensityPA     (d,indexPA) ; d = 1,op_nstepsDensityPA (indexPA)       (in # ions/cm^3)
!!           op_tableDensityPE     (d,indexPE) ; d = 1,op_nstepsDensityPE (indexPE)       (in # ions/cm^3)
!!           op_tableDensityRO     (d,indexRO) ; d = 1,op_nstepsDensityRO (indexRO)       (in # ions/cm^3)
!!
!!           op_tableTemperaturePA (t,indexPA) ; t = 1,op_nstepsTemperaturePA (indexPA)   (in K)
!!           op_tableTemperaturePE (t,indexPE) ; t = 1,op_nstepsTemperaturePA (indexPE)   (in K)
!!           op_tableTemperatureRO (t,indexRO) ; t = 1,op_nstepsTemperaturePA (indexRO)   (in K)
!!
!!  The energy group boundaries will be stored temporarily in the 1-dimensional array:
!!
!!           op_tabulatedEnergyBoundaries (g) ; g = 1,op_nEnergyGroups+1     (in eV)
!!
!!  where
!!           op_tabulatedEnergyBoundaries (g)   = lower boundary of group 'g'
!!           op_tabulatedEnergyBoundaries (g+1) = upper boundary of group 'g'
!!
!!  and will be checked against the energy group boundaries stored for the opacity unit.
!!  A discrepancy within the predefined energy difference tolerance will signal an inconsistency
!!  in the tables generated for the current problem.
!!
!! ARGUMENTS
!!
!!  tableName   : the name of the TOPS file
!!  needPATable : if yes, Planck Absorption Opacities are needed from the TOPS table
!!  needPETable : if yes, Planck   Emission Opacities are needed from the TOPS table
!!  needROTable : if yes,         Rosseland Opacities are needed from the TOPS table
!!  indexPA     : table counting index where Planck Absorption Opacities will be placed
!!  indexPE     : table counting index where Planck   Emission Opacities will be placed
!!  indexRO     : table counting index where Planck  Transport Opacities will be placed
!!
!! NOTES
!!
!!  Since the TOPS tables are produced with temperature units in eV, we must convert these
!!  here into units of K. If the use of logarithmic Tables has been specified, we need to
!!  be careful to substitute the exact zeros of the tables by the smallest representable
!!  positive number in order to avoid NaN's when taking the logarithms.
!!
!!  Need to also be careful about using logTables. TOPS has the density grid in g/cc
!!  but ultimately we store the table using 1/cc and FLASH has no way of knowing the
!!  atomic mass for the species at this level so it must be postponed to later in eos_initTabulated
!!
!!***
subroutine op_readTopsTables (tableName,   &
                                 needPATable, &
                                 needPETable, &
                                 needROTable, &
                                 indexPA,     &
                                 indexPE,     &
                                 indexRO      )

  use Driver_interface,  ONLY : Driver_abortFlash

  use Opacity_data,      ONLY : op_nEnergyGroups,             &
                                op_ceiling,                   &
                                op_energyGroupBoundaries

  use op_tabulatedData,  ONLY : op_useLogTables,              &
                                op_tableEnergyTolerance,      &
                                op_nstepsDensityPA,           &
                                op_nstepsDensityPE,           &
                                op_nstepsDensityRO,           &
                                op_nstepsTemperaturePA,       &
                                op_nstepsTemperaturePE,       &
                                op_nstepsTemperatureRO,       &
                                op_tabulatedEnergyBoundaries, &
                                op_tableDensityPA,            &
                                op_tableDensityPE,            &
                                op_tableDensityRO,            &
                                op_tableTemperaturePA,        &
                                op_tableTemperaturePE,        &
                                op_tableTemperatureRO,        &
                                op_RosselandTables,           &
                                op_PlanckAbsorptionTables,    &
                                op_PlanckEmissionTables

  use op_numericsData,   ONLY : zero,ten,                     &
                                op_eV2Kelvin,                 &
                                op_smallestPositiveNumber

  use Logfile_interface, ONLY : Logfile_stampMessage

  implicit none

#include "Flash.h"
#include "constants.h"
#include "Opacity.h"

  character (len=80), intent (in) :: tableName
  logical,            intent (in) :: needPATable
  logical,            intent (in) :: needPETable
  logical,            intent (in) :: needROTable
  integer,            intent (in) :: indexPA
  integer,            intent (in) :: indexPE
  integer,            intent (in) :: indexRO

  character (len=80)                :: dummyLine
  character (len=MAX_STRING_LENGTH) :: errmsg

  logical :: fileExists

  integer :: fileUnit
  integer :: ut_getFreeFileUnit
  integer :: notneededData
  integer :: step
  integer :: n,t,d,g,h
  integer :: nEnergyGroups
  integer :: nstepsDensity
  integer :: nstepsTemperature
  integer :: nMats
  integer :: skipTablePA
  integer :: skipTableRO
  integer :: idx1, idx2

  real    :: dummyData
  real    :: energyDifference
  real    :: newZero

  real, allocatable :: densities(:)
  real, allocatable :: temperatures(:)
  real, allocatable, dimension(:) :: tempRO, tempPE, tempPA
!
!
!   ...Check and open the opacity file.
!
!
  inquire (file = tableName , exist = fileExists)

  if (.not.fileExists) then
       call Driver_abortFlash ('[op_readTopsTables] ERROR: no TOPS file found')
  end if

  fileUnit = ut_getFreeFileUnit ()
  open (unit = fileUnit , file = tableName)
!
!
!   ...Read the temperature, density and energy group grids. Abort the calculation,
!      if any of the grids is not found. Check also, if the number of energy groups
!      read from the file corresponds to the one of the current run.
!
!
  read (fileUnit,'(A80)')  dummyLine
  !search for index of temp grid points
  idx1 = index(dummyLine, 'Number of T = ') + len('Number of T = ')
  idx2 = index(dummyLine(idx1:), 'Number')-2+idx1
  read(dummyLine(idx1:idx2), '(I10)') nstepsTemperature
  !search for index of dens grid points
  idx1 = index(dummyLine, 'Number of rho = ') + len('Number of rho = ')
  idx2 = index(dummyLine(idx1:), 'Number')-2+idx1
  read(dummyLine(idx1:idx2), '(I10)') nstepsDensity
  !search for number of materials
  idx1 = index(dummyLine, 'Number of materials = ') + len('Number of materials = ')
  read(dummyLine(idx1:), '(I10)') nMats




  do n = 1, 5 + nMats
    read (fileUnit,'(A80)')  dummyLine
  end do

  allocate(temperatures(nstepsTemperature))
  read (fileUnit,'(6E12.4)') (temperatures(t),t=1,nstepsTemperature)

  read (fileUnit,'(A80)')  dummyLine !Density grid info

  allocate(densities(nstepsDensity))
  read (fileUnit,'(6e12.4)') (densities(d),d=1,nstepsDensity)


  read (fileUnit,'(A80)')  dummyLine !photon grid info
  idx1 = index(dummyLine, 'following ') + len('following ')
  idx2 = index(dummyLine(idx1:), 'points')-2+idx1
  read(dummyLine(idx1:idx2), '(I10)') nEnergyGroups

  if (nstepsTemperature <= 0) then
      call Driver_abortFlash ('[op_readTopsTables] ERROR: no TOPS temperature grid found')
  end if

  if (nstepsDensity <= 0) then
      call Driver_abortFlash ('[op_readTopsTables] ERROR: no TOPS density grid found')
  end if

  if (nEnergyGroups <= 0) then
      call Driver_abortFlash ('[op_readTopsTables] ERROR: no TOPS energy group grid found')
  end if

  if (nEnergyGroups /= op_nEnergyGroups) then
     print *, nEnergyGroups, op_nEnergyGroups
      call Driver_abortFlash ('[op_readTopsTables] ERROR: bad size of TOPS energy group grid')
  end if
!
!
!   ...Perform the temperature keV -> eV -> K conversion.
!
!
  temperatures = temperatures* 1.e3 * op_eV2Kelvin
!
!
!
!
!   ...Read the energy group boundaries from the TOPS file and compare with those stored.
!
!! tops only stores the left boundaries of the groups
  read (fileUnit,'(6e12.4)') (op_tabulatedEnergyBoundaries (g), g = 1,nEnergyGroups) 
  !convert keV -> eV
  op_tabulatedEnergyBoundaries = 1.e3*op_tabulatedEnergyBoundaries
  op_tabulatedEnergyBoundaries(nEnergyGroups+1) = op_energyGroupBoundaries(nEnergyGroups+1)

  do g = 1,nEnergyGroups+1

     energyDifference = abs (op_tabulatedEnergyBoundaries (g) - op_energyGroupBoundaries (g)) / &
          op_energyGroupBoundaries(g)

     if (energyDifference > op_tableEnergyTolerance) then
         call Logfile_stampMessage( &
              '[op_readTopsTables] ERROR: Energy group mismatch')
         call Logfile_stampMessage('[op_readTopsTables] ' // &
              'This means that the energy group structure in the opacity file does not')
         call Logfile_stampMessage('[op_readTopsTables] ' // &
              'match the energy group structure in the par-file. Below, the offending')
         call Logfile_stampMessage('[op_readTopsTables] ' // &
              'opacity file name is printed followed by the group structure in the file')
         call Logfile_stampMessage('[op_readTopsTables] ' // &
              'and the corresponding group structure in the flash.par file.')
         call Logfile_stampMessage('[op_readTopsTables]')
         call Logfile_stampMessage('[op_readTopsTables] ' // &
              '[op_readTopsTables] Filename: ' // trim(tableName))
         call Logfile_stampMessage('[op_readTopsTables]')
         write (errmsg, '(a,a23,a23)') '[op_readTopsTables] ' // &
              '        flash.par value', '     opacity file value'
         call Logfile_stampMessage(errmsg)
         do h = 1, nEnergyGroups + 1
            write (errmsg,'(a,2(1pe23.14))') '[op_readTopsTables] ', &
                 op_energyGroupBoundaries (h), &
                 op_tabulatedEnergyBoundaries (h)
            call Logfile_stampMessage(errmsg)
         end do
   

         call Logfile_stampMessage('[op_readTopsTables] ')
         call Logfile_stampMessage('[op_readTopsTables] ')

         call Driver_abortFlash ('[op_readTopsTables] ERROR: Energy group mismatch (SEE LOG FILE)')
     end if
  end do
  !skip mean opacities
  notNeededData = 2 + nStepsDensity
  do t= 1, nStepsTemperature
    do d = 1, notNeededData
      read (fileUnit,'(A80)')  dummyLine 
    end do
  end do
  read (fileUnit,'(A80)')  dummyLine 
  !read in opacities and if needed assign to rosseland, & planck (emmission/absorption) tables if needed
  allocate(tempRO(nEnergyGroups))
  allocate(tempPE(nEnergyGroups))
  allocate(tempPA(nEnergyGroups))

  do t = 1, nStepsTemperature
    do d = 1, nStepsDensity
      call read_opacities(tempPE, tempPA, tempRO)
      if (needROTable) op_RosselandTables(t,d,1:nEnergyGroups,indexRO) = tempRO
      if (needPETable) op_PlanckEmissionTables(t,d,1:nEnergyGroups,indexPE) = tempPE
      if (needPATable) op_PlanckAbsorptionTables(t,d,1:nEnergyGroups,indexPA) = tempPA
    enddo
  enddo

  deallocate(tempRO) 
  deallocate(tempPE)
  deallocate(tempPA)
!
!
!   ...Establish the temperature and density grid for the Rosseland case (if needed)
!
!

  if (needROTable) then

      op_nstepsDensityRO     (indexRO) = nstepsDensity
      op_nstepsTemperatureRO (indexRO) = nstepsTemperature

      op_tableDensityRO (1:nstepsDensity,indexRO) = densities(1:nstepsDensity)
      op_tableTemperatureRO (1:nstepsTemperature,indexRO) = temperatures(1:nstepsTemperature)

      if (op_useLogTables) then
                   ! op_tableDensityRO      (1:nstepsDensity,    indexRO) &
          ! = log10 (op_tableDensityRO      (1:nstepsDensity,    indexRO) )
                   op_tableTemperatureRO  (1:nstepsTemperature,indexRO) &
          = log10 (op_tableTemperatureRO  (1:nstepsTemperature,indexRO) )

          newZero = op_smallestPositiveNumber

                   op_RosselandTables     (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexRO) &
          =   max (op_RosselandTables     (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexRO),newZero)
                   op_RosselandTables     (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexRO) &
          = log10 (op_RosselandTables     (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexRO) )
      end if

  end if
!
!
!   ...Establish the temperature and density grid for the Planck Absorption case (if needed)
!
!
  if (needPATable) then

      op_nstepsDensityPA     (indexPA) = nstepsDensity
      op_nstepsTemperaturePA (indexPA) = nstepsTemperature

      op_tableDensityPA (1:nstepsDensity,indexPA) = densities(1:nstepsDensity)
      op_tableTemperaturePA (1:nstepsTemperature,indexPA) = temperatures(1:nstepsTemperature)

      if (op_useLogTables) then
                   ! op_tableDensityPA         (1:nstepsDensity,    indexPA) &
          ! = log10 (op_tableDensityPA         (1:nstepsDensity,    indexPA) )
                   op_tableTemperaturePA     (1:nstepsTemperature,indexPA) &
          = log10 (op_tableTemperaturePA     (1:nstepsTemperature,indexPA) )

          newZero = op_smallestPositiveNumber

                   op_PlanckAbsorptionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPA) &
          =   max (op_PlanckAbsorptionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPA),newZero)
                   op_PlanckAbsorptionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPA) &
          = log10 (op_PlanckAbsorptionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPA) )
      end if

  end if
!
!
!   ...Establish the temperature and density grid for the Planck Emission case (if needed)
!
!
  if (needPETable) then

      op_nstepsDensityPE     (indexPE) = nstepsDensity
      op_nstepsTemperaturePE (indexPE) = nstepsTemperature

      op_tableDensityPE (1:nstepsDensity,indexPE) = densities(1:nstepsDensity)
      op_tableTemperaturePE (1:nstepsTemperature,indexPE) = temperatures(1:nstepsTemperature)

      if (op_useLogTables) then
                   ! op_tableDensityPE       (1:nstepsDensity,    indexPE) &
          ! = log10 (op_tableDensityPE       (1:nstepsDensity,    indexPE) )
                   op_tableTemperaturePE   (1:nstepsTemperature,indexPE) &
          = log10 (op_tableTemperaturePE   (1:nstepsTemperature,indexPE) )

          newZero = op_smallestPositiveNumber

                   op_PlanckEmissionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPE) &
          =   max (op_PlanckEmissionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPE),newZero)
                   op_PlanckEmissionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPE) &
          = log10 (op_PlanckEmissionTables (1:nstepsTemperature,1:nstepsDensity,1:nEnergyGroups,indexPE) )
      end if

  end if
!
!
!   ...Close the TOPS file and deallocate temperature/density arrays
!
!
  deallocate(densities)
  deallocate(temperatures)
  close (fileUnit)
!
!
!   ...Ready! 
!
!
  return
  contains
    subroutine read_opacities(peTable, paTable, roTable)
        real, dimension(:), intent(OUT) :: peTable, paTable, roTable

        integer            :: nrg
        character (len=80) :: headerLine
        real               :: energy

        !skip header for T,d  point
        read (fileUnit, '(A80)') headerLine
        do nrg = 1, nEnergyGroups
          read (fileUnit,  '(3e12.4)') energy, roTable(nrg), peTable(nrg)
          !might need a factor of (1-exp(hv/kT))
          roTable(nrg) = min(roTable(nrg),op_ceiling)
          peTable(nrg) = min(peTable(nrg),op_ceiling)
        enddo
        paTable = peTable

        return
    end subroutine
end subroutine op_readTopsTables
