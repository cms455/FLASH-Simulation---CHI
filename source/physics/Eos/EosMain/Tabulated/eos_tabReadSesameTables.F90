!!****if* source/physics/Eos/EosMain/Tabulated/eos_tabReadSesameTables
!!
!! NAME
!!
!!  eos_tabReadSesameTables
!!
!! SYNOPSIS
!!
!!  call eos_tabReadSesameTables (character     (in) :: tableName (len=80),
!!						   	        logical     (in) :: wanted,
!!          	       eosT_tableGroupDescT  (inout) :: td,
!!                       eosT_oneVarTablePT  pointer :: tbZF,
!!                       eosT_oneVarTablePT  pointer :: tbEN,
!!                       eosT_oneVarTablePT  pointer :: tbPR,
!!                       eosT_oneVarTablePT  pointer :: tbHC,
!!                       eosT_oneVarTablePT  pointer :: tbEntr,
!!                       character             (in)) :: dbl
!!
!! DESCRIPTION
!!
!!  Reads tabulated pressures and internal energies from a SESAME datafile input.
!!  Conditions input tables by removing solid pressures and energies and initializes
!!  a common interpolation grid which overlaps both ion and electron tables at the
!!  lowest admissible temperature. These are passed then to eos_tabEditSesameTables
!!  to execute the interpolation on the Common Grid and calculate the ionization
!!  state of the material. Data returned from eos_tabEditSesameTables are then
!!  passed on to the effective Z, internal energy and pressure data structures
!!  separately for the ions and electrons.
!!
!! NOTE:
!!
!!  No tabulated opacities are available with SESAME as of FLASH 4.7
!!
!! ARGUMENTS
!!
!!  tableName   : the name of the SESAME file
!!  wanted		: inquires which tabulated data structures need to be filled
!!  tbZF        : table data structure where average ionization data will be placed
!!  tbPR        : table data structure where pressure data will be placed
!!  tbEN        : table data structure where internal energy data will be placed
!!  tbHC		: table data structure where specific heat data will be placed ! DEV : Currently not supported !
!!  tbEntr		: table data structure where specific entropy will be placed   ! DEV : Currently not supported !
!!  dbl         : double format used in reading tabulated data. E22.15 for SESAME, E15.8 for FPEOS
!!
!!***
subroutine eos_tabReadSesameTables (tableName,               &
									wanted,                  &
									td,                      &
									tbZF,tbEN,tbPR,tbHC,tbEntr,dbl)

use Eos_data,         ONLY : eos_smallT
use PhysicalConstants_interface, ONLY:  PhysicalConstants_get

use eos_tabData,      ONLY :  eos_useLogTables,           &
							  EOS_TAB_NCOMP,              &
							  EOS_TAB_NALLTAB,            &
							  EOS_TAB_FOR_ION,            &
							  EOS_TAB_FOR_ELE,            &
							  EOS_TAB_FOR_MAT,            &
							  EOS_TABVT_ZF,               &
							  EOS_TABVT_EN,               &
							  EOS_TABVT_PR,               &
							  eosT_tableGroupDescT,       &
                              eos_sesDblFmt,              &
							  eosT_oneVarTablePT
use Driver_interface,  ONLY : Driver_abortFlash
use Logfile_interface, ONLY : Logfile_stampMessage

	implicit none

#include "Flash.h"
#include "constants.h"
#include "Eos.h"

	logical, intent (in) :: wanted(EOS_TAB_NCOMP,EOS_TAB_NALLTAB)

	type(eosT_tableGroupDescT),intent(inout) :: td(:)
	type(eosT_oneVarTablePT), pointer, dimension(:) :: tbZF,tbEN,tbPR,tbHC,tbEntr

	character (len=80), intent (in) :: tableName
	character (len=80), intent (in) :: dbl
	character (len=80) :: dummyLine
	character (len=80) :: fmt
	character (len=80) :: firstChar, lastChar
	character (len=80) :: linestring, dummyInt
	character (len=60) :: endofline
	character (len=2)  :: headerEnd

	logical :: needZFTable
	logical :: needENTables
	logical :: needPRTables
	logical :: fileExists, materialExists, doread
	logical :: reading

	integer :: ntemp, ndens ! members of the 'eost_tablegroupdesct' structure
	integer :: mark, dummy, io_list, stat
	integer :: specie, material, elementZ
	integer :: ion_ntemp, ion_ndens, ele_ntemp, ele_ndens
	integer :: NC, terpol_ndens, terpol_ntemp, nstepsDensity, nstepsTemperature
    integer :: lenWord, count

	real, dimension(:,:), allocatable :: terpol_ipress, terpol_iener, terpol_epress, terpol_eener
	real, dimension(:,:), allocatable :: interpolated_ion_pressures, interpolated_ion_energies
	real, dimension(:,:), allocatable :: interpolated_ele_pressures, interpolated_ele_energies

	real, allocatable :: ion_temperatures(:)
	real, allocatable :: ele_temperatures(:)
	real, allocatable :: ion_densities(:)
	real, allocatable :: ele_densities(:)
	real, allocatable :: ion_pressures(:, :)
	real, allocatable :: ele_pressures(:, :)
	real, allocatable :: ion_energies(:, :)
	real, allocatable :: ele_energies(:, :)
	real, allocatable :: cut_ion_temp(:)
	real, allocatable :: cut_ion_press(:, :)
	real, allocatable :: cut_ion_ener(:, :)
	real, allocatable :: cut_ele_temp(:)
	real, allocatable :: cut_ele_press(:, :)
	real, allocatable :: cut_ele_ener(:, :)
	real, allocatable :: temp_array(:, :)
	real, allocatable :: ion_testarray(:)
	real, allocatable :: ele_testarray(:)
	real, allocatable :: Zion(:,:)
	real, allocatable :: densities(:), temperatures(:)
	real, dimension(:, :), allocatable :: maxpress
	real, dimension(:, :), allocatable :: maxenerg

	integer :: fileUnit
	integer, allocatable :: minpos_p(:), minpos_e(:), newmin(:)
	integer :: step
	integer :: i,j,n,t,d,pd,pt,ilines
	integer :: MATID, TBLID, NWDS
	integer :: LIN, ACT_POS, LOCK1
	integer :: ut_getFreeFileUnit
	integer :: newTemp, lowerTempIndex, startingIndex
	integer :: length, total_length

	real    :: Z, A, RHO0, avo
	real    :: log10DensityStep
	real    :: log10DensityFirst
	real    :: log10TemperatureStep
	real    :: log10TemperatureFirst
	real    :: maxTempStepFactor,maxDensStepFactor
	real    :: minTempStepFactor,minDensStepFactor

    ! dbl = 'E22.15'
    write(dummyLine,'('//dbl//')') 1.0
    lenWord = len(trim(dummyLine))
	inquire (file = tableName , exist = fileExists)

	if (.not.fileExists) then
		call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME file found')
	end if

	fileUnit = ut_getFreeFileUnit ()
	open (unit = fileUnit , file = tableName)
	!
	!
	!   ...Read the temperature, density number of entries to construct grids. Abort the calculation,
	!      if any of the grids is not found.
	!
	!
	io_list = 0

	read(fileUnit, *) dummy , MATID , TBLID , NWDS, endofline ! Tables 101, 201, 303 (ions), and 304 (electrons)

	io_list = io_list + 1

	LIN = NWDS/80
	if (mod(NWDS,5) /= 0 ) then
		LIN = LIN + 1
	end if

	do ilines = 1, LIN
		read(fileUnit, '(A80)')
	end do

	io_list = io_list + ilines

	dummyInt(:) = "-1"

	write(dummyInt, '(I0.4)') MATID

	materialexists = .false.

    ! AR: I'm not sure this makes sense any more. We need to pad the MATID for MATID < 1000
    !     so this seems to force this to always be true?
	if (len(trim(adjustl(dummyInt)))==4) materialExists = .true.

	if (materialExists) then
		print '(A,I4,A)', ' Material ', MATID, ' is compatible with FLASH'
	else
		call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Check input table type')
	end if

	mark = 0
	reading = .true.
	!
	!
	!   ...Main reading loop.
	!
	!
    count = 0
	do while ( reading .and. count < 10)
		if ( ( mark < 3 ) ) then

			read( fileUnit, '(A80)', IOSTAT = stat ) linestring
			io_list = io_list + 1

			if ( ( stat < 0 ).and.( ( mark < 3 ) ) ) then
				reading = .false.
				call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: incomplete SESAME tables')
			end if

            dummyLine =  trim(adjustl(linestring(1:3)))
            if (len(trim(dummyLine)) == 1) then

				read(linestring(4:9), '(I6)') material
				read(linestring(10:15), '(I6)') specie


				if ( material == MATID ) then
					if ( specie > 500 ) then
						print *, 'Warning: No reader for SESAME opacity tables.'
						print *, 'data in table number ', specie, ' will not be parsed.'
					end if
				
					if ( specie == 201 ) then
                        fmt = '(3' // trim(dbl) // ',49X)'
						read(fileUnit, fmt) Z, A, RHO0
						elementZ = int(Z)
						mark = mark + 1
					else if ( specie == 303 ) then
						read(linestring(10:15), '(I5)') specie ! i.e. TBLID
						read(linestring(16:21), '(I5)') length ! i.e. NWDS
						call specie_tables(io_list, specie,                 &
										ion_temperatures, ion_densities, &
										ion_pressures, ion_energies,     &
										ion_ndens, ion_ntemp,            &
										cut_ion_temp, cut_ion_press,     &
										cut_ion_ener)
						mark = mark + 1
					else if ( specie == 304 ) then
						read(linestring(10:15), '(I5)') specie
						read(linestring(16:21), '(I5)') length
						call specie_tables(io_list, specie,                 &
										ele_temperatures, ele_densities, &
										ele_pressures, ele_energies,     &
										ele_ndens, ele_ntemp,            &
										cut_ele_temp, cut_ele_press,     &
										cut_ele_ener)
						mark = mark + 1
					end if
				end if
			end if
		else if ( ( mark == 3 ) ) then
			reading = .false.
			print *, 'Process complete!'
			print '(A,I4,A,I2,A,F7.4)', &
			' FLASH Collected ion and electron TEOS data for ', MATID , ' with Z = ', elementZ, ' and A = ', A
		else if ( ( mark > 3 ) ) then
			reading = .false.
			call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: SESAME tables multiply defined')
		end if
	end do
	!
	!
	!   ...Close the SESAME file.
	!
	!
	close (fileUnit)
	!
	!
	!   ...Grid points remain fixed, eases communication of the reader with data structures:
	!      These require an apriori number of points. Usually flexible based on TEOS rho and T
	!      grid, yet SESAME needs to condition the tables in eos_tabEditSesameTables.F90, thus
	!      it streamlines code operation to simply fix it. A 100x100 grid points is DENSER than
	!      most TEOS grid entries. Bi-linear interpolation allows good resolution. No need to
	!      change it. If you want to change it, make sure you change it in the BrowseSesame too.
	!
	!
	NC = 100

	terpol_ndens = NC
	terpol_ntemp = NC

	nstepsDensity = terpol_ndens
	nstepsTemperature = terpol_ntemp
	!
	!
	!   ...Set up all arrays needed to process the data in the common interpolation grid
	!
	!
	allocate(terpol_eener(terpol_ndens,terpol_ntemp))
	allocate(terpol_epress(terpol_ndens,terpol_ntemp))
	allocate(terpol_iener(terpol_ndens,terpol_ntemp))
	allocate(terpol_ipress(terpol_ndens,terpol_ntemp))
	allocate(densities(terpol_ndens))
	allocate(temperatures(terpol_ntemp))
	allocate(Zion(terpol_ndens,terpol_ntemp))
	!
	!
	!   ...Edit the tables: interpolate on the common (rho, T) grid of NC x NC size
	!
	!
	call eos_tabEditSesameTables(cut_ion_press, cut_ion_ener, ion_densities, cut_ion_temp, ion_ndens, ion_ntemp, &
								 cut_ele_press, cut_ele_ener, ele_densities, cut_ele_temp, ele_ndens, ele_ntemp, &
								 terpol_ipress, terpol_iener, terpol_epress, terpol_eener, terpol_ndens, &
								 terpol_ntemp, Z, A, Zion, densities, temperatures)
	!
	!
	!   ...Convert mass density to ion number density for FLASH
	!
	!
	call PhysicalConstants_get("Avogadro", avo)

	do i=1, terpol_ndens
		densities(i) = densities(i) * avo / A
	enddo
	!
	!
	!   ...Specify which tabular data structures in FLASH will be filled in with data
	!      and read in the data.
	!
	!
	needZFTable = wanted(EOS_TAB_FOR_ELE,EOS_TABVT_ZF)
	needENTables = ANY(wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_EN))
	needPRTables = ANY(wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_PR))
	!
	!
	!   ...Establish the temperature and density grid for the average ionization (if needed)
	!      and read in the data.
	!
	!
	if (needZFTable) then

		td(EOS_TABVT_ZF)%ntemp = nstepsTemperature
		td(EOS_TABVT_ZF)%ndens = nstepsDensity

		if (.NOT.associated(td(EOS_TABVT_ZF)%Temperatures)) then
			allocate(td(EOS_TABVT_ZF)%Temperatures(nstepsTemperature)) 
		end if

		if (.NOT.associated(td(EOS_TABVT_ZF)%Densities)) then
			allocate(td(EOS_TABVT_ZF)%Densities(nstepsDensity))
		end if

		do step = 1,nstepsDensity
			td(EOS_TABVT_ZF)%Densities(step) = densities(step)
		end do

		do step = 1,nstepsTemperature
			td(EOS_TABVT_ZF)%Temperatures(step) = temperatures(step)
		end do

		allocate(tbZF(EOS_TAB_FOR_ELE)%table(nstepsTemperature,nstepsDensity))

		Zion = transpose(Zion)

		do t = 1, nstepsTemperature
			do d = 1, nstepsDensity
				tbZF(EOS_TAB_FOR_ELE)%table(t,d) = Zion(t, d)
			end do
		end do

		if (td(EOS_TABVT_ZF)%isLog) then
			td(EOS_TABVT_ZF)%Densities(1:nstepsDensity)=log10(td(EOS_TABVT_ZF)%Densities(1:nstepsDensity))
			td(EOS_TABVT_ZF)%Temperatures(1:nstepsTemperature)=log10(td(EOS_TABVT_ZF)%Temperatures(1:nstepsTemperature))
			tbZF(EOS_TAB_FOR_ELE)%isLogData = .false.
		end if

		if (tbZF(EOS_TAB_FOR_ELE)%isLogData) then
			tbZF(EOS_TAB_FOR_ELE)%table(1:nstepsTemperature,1:nstepsDensity) = &
			log10(tbZF(EOS_TAB_FOR_ELE)%table(1:nstepsTemperature,1:nstepsDensity))
		end if

	end if
	!
	!
	!   ...Establish the temperature and density grid for pressures (if needed)
	!      and pass in the data to the code's data structures.
	!
	!
	if (needPRTables) then

		td(EOS_TABVT_PR)%ntemp = nstepsTemperature
		td(EOS_TABVT_PR)%ndens = nstepsDensity

		if (.NOT.associated(td(EOS_TABVT_PR)%Temperatures)) then
			allocate(td(EOS_TABVT_PR)%Temperatures(nstepsTemperature)) 
		end if

		if (.NOT.associated(td(EOS_TABVT_PR)%Densities)) then
			allocate(td(EOS_TABVT_PR)%Densities(nstepsDensity))
		end if

		do step = 1,nstepsDensity
			td(EOS_TABVT_PR)%Densities(step) = densities(step)
		end do

		do step = 1,nstepsTemperature
			td(EOS_TABVT_PR)%Temperatures(step) = temperatures(step)
		end do

		if (td(EOS_TABVT_PR)%isLog) then
			td(EOS_TABVT_PR)%Densities(1:nstepsDensity)=log10(td(EOS_TABVT_PR)%Densities(1:nstepsDensity))
			td(EOS_TABVT_PR)%Temperatures(1:nstepsTemperature)=log10(td(EOS_TABVT_PR)%Temperatures (1:nstepsTemperature))
			do n = 1,EOS_TAB_NCOMP
				if (wanted(n,EOS_TABVT_PR)) tbPR(n)%isLogData = .false.
			end do
		end if

		do n = EOS_TAB_FOR_ION,EOS_TAB_FOR_ION+1
			allocate(tbPR(n)%table(nstepsTemperature,nstepsDensity))
		enddo

		allocate(interpolated_ion_pressures(nstepsTemperature,nstepsDensity))
		allocate(interpolated_ele_pressures(nstepsTemperature,nstepsDensity))

		do t = 1, nstepsTemperature
			do d = 1, nstepsDensity
				tbPR(EOS_TAB_FOR_ION)%table(t,d) = terpol_ipress(d,t)
			end do
		end do

		do t = 1, nstepsTemperature
			do d = 1, nstepsDensity
				tbPR(EOS_TAB_FOR_ELE)%table(t,d) = terpol_epress(d,t)
			end do
		end do

		do n = EOS_TAB_FOR_ION,EOS_TAB_FOR_ION+1
			if (tbPR(n)%isLogData) then
				tbPR(n)%table(1:nstepsTemperature,1:nstepsDensity) = &
				log10(tbPR(n)%table(1:nstepsTemperature,1:nstepsDensity))
			end if
		enddo

	end if
	!
	!
	!   ...Establish the temperature and density grid for the internal energy (if needed)
	!      and pass in the data to the code's data structures.
	!
	!
	if (needENTables) then

		td(EOS_TABVT_EN)%ntemp = nstepsTemperature
		td(EOS_TABVT_EN)%ndens = nstepsDensity

		if (.NOT.associated(td(EOS_TABVT_EN)%Temperatures)) then
			allocate(td(EOS_TABVT_EN)%Temperatures(nstepsTemperature)) 
		end if

		if (.NOT.associated(td(EOS_TABVT_EN)%Densities)) then
			allocate(td(EOS_TABVT_EN)%Densities(nstepsDensity))
		end if

		do step = 1,nstepsDensity
			td(EOS_TABVT_EN)%Densities(step) = densities(step)
		end do

		do step = 1,nstepsTemperature
			td(EOS_TABVT_EN)%Temperatures(step) = temperatures(step)
		end do

		if (td(EOS_TABVT_EN)%isLog) then
			td(EOS_TABVT_EN)%Densities(1:nstepsDensity)=log10(td(EOS_TABVT_EN)%Densities(1:nstepsDensity))
			td(EOS_TABVT_EN)%Temperatures(1:nstepsTemperature)=log10(td(EOS_TABVT_EN)%Temperatures(1:nstepsTemperature))
			do n = 1,EOS_TAB_NCOMP
				if (wanted(n,EOS_TABVT_EN)) tbEN(n)%isLogData = .false.
			end do
		end if

		do n = EOS_TAB_FOR_ION,EOS_TAB_FOR_ION+1
			allocate(tbEN(n)%table(nstepsTemperature,nstepsDensity))
		enddo

		allocate(interpolated_ion_energies(nstepsTemperature,nstepsDensity))
		allocate(interpolated_ele_energies(nstepsTemperature,nstepsDensity))

		do t = 1, nstepsTemperature
			do d = 1, nstepsDensity
				tbEN(EOS_TAB_FOR_ION)%table(t,d)  = terpol_iener(d,t)
			end do
		end do

		do t = 1, nstepsTemperature
			do d = 1, nstepsDensity
				tbEN(EOS_TAB_FOR_ELE)%table(t,d)  = terpol_eener(d,t)
			end do
		end do

		do n = EOS_TAB_FOR_ION,EOS_TAB_FOR_ION+1
			if (tbEN(n)%isLogData) then
				tbEN(n)%table(1:nstepsTemperature,1:nstepsDensity) = &
				log10(tbEN(n)%table(1:nstepsTemperature,1:nstepsDensity))
			end if
		enddo

	end if
	!
	!
	!   ...Ready! 
	!
	!
	return

	! *******************************************************************

	contains

		subroutine specie_tables(io_list, specie, &
								specie_temperatures, specie_densities, &
								specie_pressures, specie_energies, &
								specie_ndens, specie_ntemp, &
								sanitized_specie_T, sanitized_specie_P, &
								sanitized_specie_E)

		!***** Accesses the relevant table entries
		! This will store the pressures and energies for 303 and 304
		! Parameters:
		! -----------
		!     - io_list      : int, the number of the table the reader accesses
		!     - specie       : int, the TBLID (either 303 or 304)
		!     - specie_temperatures : 1D array of the temperature points in 303 or 304
		!     - specie_densities    : 1D array of the density points in 303 or 304
		!     - specie_pressures    : 2D array containing specie pressure entries (read in)
		!     - specie_energies     : 2D array containing specie energy entries (read in)
		!     - specie_ndens        : int, # of density points in 303 or 304
		!     - specie_ntemp        : int, # of temperature points in 303 or 304
		! Returns (to top-level subroutine, taken from "cutTables"):
		!     - sanitized_specie_T  : 1D array containing temperatures for non-solid entries
		!	  - sanitized_specie_P  : 2D array containing pressures for non-solid entries
		!     - sanitized_specie_E  : 2D array containing energies for non-solid entries
		! -----------
		!*****

		implicit none

		integer :: specie, specie_ntemp, specie_ndens
		integer :: current_position, total_length
		integer :: lowerTempIndex, io_list
		character (len = 26) :: filename_original
		character (len = 33) :: dE_over_dT_original
		character (len = 34) :: dE_over_dT_sanitized
		real :: density_steps, temperature_steps
		real :: GPA_TO_ERGCC, MJKG_TO_ERGG, MJKG_TO_ERGCC
		real, dimension  (:), allocatable, intent(OUT) :: specie_temperatures
		real, dimension  (:), allocatable, intent(OUT) :: specie_densities
		real, dimension(:,:), allocatable, intent(OUT) :: specie_pressures
		real, dimension(:,:), allocatable, intent(OUT) :: specie_energies
		real, dimension(:), allocatable, intent(OUT) :: sanitized_specie_T
		real, dimension(:,:), allocatable, intent(OUT) :: sanitized_specie_P
		real, dimension(:,:), allocatable, intent(OUT) :: sanitized_specie_E
		real, dimension  (:), allocatable :: specie_testarray

            fmt = '(2' // trim(dbl) // ')'
			read(fileUnit, fmt) density_steps , temperature_steps
			io_list = io_list + 1

			specie_ntemp = int(temperature_steps)
			specie_ndens = int(density_steps)

			if (specie_ntemp <= 0) then
				call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME temperature grid found')
			end if

			if (specie_ndens <= 0) then
				call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME density grid found')
			end if

			total_length = specie_ndens + specie_ntemp + 2 * (specie_ndens*specie_ntemp)
			! The total length of 1D array for entire specie table.

			allocate(specie_testarray(total_length))
			backspace fileUnit	! go back one line to reread the first denisity values. 

            write(dummyLine,'(I2)') 2*lenWord
            fmt = '('// trim(dummyLine) //'X,3' // trim(dbl) // ',5X)'
			read(fileUnit, fmt) (specie_testarray(d), d=1,3)
            fmt = '(5' // trim(dbl) // ',5X)'
			read(fileUnit, fmt) (specie_testarray(d), d=4,total_length)

			allocate(specie_temperatures(specie_ntemp))
			allocate(specie_densities(specie_ndens))
			allocate(specie_pressures(specie_ndens,specie_ntemp))
			allocate(specie_energies(specie_ndens,specie_ntemp))

			! Convert GPa to Ergs/cc:
			GPA_TO_ERGCC = 1.0e+10

			! Convert MJ/kg to Ergs/g:
			MJKG_TO_ERGG = 1.0e+10

			! Convert MJ/kg to Ergs/cc:
			MJKG_TO_ERGCC = 1.0e+10

			specie_densities(1:specie_ndens) = specie_testarray(1:specie_ndens)
			current_position = specie_ndens
			specie_temperatures(1:specie_ntemp) = specie_testarray(current_position+1:current_position+specie_ntemp)
			current_position = current_position + specie_ntemp

			d = current_position
			t = current_position + (specie_ndens * specie_ntemp)

			do j = 1, specie_ntemp
				do i = 1, specie_ndens
					d = d + 1
					t = t + 1
					specie_pressures(i,j) = specie_testarray(d) * GPA_TO_ERGCC
					specie_energies(i,j) = specie_testarray(t) * MJKG_TO_ERGCC
				end do
			end do


			lowerTempIndex = negativeCheck(specie_pressures, specie_energies, specie_ndens, specie_ntemp)

			call cutTables(specie, specie_pressures, specie_energies, specie_temperatures, &
						   specie_densities, specie_ndens, specie_ntemp, lowerTempIndex,   &
						   sanitized_specie_T, sanitized_specie_P, sanitized_specie_E)

			deallocate(specie_testarray)

		end subroutine specie_tables

	integer function negativeCheck(pressures, energies, ndens, ntemp) result (lowerTempIndex)

		!***** Negative evaluation
		! This will identify solid matter entries in the 303 and 304 tables
		! Parameters:
		! -----------
		!     - pressures    : int, # of Common Grid's temperature points
		!     - energies     : int, # of temperature points in 303 or 304
		!     - ndens        : int, # of density points in 303 or 304
		!     - ntemp        : int, # of temperature points in 303 or 304
		! Returns:
		!     - lowerTempIndex : int, first point where the material is no longer solid
		! -----------
		!*****

		implicit none

		integer, intent (in) :: ndens, ntemp
		real, dimension(ndens,ntemp), intent (in) :: pressures, energies

		integer :: t, d, newTemp, startingIndex
		integer :: tempPresIndex, tempEnerIndex ! Temporary arrays used for comparison
		logical :: pressureCheck, energyCheck

			!	Presently, the loops below search backwards for the first 
			!	instance of a negative value and saves the temperature index.

			lowerTempIndex = -1
			tempPresIndex  = -1
			tempEnerIndex  = -1
			pressureCheck  = .false.
			energyCheck    = .false.

			!   Will loop through each table backwards until the start of the matrix
			do d = ndens, 1, -1 
				do t = ntemp, 1, -1
					if ( ( pressures(d,t) < 0 ).and.( pressureCheck .eqv. .false. ) ) then
						pressureCheck = .true.
						tempPresIndex = t ! Save new lowest temp index for pressures
						print '(A,I4,I4)', ' Solid-state 303 entries at P(d, t):', d, t
					end if
					if ( ( energies(d,t) < 0 ).and.( energyCheck .eqv. .false. ) ) then
						energyCheck = .true.
						tempEnerIndex = t ! Save new lowest temp index for energies
						print '(A,I4,I4)', ' Solid-state 304 entries at E(d, t):', d, t
					end if
				! and now we are looping backwards through the loop
				end do
			end do

			lowerTempIndex = max( -1, tempPresIndex, tempEnerIndex )

	end function negativeCheck

	subroutine cutTables(specie, pressures, energies, temperatures, &
						 densities, ndens, ntemp, lowerTempIndex,   &
						 sanitized_T, sanitized_P, sanitized_E)

	!***** Cuts tables
	! This will be trimming the relevant (303-ion, 304-electron) tables
	! Parameters:
	! -----------
	!     - specie       : int, the TBLID (either 303 or 304)
	!     - pressures    : int, # of Common Grid's temperature points
	!     - energies     : int, # of temperature points in 303 or 304
	!     - temperatures : 1D array of the temperature points in 303 or 304
	!     - densities    : 1D array of the density points in 303 or 304
	!     - ndens        : int, # of density points in 303 or 304
	!     - ntemp        : int, # of temperature points in 303 or 304
	!     - lowerTempIndex : int, first point where the material is no longer solid
	! Returns (to "specie_table" subroutine):
	!     - sanitized_T  : 1D array containing temperatures for non-solid entries
	!	  - sanitized_P  : 2D array containing pressures for non-solid entries
	!     - sanitized_E  : 2D array containing energies for non-solid entries
	! -----------
	!*****

	implicit none

	integer, intent (IN) :: ndens, lowerTempIndex
	integer, intent (inout) :: ntemp
	character (len = 27) :: filename_sanitized
	real, dimension(ntemp), intent (IN) :: temperatures
	real, dimension  (ndens), intent(IN) :: densities
	real, dimension(ndens,ntemp), intent (IN) :: pressures, energies
	real, dimension(:), allocatable, intent (OUT) :: sanitized_T
	real, dimension(:,:), allocatable, intent (OUT) :: sanitized_P, sanitized_E
	integer :: specie, newTemp, startingIndex, i, j, k
	real, allocatable :: temp_array(:, :)

		if (lowerTempIndex .NE. -1) then

			newTemp = ntemp - lowerTempIndex  ! Size of *new* ntemp; returned in place of ntemp.
			startingIndex = lowerTempIndex + 1

			allocate(sanitized_T(newTemp))
			allocate(sanitized_P(ndens,newTemp))
			allocate(sanitized_E(ndens,newTemp))

			! Currently cutting both the pressure & energy matrices, as well as the temperature array.

			sanitized_T(1:newTemp) = temperatures(startingIndex:ntemp)
			sanitized_P(1:ndens, 1:newTemp) = pressures(1:ndens, startingIndex:ntemp)
			sanitized_E(1:ndens, 1:newTemp) = energies(1:ndens, startingIndex:ntemp)

			ntemp = newTemp

			! end of trimming tables

			print '(A,I3,A,I4,A,F15.0,A)', &
			' Initializing FLASH using ', specie, &
			' minimum temperature at entry point:', startingIndex, &
			' and T_min =', sanitized_T(1), ' K'

		else

			startingIndex = 0

			allocate(sanitized_T(ntemp))
			allocate(sanitized_P(ndens,ntemp))
			allocate(sanitized_E(ndens,ntemp))

			sanitized_T(1:ntemp) = temperatures(1:ntemp)
			sanitized_P(1:ndens, 1:ntemp) = pressures(1:ndens, 1:ntemp)
			sanitized_E(1:ndens, 1:ntemp) = energies(1:ndens, 1:ntemp)

			print '(A,I3,A)', ' Table ', specie, ' contains no solid matter entries'

		end if

	end subroutine cutTables

end subroutine eos_tabReadSesameTables
