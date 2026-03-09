!! TODO: READ ONE OF ADAM'S ACTUAL SESAME TABLES AND LINK WITH eos_tabReadSesameTables.f90

! subroutine testReader
subroutine testReader(ion_ndens, ion_ntemp, &
                      ele_ndens, ele_ntemp, &
                      ion_densities, cut_ion_temp, &
                      ele_densities, cut_ele_temp, &
                      cut_ion_press, cut_ion_ener, &
                      cut_ele_press, cut_ele_ener, &
                      Z, A, Zion)

! call terSetup(ion_pressure, ion_energy, ion_density, ion_tmpertr, ion_ndens, ion_ntemp, &
!               ele_pressure, ele_energy, ele_density, ele_tmpertr, ele_ndens, ele_ntemp, &
!               terpol_ipress, terpol_iener, terpol_epress, terpol_eener, terpol_ndens, &
!               terpol_ntemp, Z, A, Zion)

  use Eos_data,         ONLY :  eos_smallT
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
                                eosT_oneVarTablePT
  use Driver_interface,  ONLY : Driver_abortFlash
  use Logfile_interface, ONLY : Logfile_stampMessage
  ! #include "terSetup.f90"

  implicit none

#define PERI_DEBUG 1

  integer :: b, c, d, e, f, g, h, i, j, n, t, NC
  ! integer :: xGrid_ele, xGrid_ion, yGrid_ele, yGrid_ion
  integer :: fileUnit, ut_getFreeFileUnit

  ! integer :: DX, DY
  ! integer :: DENS_E1, TEMP_E1, DENS_I1, TEMP_I1
  ! integer :: DENS_E2, TEMP_E2, DENS_I2, TEMP_I2
  ! integer :: ELE_P_END, ELE_E_END, ION_P_END, ION_E_END

  integer, intent(IN) :: ion_ntemp, ion_ndens, ele_ntemp, ele_ndens !, maxRes

  real, dimension(ion_ndens, ion_ntemp), intent(IN) :: cut_ion_press, cut_ion_ener
  real, dimension(ele_ndens, ele_ntemp), intent(IN) :: cut_ele_press, cut_ele_ener

  real, dimension(ion_ndens), intent(IN) :: ion_densities
  real, dimension(ion_ntemp), intent(IN) :: cut_ion_temp
  real, dimension(ele_ndens), intent(IN) :: ele_densities
  real, dimension(ele_ntemp), intent(IN) :: cut_ele_temp

  real, dimension(:,:), allocatable :: ele_pressure, ele_energy, ion_pressure, ion_energy
  real, dimension(:,:), allocatable :: terpol_ipress, terpol_iener, terpol_epress, terpol_eener
  real, dimension(:)  , allocatable :: ele_density, ele_tmpertr, ion_density, ion_tmpertr

  real, intent (in) :: Z, A
  real, dimension(:), allocatable, intent (out) :: Zion

  integer :: terpol_ndens, terpol_ntemp
  ! real, dimension(:)  , allocatable :: ele_preArray, ele_eneArray, ion_preArray, ion_eneArray
!

  ! fileUnit = ut_getFreeFileUnit ()
  ! open (unit = fileUnit , file = tableName)
  !
  ! read(fileUnit, '(4I2,72X)') DENS_E, TEMP_E, DENS_I, DENS_I				!! Density and Temperature points for 303, 304
  ! read(fileUnit, '(4I2,72X)') ELE_P_END, ELE_E_END, ION_P_END, ION_E_END	!! Number of Pressure and Energy points for 303, 304
  ! read(fileUnit, '(5E15.8,5X)') (ele_density(a), a=1,DENS_E)
  ! read(fileUnit, '(5E15.8,5X)') (ele_tmpertr(b), b=1,TEMP_E)
  ! read(fileUnit, '(5E15.8,5X)') (ion_density(c), c=1,DENS_I)
  ! read(fileUnit, '(5E15.8,5X)') (ion_tmpertr(d), d=1,TEMP_I)
  ! read(fileUnit, '(5E15.8,5X)') (ele_preArray(e), e=1,ELE_P_END)
  ! read(fileUnit, '(5E15.8,5X)') (ele_eneArray(f), f=1,ELE_E_END)
  ! read(fileUnit, '(5E15.8,5X)') (ion_preArray(g), g=1,ION_P_END)
  ! read(fileUnit, '(5E15.8,5X)') (ion_eneArray(h), h=1,ION_E_END)

! ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ !

! ion_ndens !! grid resolution in x
! ion_ntemp !! grid resolution in y
! ele_ndens
! ele_ntemp

! ion_densities(1:ion_ndens) !! ACTUAL ENTRIES PER GRIP POINT
! ion_temperatures(1:ion_ntemp)

! ele_densities(1:ele_ndens)
! ele_temperatures(1:ele_ntemp)

! i,j goes from 1 to ion/ele_ndens/ntemp

! ion_pressures(i,j) WE NOW START WITH THE 2D ARRAY
! ion_energies(i,j)
! ele_pressures(i,j)
! ele_energies(i,j)

allocate(ele_pressure(ele_ndens,ele_ntemp))
allocate(ele_energy(ele_ndens,ele_ntemp))

! print *, 'Size and dimesions of P_ELE at COMMON GRID', size(ele_pressure), ele_ndens,ele_ntemp
! print *, 'Size and dimesions of sanitized P_ELE', size(cut_ele_press)
! print *, ''
! print *, 'Size and dimesions of E_ELE at COMMON GRID', size(ele_energy), ele_ndens,ele_ntemp
! print *, 'Size and dimesions of sanitized E_ELE', size(cut_ele_ener)

ele_pressure = cut_ele_press
ele_energy = cut_ele_ener

! ^^^

allocate(ion_pressure(ion_ndens,ion_ntemp))
allocate(ion_energy(ion_ndens,ion_ntemp))

! print *, 'Size and dimesions of P_ION at COMMON GRID', size(ion_pressure), ion_ndens,ion_ntemp
! print *, 'Size and dimesions of sanitized P_ION', size(cut_ion_press)
! print *, ''
! print *, 'Size and dimesions of E_ION at COMMON GRID', size(ion_energy), ion_ndens,ion_ntemp
! print *, 'Size and dimesions of sanitized E_ION', size(cut_ion_ener)

ion_pressure = cut_ion_press
ion_energy = cut_ion_ener

! print *, 'This is what we ACTUALLY feed to the interpolation routine:'

! do i = 1, ion_ndens
!   do j = 1, ion_ntemp
!     print *, 'density index and value ', i, ion_densities(i), &
!     'temperature index and value', j, ion_temperatures(j), &
!     'pressure entry (i,j)', ion_pressure(i,j)
!   end do
! end do

! ^^^

allocate(ele_density(ele_ndens))
allocate(ele_tmpertr(ele_ntemp))

ele_density = ele_densities
ele_tmpertr = cut_ele_temp

! ^^^

allocate(ion_density(ion_ndens))
allocate(ion_tmpertr(ion_ntemp))

ion_density = ion_densities
ion_tmpertr = cut_ion_temp

! ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ !

!! Minimum range of densities and temperatures

  ! DENS_E1 = 1
  ! TEMP_E1 = 1
  ! DENS_I1 = 5
  ! TEMP_I1 = 5

!! Maximum range of densities and temperatures

  ! DENS_E2 = 15
  ! TEMP_E2 = 15
  ! DENS_I2 = 25
  ! TEMP_I2 = 25

!! Grid resolution (as in how many points):

  ! DX = 1 ! For density
  ! DY = 1 ! For temperature

!! Grid range (can be fixed later to vary, here simple)

  ! xGrid_ele = DENS_E2 - DENS_E1 + 1
  ! xGrid_ion = DENS_I2 - DENS_I1 + 1
  ! yGrid_ele = TEMP_E2 - TEMP_E1 + 1
  ! yGrid_ion = TEMP_I2 - TEMP_I1 + 1

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Grid sizes for ELECTRONS"
!   print *, "xGrid_ele, yGrid_ele:", xGrid_ele, yGrid_ele
!   print *, " "
!   print *, "Grid sizes for IONS"
!   print *, "xGrid_ion, yGrid_ion:", xGrid_ion, yGrid_ion
!   print *, " "
! #endif

!   n = 0
!   t = 0

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Grid sizes defined"
!   print *, " "
!   print *, "Initialize density and temperature entry points:", .TRUE.
!   print *, " "
! #endif

  ! allocate(ele_pressure(xGrid_ele,yGrid_ele))
  ! allocate(ele_energy(xGrid_ele,yGrid_ele))
  ! allocate(ion_pressure(xGrid_ion,yGrid_ion))
  ! allocate(ion_energy(xGrid_ion,yGrid_ion))

  ! allocate(ele_density(xGrid_ele))
  ! allocate(ele_tmpertr(yGrid_ele))
  ! allocate(ion_density(xGrid_ion))
  ! allocate(ion_tmpertr(yGrid_ion))

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Test arrays allocated in testReader.F90"
!   print *, " "
! #endif

!   do j = 1, yGrid_ele
! 	  do i = 1, xGrid_ele
! 		  n = n + 1
! 		  t = t + 1
!       ele_density(i) = DENS_E1 + (i - 1) * DX
!       ele_tmpertr(j) = TEMP_E1 + (j - 1) * DY
! 		  ele_pressure(i,j) = DENS_E1 + (i - 1) * DX + TEMP_E1 + (j - 1) * DY !! ele_preArray(n)
! 		  ele_energy(i,j) = DENS_E1 + (i - 1) * DX + TEMP_E1 + (j - 1) * DY !! ele_eneArray(t)
! 	  end do
!   end do

!   n = 0
!   t = 0

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Restart density and temperature entry points", .TRUE.
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Test ele_pressure array in testReader.F90", ele_pressure
!   print *, " "
!   print *, "Test ele_energy array in testReader.F90", ele_energy
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Test ele_density array in testReader.F90", ele_density
!   print *, " "
!   print *, "Test ele_temperature array in testReader.F90", ele_tmpertr
!   print *, " "
! #endif

  ! do j = 1, yGrid_ion
	!   do i = 1, xGrid_ion
	! 	  n = n + 1
	! 	  t = t + 1
  !     ion_density(i) = DENS_I1 + (i - 1) * DX
  !     ion_tmpertr(j) = TEMP_I1 + (j - 1) * DY
	! 	  ion_pressure(i,j) = DENS_I1 + (i - 1) * DX + TEMP_I1 + (j - 1) * DY !! ion_preArray(n)
	! 	  ion_energy(i,j) = DENS_I1 + (i - 1) * DX + TEMP_I1 + (j - 1) * DY !! ion_eneArray(t)
  ! 	end do
  ! end do

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Test ion_pressure array in testReader.F90", ion_pressure
!   print *, " "
!   print *, "Test ion_energy array in testReader.F90", ion_energy
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Test ion_density array in testReader.F90", ion_density
!   print *, " "
!   print *, "Test ion_temperature array in testReader.F90", ion_tmpertr
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   open ( 8, FILE="inputTestION.txt" )
!   open ( 9, FILE="inputTestELE.txt" )

!   print *, " "

!   do j = 1, yGrid_ele
! 	  do i = 1, xGrid_ele
!       write (9, *) ele_density(i), ele_tmpertr(j), ele_pressure(i,j), ele_energy(i,j)
!     end do
!   end do

!   do j = 1, yGrid_ion
! 	  do i = 1, xGrid_ion
!       write (8, *) ion_density(i), ion_tmpertr(j), ion_pressure(i,j), ion_energy(i,j)
!     end do
!   end do

!   print *, " "
!   print *, "inputTestION.txt and inputTestELE.txt written"
!   print *, " "
! #endif

  ! print *, "Populating initial test arrays complete in testReader.F90; now calling terSetup.F90"

!! THIS NC NEEDS TO CHANGE WITH ACTUAL GRID RESOLUTION...

  ! NC = max(DENS_E, TEMP_E, DENS_I, TEMP_I) - 1
  ! NC = max(xGrid_ele, xGrid_ion, yGrid_ele, yGrid_ion)
  NC = max(ion_ntemp, ion_ndens, ele_ntemp, ele_ndens)
  
  terpol_ndens = NC !maxRes
  terpol_ntemp = NC !maxRes

allocate(terpol_eener(terpol_ndens,terpol_ntemp))
allocate(terpol_epress(terpol_ndens,terpol_ntemp))
allocate(terpol_iener(terpol_ndens,terpol_ntemp))
allocate(terpol_ipress(terpol_ndens,terpol_ntemp))

! print *, allocated(terpol_eener)

call terSetup(ion_pressure, ion_energy, ion_density, ion_tmpertr, ion_ndens, ion_ntemp, &
              ele_pressure, ele_energy, ele_density, ele_tmpertr, ele_ndens, ele_ntemp, &
              terpol_ipress, terpol_iener, terpol_epress, terpol_eener, terpol_ndens, &
              terpol_ntemp, Z, A, Zion)

end subroutine testReader