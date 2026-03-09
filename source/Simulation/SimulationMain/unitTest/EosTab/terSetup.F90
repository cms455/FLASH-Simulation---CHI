!! ITEMS:
!! #1 MAKE THIS LOOK LIKE A REAL SUBROUTINE
!! #2 CREATE A PROGRAM THAT CALLS THIS SUBROUTINE
!! ADD INPUTS And OUTPUTS -- NOT to be added into the sesame reader
subroutine terSetup(ion_pressures, ion_energies, ion_densities, ion_temperatures, ion_ndens, ion_ntemp, &
					 ele_pressures, ele_energies, ele_densities, ele_temperatures, ele_ndens, ele_ntemp, &
					 terpol_ipress, terpol_iener, terpol_epress, terpol_eener, terpol_ndens, terpol_ntemp)
          
  implicit none

#define PERI_DEBUG 1

  integer :: i, j, ell

  character (len=10) :: FLAG

  integer, intent(IN) :: ion_ndens, ion_ntemp, ele_ndens, ele_ntemp
  integer, intent(IN) :: terpol_ndens , terpol_ntemp

  integer, dimension(:), allocatable :: array1L, array1R, array1U, array1D
  integer, dimension(:), allocatable :: array2L, array2R, array2U, array2D

  real :: LDENS, UDENS, LTEMP, UTEMP, deltaX, deltaY

  real, dimension(:), allocatable :: intCdens, intCtemp

  real, dimension(ion_ndens, ion_ntemp), intent(IN) :: ion_pressures, ion_energies
  real, dimension(ele_ndens, ele_ntemp), intent(IN) :: ele_pressures, ele_energies

  real, dimension(ion_ndens), intent(IN) :: ion_densities
  real, dimension(ion_ntemp), intent(IN) :: ion_temperatures
  real, dimension(ele_ndens), intent(IN) :: ele_densities
  real, dimension(ele_ntemp), intent(IN) :: ele_temperatures

  real, dimension(ion_ndens*ion_ntemp) :: ion_pr_1D, ion_en_1D
  real, dimension(ele_ndens*ele_ntemp) :: ele_pr_1D, ele_en_1D

  real, dimension(terpol_ndens,terpol_ntemp), intent(INOUT) :: terpol_ipress, terpol_iener
  real, dimension(terpol_ndens,terpol_ntemp), intent(INOUT) :: terpol_epress, terpol_eener

  logical :: overlap

!! SINGLE EXCLAMATION MARKS: COMMENTED OUT CODE. DO. NOT. DELETE.
!! Slicing, negative check already complete
!
!! call cutTables(ion_pressures, ion_energies, ion_temperatures, ion_ndens, ion_ntemp, lowerTempIndex)
!! call cutTables(ele_pressures, ele_energies, ele_temperatures, ele_ndens, ele_ntemp, lowerTempIndex)

!! Here is where the interpolation process actually begins. It will be repeated for the ion_pressures and *_energies,
!! and the electron_pressures and *_energies. Firstly 2 times, to create one "common" or C grid for the ion pressures
!! and energies, and one C grid for the electron pressures and energies, and then maybe(?) a third time, to match the
!! two C grids into a third C grid.
!
!! First check if tables are messed up *logically*. That is, are the tables non-degenerate?
!! Do the soon-to-be interpolated table inputs, after read into and cleared of any negative
!! actually overlap to allow for the interpolation to proceed?

  overlap = .TRUE.

!! gridT1: taken from lines 6 (temp)
!! gridN1: taken from lines 6 (dens)
!! gridT2: taken from lines 7 (temp)
!! gridN2: taken from lines 7 (dens)

!! G1T: LAST GRID POINT OF TEMPERATURE OF GRID 1
!! G2T: LAST GRID POINT OF TEMPERATURE OF GRID 2
!! G1N: LAST GRID POINT OF DENSITY OF GRID 1
!! G2N: LAST GRID POINT OF DENSITY OF GRID 2

!  if ( (grid1T(1).EQ.grid1T(G1T) ).OR.( grid1N(1).EQ.grid1N(G1N) ).OR.(  grid2T(1).EQ.grid2T(G2T)  ).OR.( grid2N(1).EQ.grid2N(G2N) ) ) then
!    overlap = .FALSE.
!    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: degenerate grid in EOS file. EXIT')
!  end if
!
!  if ( ( grid1N(1).GE.grid2N(G2N) ).OR.( grid1N(G1N).GE.grid2N(1) ) ) then
!    overlap = .FALSE.
!    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: grids are out of L/R bounds. EXIT')
!  end if
!
!  if ( ( grid1T(G1T).GE.grid2T(1) ).OR.( grid2T(G2T).GE.grid1T(G1T) ) ) then
!    overlap = .FALSE.
!    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: grids are out of U/L bounds. EXIT')
!  end if

  print *, 'Starting bi-linear interpolation:', overlap

  allocate(intCdens(terpol_ndens)) !! GRID POINTS FOR C-GRID. TEMPERATURE AND DENSITY AXES HAVE NC LENGTH.
  allocate(intCtemp(terpol_ntemp))

  allocate(array1L(terpol_ndens))
  allocate(array1R(terpol_ndens))
  allocate(array1D(terpol_ntemp))
  allocate(array1U(terpol_ntemp))

  allocate(array2L(terpol_ndens))
  allocate(array2R(terpol_ndens))
  allocate(array2D(terpol_ntemp))
  allocate(array2U(terpol_ntemp))

#ifdef PERI_DEBUG
	PRINT *, "Arrays allocated in terSetup.F90"
#endif

!! INTERPOLATING GRID C

!! OLD FIXED GRIDS
! do i = 1, terpol_ndens
!   intCdens(i) = i + 0.5
! end do

! do i = 1, terpol_ntemp
!   intCtemp(i) = i + 0.5
! end do

!! DYNAMIC GRIDS
LDENS = max(ele_densities(1),ion_densities(1))
UDENS = min(ele_densities(ele_ndens),ion_densities(ion_ndens))
LTEMP = max(ele_temperatures(1),ion_temperatures(1))
UTEMP = min(ele_temperatures(ele_ntemp),ion_temperatures(ion_ntemp))

! print *, 'terpol_ndens', terpol_ndens

! print *, 'For UDENS, we need MAX of:'
! print *, 'ele_densities(ele_ndens)', ele_densities(ele_ndens)
! print *, 'ion_densities(ion_ndens)', ion_densities(ion_ndens)
! print *, 'ele_ndens, ion_ndens', ele_ndens, ion_ndens
! print *, 'UDENS', UDENS

! print *, 'For LDENS, we need MIN of:'
! print *, 'ele_densities(1)', ele_densities(1)
! print *, 'ion_densities(1)', ion_densities(1)
! print *, 'LDENS', LDENS

deltaX = (UDENS-LDENS) / terpol_ndens !! Q: Is it correct? CHECK == YES
deltaY = (UTEMP-LTEMP) / terpol_ntemp

! print *, 'deltaX', deltaX
! print *, 'deltaY', deltaY

! ell = 1

! do i = 1, terpol_ndens
!   intCdens(i) = LDENS + (i - 0.5) * deltaX

!   if (ell < terpol_ndens) then
!     print *, 'i, intCdens(i)', i, intCdens(i)
!   end if

!   ell = ell + 5
! end do

! print *, 'i, intCdens(i)', terpol_ndens, intCdens(terpol_ndens)

! STOP

do i = 1, terpol_ndens
  intCdens(i) = LDENS + (i - 0.5) * deltaX
end do

do i = 1, terpol_ntemp
  intCtemp(i) = LTEMP + (i - 0.5) * deltaY
end do

! open ( 5, FILE="analyticSolutionCgrid.txt" )

! ! print *, " "

! write (5, *) "        ", "intCdens", "                  ", "intCtemp", "              ", "intCdens+intCtemp"

! do i = 1, terpol_ndens
!   do j = 1, terpol_ntemp
!     ! print *, intCdens(j), intCtemp(j)
!     write (5, *) intCdens(i), intCtemp(j), intCdens(i)+intCtemp(j)
!   end do
! end do

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Writing analytic Solution for ''Common'' grid..."
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Information about the interpolation ''Common'' grid"
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Diagnostic information ele_ndens, ion_ndens", ele_ndens, ion_ndens
!   print *, "Diagnostic information ele_ntemp, ion_ntemp", ele_ntemp, ion_ntemp
!   print *, " "
!   print *, "Diagnostic information ele_densities(1)=",ele_densities(1)
!   print *, "Diagnostic information ele_densities(ele_ndens)=",ele_densities(ele_ndens)
!   print *, "Diagnostic information ion_densities(1)=",ion_densities(1)
!   print *, "Diagnostic information ion_densities(ion_ndens)=",ion_densities(ion_ndens)
!   print *, " "
!   print *, "Diagnostic information ele_densities", ele_densities
!   print *, " "
!   print *, "Diagnostic information ion_densities", ion_densities
!   print *, " "
!   print *, "Common grid DENS lower bound", LDENS
!   print *, "Common grid DENS upper bound", UDENS
!   print *, "Common grid TEMP upper bound", LTEMP
!   print *, "Common grid TEMP upper bound", UTEMP
!   print *, " "
!   print *, "Common grid DX", deltaX
!   print *, "Common grid DY", deltaY
!   print *, " "
! #endif

! #ifdef PERI_DEBUG
!   print *, " "
!   print *, "Common grid DENS array", intCdens
!   print *, " "
!   print *, "Common grid TEMP array", intCtemp
!   print *, " "
! #endif

!! n = max(nA, nB) -- also a runtime parameter
!! Lx(y) = max(LA,LB)
!! Ux(y) = min(UA,UB)
!! Between L and U we need to bound ALL points. So do *not* assign
!!values on the vertices; instead, use the middle of the cells for inclusivity:
!! loc_i = L + Dx/2 + (i-1)*Dx OR loc_i = L + (i-1/2)*Dx
!! Here we keep the same spacing as between vertices, yet we include the 1st half-step.
!! Print statements again everywhere.
!
!! For the WD simulations.
!! MORE DIFFUSIVE SOLVER FOR HYDRO (HLL, Hybrid),
!! or minmod (diffusive) slope limiter, or LOWER CFL.
!
!! ele_density(1) -- DENS_E(min)
!! ele_tmpertr(1) -- TEMP_E(min)
!! ion_density(1) -- DENS_I(min)
!! ion_tmpertr(1) -- TEMP_I(min)
!
!! ele_density(DENS_E) -- DENS_E(min)
!! ele_tmpertr(TEMP_E) -- TEMP_E(min)
!! ion_density(DENS_I) -- DENS_I(min)
!! ion_tmpertr(TEMP_I) -- TEMP_I(min)
!
!! CDENS_min is max(ele_density(1),ion_density(1))
!! CDENS_max is min(ele_density(DENS_E),ion_density(DENS_I))
!
!! CTEMP_min is max(ele_tmpertr(1),ion_tmpertr(1))
!! CTEMP_max is min(ele_tmpertr(DENS_E),ion_tmpertr(DENS_I))

!! TABLE 303
  FLAG = 'ION PRESS'
  ! print *, ion_pressures
  ! STOP
  call transform(FLAG, ion_pressures, ion_ndens, ion_ntemp, ion_pr_1D)
  call transform(FLAG, ion_energies, ion_ndens, ion_ntemp, ion_en_1D)
  FLAG = 'ELE PRESS'
  call transform(FLAG, ele_pressures, ele_ndens, ele_ntemp, ele_pr_1D)
  call transform(FLAG, ele_energies, ele_ndens, ele_ntemp,  ele_en_1D)

! #ifdef PERI_DEBUG
!   PRINT *, " "
! 	PRINT *, "1D ele_pressures", ele_pr_1D
!   PRINT *, " "
!   PRINT *, "1D ele_energies", ele_en_1D
!   PRINT *, " "
!   PRINT *, "1D ion_pressures", ion_pr_1D
!   PRINT *, " "
!   PRINT *, "1D ion_energies", ion_en_1D
!   PRINT *, " "
! #endif

#ifdef PERI_DEBUG
	PRINT *, "Transform species properties in 1D complete"
#endif

! #ifdef PERI_DEBUG
!   PRINT *, " "
! 	PRINT *, "ele_densities", ele_densities
!   PRINT *, " "
!   PRINT *, "ele_temperatures", ele_temperatures
!   PRINT *, " "
! #endif

  call coord(FLAG, terpol_ndens, ele_ndens, intCdens, ele_densities, array1L, array1R)
  ! print *, 'array1L', array1L
  ! print *, 'array1R', array1R
  call coord(FLAG, terpol_ntemp, ele_ntemp, intCtemp, ele_temperatures, array1D, array1U)

#ifdef PERI_DEBUG
  PRINT *, " "
	PRINT *, "Electron grid coordinates initialized"
  PRINT *, " "
#endif

  PRINT *, "Calling terpol subroutine in terSetup.F90 for ELECTRON PRESSURE"

  FLAG = 'ELE PRESS'
  call terpol(FLAG, array1L, array1R, array1D, array1U, &
			  ele_pr_1D, ele_ndens, ele_ntemp, &
			  ele_densities, ele_temperatures, &
        terpol_ndens, terpol_ntemp,      &
			  intCdens, intCtemp, terpol_epress)

  

  PRINT *, "Calling terpol subroutine in terSetup.F90 for ELECTRON ENERGY"

  FLAG = 'ELE ENERG'
  call terpol(FLAG, array1L, array1R, array1D, array1U, &
			  ele_en_1D , ele_ndens, ele_ntemp, &
			  ele_densities, ele_temperatures, &
        terpol_ndens, terpol_ntemp,      &
			  intCdens, intCtemp, terpol_eener)

!! TABLE 304

! #ifdef PERI_DEBUG
!   PRINT *, " "
!   PRINT *, "ion_densities", ion_densities
!   PRINT *, " "
!   PRINT *, "ion_temperatures", ion_temperatures
!   PRINT *, " "
! #endif
        
  call coord(FLAG, terpol_ndens, ion_ndens, intCdens, ion_densities   , array2L, array2R)
  call coord(FLAG, terpol_ntemp, ion_ntemp, intCtemp, ion_temperatures, array2D, array2U)

 !subroutine coord(FLAG, NC, NT, intC, intT, neighborL, neighborR)

#ifdef PERI_DEBUG
  PRINT *, " "  
	PRINT *, "Ion grid coordinates initialized"
  PRINT *, " "
#endif

PRINT *, "Calling terpol subroutine in terSetup.F90 for ION PRESSURE"

FLAG = 'ION PRESS'
  call terpol(FLAG, array2L, array2R, array2D, array2U, &
			  ion_pr_1D, ion_ndens, ion_ntemp, &
			  ion_densities, ion_temperatures, &
        terpol_ndens, terpol_ntemp,      &
			  intCdens, intCtemp, terpol_ipress)

PRINT *, "Calling terpol subroutine in terSetup.F90 for ION ENERGY"

FLAG = 'ION ENERG'
  call terpol(FLAG, array2L, array2R, array2D, array2U, &
			  ion_en_1D, ion_ndens, ion_ntemp, &
			  ion_densities, ion_temperatures, &
        terpol_ndens, terpol_ntemp,      &
			  intCdens, intCtemp, terpol_iener)

  ! call terpol(FLAG, LEFT, RIGHT, DOWN, UP, &
  !             INPUT1D, t_ndens, t_ntemp, &
  !             DENS, TEMP, &
  !             c_ndens, c_ntemp, &
  !             intCdens, intCtemp, OUTPUT2D)

        ! print *, 'last bit to check'
        ! do i = 1, terpol_ndens
        !   do j = 1, terpol_ntemp
        !     print *, intCdens(i), intCtemp(j), terpol_ipress(i,j), intCdens(i)+intCtemp(j)
        !   enddo
        ! enddo

  open ( 10, FILE="outputSesameTestION.txt" )
  open ( 11, FILE="outputSesameTestELE.txt" )

  ! print *, " "

  do i = 1, terpol_ndens
    do j = 1, terpol_ntemp
      ! if ((terpol_ipress(i,j).EQ.(intCdens(i)+intCtemp(j))).AND.(terpol_iener(i,j).EQ.(intCdens(i)+intCtemp(j)))) then
      ! print *, intCdens(i), intCtemp(j), terpol_ipress(i,j), terpol_iener(i,j), intCdens(i)*intCtemp(j) !size(terpol_ipress), size(terpol_iener)
      write (10, *) intCdens(i), intCtemp(j), terpol_ipress(i,j), terpol_iener(i,j)
      ! else
        ! write (10, *) terpol_ipress(i,j), terpol_iener(i,j), intCdens(i)+intCtemp(j), "FAILURE !!", &
        ! " ", "ION PRESSURE DIFFERENCE is ", terpol_ipress(i,j)-(intCdens(i)+intCtemp(j)), &
        ! " ", "ION ENERGY DIFFERENCE is ", terpol_iener(i,j)-(intCdens(i)+intCtemp(j))
      ! end if
  
      ! if ((terpol_epress(i,j).EQ.(intCdens(i)+intCtemp(j))).AND.(terpol_eener(i,j).EQ.(intCdens(i)+intCtemp(j)))) then
      ! print *, i, j, size(terpol_epress), size(terpol_eener)
      write (11, *) intCdens(i), intCtemp(j), terpol_epress(i,j), terpol_eener(i,j)
      ! else
      !   write (11, *) terpol_epress(i,j), terpol_eener(i,j), intCdens(i)+intCtemp(j), "FAILURE !!", &
      !   " ", "ELE PRESSURE DIFFERENCE is ", terpol_epress(i,j)-(intCdens(i)+intCtemp(j)), &
      !   " ", "ELE ENERGY DIFFERENCE is ", terpol_eener(i,j)-(intCdens(i)+intCtemp(j))
      ! end if
    end do
  end do

  close ( 10 )
  close ( 11 )

  print *, " "
  print *, "outputSesameTestION.txt and outputSesameTestELE.txt written"
  print *, " "
  print *, "Interpolation is complete! Deallocating memory"
  print *, " "

!! CLEAR MEMORY

  deallocate(array1L)
  deallocate(array1R)
  deallocate(array1D)
  deallocate(array1U)

  deallocate(array2L)
  deallocate(array2R)
  deallocate(array2D)
  deallocate(array2U)

!! Notice to reader:
!! since the allocation uses L and R for left and right neighbors, one needs to discern that these "left" and "right" notions
!! apply only for 1D arrays of temperature and density. So the way we built the 2D matrices which we'll be interpolating, and
!! temperature constitues the y-axis, and density the x-axis. Therefore we need to get from these:
!!
!! T_0 ------------L<-*->R------------ T_MAX
!! D_0 ------------L<-*->R------------ D_MAX
!!
!! to the 2D structure, where we have "L"eft and "R"ight, as well as "U"p and "D"own. Evidently, U and D correspond to R and L
!! respectively for the temperature grid:
!!
!! T_MAX
!!   |
!!   |
!!   U
!!   ∧
!!   |
!!   * ............x
!!   |             .
!!   ∨             .
!!   D             .
!!   |             .
!!   |             .
!!  T_0            .
!!    D_0 ------L<-*->R------ D_MAX
!!
!! Here, "x" is taken for the pressure and energies arrays, using the particular combination of L, R, U, D.
!!
!! Now, we slap in basically the same approach as it is done elsewhere in FLASH.
!!
!!  ...Get the current temperature and ion number density of the species and find:
!!
!!       1) the temperature/density quadrant (T1,T2,D1,D2) boundary containing
!!          containing the species's temperature and density (x)
!!
!!       2a) the table index quadrant (i,j,k,l) of the boundary, as indicated
!!          in the figure below.
!!
!!       2b) the index quadrant, indicated by the figure ABOVE then reads:
!!          i == D, j == U, k == L, l == R
!!
!!       3) the four tabulated values (o1,o2,o3,o4)=(Q11,Q21,Q12,Q22).
!!          Q's from Wiki of bilinear interpolation.
!!
!!
!!               o3=Q12------------Q22=o4   T2 (j)
!!                    |            |
!!                    |            |
!!                    |        x   |
!!                    |            |
!!                    |            |
!!               o1=Q11------------Q21=o2   T1 (i)
!!
!!                 D1 (k)         D2 (l)
!!
!!     This reads in (x,y)==(D,T) essentially as follows:
!!      o1: (L,D)
!!      o2: (R,D)
!!      o3: (L,U)
!!      o4: (R,U)
!!
!!     In case the temperature and/or density of the species lay outside
!!     the tabulated boundaries, take the corresponding boundary values
!!     of the tables. The criteria as to when the species's temperature
!!     and density belong within the boundary are:
!!
!!                        T1 =< speciesTemperature =< T2
!!                        D1 =<   speciesDensity   =< D2
!!

contains

  subroutine transform(FLAG, t_input, t_ndens, t_ntemp, output_1D)
	implicit none
	integer :: i, j, k
  character (len=10) :: FLAG
	integer, intent (in) :: t_ndens, t_ntemp
	real, dimension(t_ndens,t_ntemp), intent(IN) :: t_input
	real, dimension(t_ndens*t_ntemp), intent(OUT) :: output_1D

	k = 0
	do i = 1, t_ndens
		do j = 1, t_ntemp
			k=k+1
			output_1D(k) = t_input(i, j)
      ! print *, k, output_1D(k)
      ! STOP
		enddo
	enddo

! #ifdef PERI_DEBUG
!   PRINT *, " "  
!   PRINT *, "Transform for", FLAG, "complete"
!   PRINT *, " "
! #endif 

  end subroutine transform

  subroutine coord(FLAG, N_OVERLAP, N_ORIGINAL, intC, intT, neighborL, neighborR)
    implicit none
    character (len=10) :: FLAG
    integer, intent (in) :: N_OVERLAP, N_ORIGINAL !! number of elements of C array and Test array (density or temperature).
    real, dimension (N_OVERLAP), intent (in) :: intC    !! "axial" array for table C
    real, dimension (N_ORIGINAL), intent (in) :: intT    !! "axial" array Test, i.e. the density, or the temperature array (separately)
    integer :: i,j                               !! counters for DO loops
    integer, dimension (N_OVERLAP), intent(OUT) :: neighborL, neighborR

  ! call coord(FLAG, terpol_ndens, ion_ndens, intCdens, ion_densities, array2L, array2R)

! #ifdef PERI_DEBUG
!     print *, "NC", NC
!     print *, "intC == grid_prop", intC
!     print *, "NT", NT
!     print *, "intT == spec_prop", intT
! #endif

    do j = 1, N_OVERLAP
      do i = 1, N_ORIGINAL-1
! #ifdef PERI_DEBUG
!   print *, "i", i
!   print *, "intC(j)", intC(j)
!   print *, "j", j
!   print *, "intT(i)", intT(i)
!   print *, "intC(j)", intC(j)
!   print *, "intT(i+1)", intT(i+1)
! #endif
        if (( intC(j)>=intT(i) ).AND.( intC(j)<=intT(i+1) )) then
            neighborL(j) = i
            neighborR(j) = i+1
            ! print *, 'i, neighborL(i):'
            ! print *, i, neighborL(j)
            ! print *, 'j, neighborR(j):'
            ! print *, j, neighborR(j)
            ! STOP
        end if
!     if (( intC(2:NC)>=intT(i) ).AND.( intC(2:NC)<=intT(i+1) )) then
!       neighborL(i) = intT(i)
!       neighborR(i) = intT(i+1)
!     end if
		  end do
    end do

! #ifdef PERI_DEBUG
!     PRINT *, " "  
!     PRINT *, "Definition of coordinates for", FLAG, "complete"
!     PRINT *, " "
! #endif 
  end subroutine coord

!	call terpol(array1L, array1R, array1D, array1U, & !!!! DONE WITH THIS LINE
!				ele_energies , ele_ndens, ele_ntemp, & !!!
!				ele_densities, ele_temperatures, &
!				intC, NC, terpol_eener)

  subroutine terpol(FLAG, LEFT, RIGHT, DOWN, UP, INPUT1D, t_ndens, &
					t_ntemp, DENS, TEMP, c_ndens, c_ntemp, intCdens, intCtemp, OUTPUT2D)
  !! LEFT is an 1D array containing all left (i-1) neighbors of i-th
  !! RIGHT is an 1D array containing all right (i+1) neighbors of i-th
  !! DOWN is an 1D array containing all low (i-1) neighbors of i-th
  !! UP is an 1D array containing all high (i+1) neighbors of i-th
  !! INPUT1D is ACTUALLY a folded 2D table (of either energies or pressures)
  !! t_ndens is the "ele_ndens", and "ion_ndens"
  !! t_ntemp is the "ele_ntemp", and "ion_ntemp"
  !! DENS will be "ele_densities" and "ion_densities"
  !! TEMP will be "ele_temperatures" and "ion_temperatures"
  !! c_ndens is "terpol_ndens", the
  !! c_ntemp is "terpol_ntemp", the
  !! intCdens is "intCdens", the
  !! intCtemp is "intCtemp", the
  !! OUTPUT2D is "terpol_iener" or "terpol_ipress" (and electrons), the interpolated
  !!table for energies and pressures on the C-grid for ions and electrons.
  
    implicit none
    integer :: i, j, k
    character (len=10) :: FLAG
    integer, dimension (c_ndens*c_ntemp) :: L1, L2, L3, L4
    integer, intent (in) :: t_ndens, t_ntemp, c_ndens, c_ntemp
    integer, dimension (c_ndens), intent (in) :: LEFT, RIGHT
    integer, dimension (c_ntemp), intent (in) :: DOWN, UP
    real :: delta, tau, O1, O2, O3, O4
    real, dimension (t_ndens), intent (in) :: DENS
    real, dimension (t_ntemp), intent (in) :: TEMP
    real, dimension(c_ndens), intent (in) :: intCdens
    real, dimension(c_ntemp), intent (in) :: intCtemp
    real, dimension (t_ndens*t_ntemp), intent (in) :: INPUT1D
    real, dimension (c_ndens, c_ntemp), intent (out) :: OUTPUT2D

    !    grid(FLAG, c_ndens, t_ntemp, PRC, SUC, c_ntemp, LEN)
    call grid(FLAG, c_ndens, t_ntemp, LEFT, DOWN, c_ntemp, L1)
    call grid(FLAG, c_ndens, t_ntemp, RIGHT, DOWN, c_ntemp, L2)
    call grid(FLAG, c_ndens, t_ntemp, LEFT, UP, c_ntemp, L3)
    call grid(FLAG, c_ndens, t_ntemp, RIGHT, UP, c_ntemp, L4)

! #ifdef PERI_DEBUG
!     print *, " "
!     print *, "L1", L1
!     print *, " "
!     print *, "L2", L2
!     print *, " "
!     print *, "L3", L3
!     print *, " "
!     print *, "L4", L4
!     print *, " "
! #endif

! #ifdef PERI_DEBUG
!     do k = 1, c_ndens
!       if (LEFT(k) > 0) then
!         print *, 'k', k, 'LEFT(k)', LEFT(k)
!         STOP
!       end if
!     end do
! #endif

! #ifdef PERI_DEBUG
!     print *, "SIZE(L1)", SIZE(L1)
!     do k = 1, 30
!       print *, 'k', k, 'L1(k)', L1(k)
!     end do
!     STOP
! #endif

    k = 0 !!! DO WE NEED THIS ???????

    do k = 1, c_ndens*c_ntemp

        j = modulo(k - 1, c_ntemp) + 1 !! remainder of int_div seen below -- This is the column number
        i = (k - 1)/c_ntemp + 1     !! integer division -- This is the row number

! #ifdef PERI_DEBUG
!     print *, " "
!     print *, "k =", k
!     print *, "i =", i
!     print *, "j =", j
!     print *, " "
! #endif
        ! print *, 'k, ', k, 'L1(k)', L1(k)
        O1 = INPUT1D(L1(k))
        O2 = INPUT1D(L2(k))
        O3 = INPUT1D(L3(k))
        O4 = INPUT1D(L4(k))

! #ifdef PERI_DEBUG
!     print *, " "
!     print *, 'counter:', k
!     print *, "Grid coordinates:", i, j
!     print *, "O1", O1
!     print *, "O2", O2
!     print *, "O3", O3
!     print *, "O4", O4
!     print *, " "
! #endif

        ! here
        delta = ( intCdens(i)-DENS(LEFT(i)) ) / ( DENS(RIGHT(i))-DENS(LEFT(i)) )
        tau   = ( intCtemp(j)-TEMP(DOWN(j)) ) / ( TEMP(UP(j))   -TEMP(DOWN(j)) )
        OUTPUT2D(i,j) = O1*(1-tau)*(1-delta) + O2*delta*(1-tau) + O3*tau*(1-delta) + O4*tau*delta

    enddo

    !! 2DOUT = transpose(reshape(psi, shape(2DOUT)))

! #ifdef PERI_DEBUG
!     PRINT *, " "  
!     PRINT *, "Interpolation for", FLAG, "complete"
!     PRINT *, " "
! #endif 

  end subroutine terpol

  subroutine grid(FLAG, c_ndens, t_ntemp, PRC, SUC, c_ntemp, LEN)
    !args
    ! PRC == PRECEEDING (LEFT(k), or RIGHT(k)) 
    ! SUC == SUCCEEDING (UP(k), or DOWN(k))
    
    implicit none
    character (len=10) :: FLAG
    integer, intent (in) :: c_ntemp, c_ndens, t_ntemp
    integer, dimension (c_ndens), intent(in) :: PRC
    integer, dimension (c_ntemp), intent(in) :: SUC
    integer, dimension (c_ndens*c_ntemp), intent(out) :: LEN
    integer :: i, j, k, l, m

! #ifdef PERI_DEBUG
!     print *, " "
!     print *, "Preceeding index", PRC
!     print *, " "
!     print *, "Succeeding index", SUC
!     print *, " "
! #endif
    k = 1
    do l = 1, c_ndens
      do m = 1, c_ntemp
        i = PRC(l)
        ! print *, 'i = ', i, 'PRC(l) = ', PRC(l), 'with l = ', l
        j = SUC(m)
        ! print *, 'j = ', j, 'SUC(m) = ',SUC(m), 'with m = ', m
        LEN(k) = (i-1)*t_ntemp+j
        ! if (i < 1) then
        !   print *, 'ERROR NEGATIVE INDEX i = ', i, ' DETECTED FOR k = ', k
        !   print *, 'ERROR NEGATIVE LEN(k) = ', LEN(k), ' DETECTED FOR k = ', k
        !   STOP
        ! else if (j < 1) then
        !   print *, 'ERROR NEGATIVE INDEX j = ', j, ' DETECTED FOR k = ', k
        !   print *, 'ERROR NEGATIVE LEN(k) = ', LEN(k), ' DETECTED FOR k = ', k
        !   STOP
        ! else if (LEN(k) < 1) then
        !   print *, 'ERROR NEGATIVE LEN(k) = ', LEN(k), ' DETECTED FOR k = ', k
        !   STOP
        ! end if
        ! print *, LEN(k)
        k = k + 1
      enddo
    enddo

! #ifdef PERI_DEBUG
!     PRINT *, " "  
!     PRINT *, "Grid definition for", FLAG, "complete"
!     PRINT *, " "
! #endif 

  end subroutine grid

end subroutine terSetup

!! CONSIDER ADDING FOR D.R.Y principle...

! subroutine gridGen(lower_bound, upper_bound, length, grid_resolution, commonGrid_points)

!   implicit none
!   integer :: i, lower_bound, upper_bound, length !! LDENS, UDENS -- (TEMP ALSO), terpol_ndens/terpol_ntemp
!   real :: grid_resolution !! deltaX, deltaY
!   real, dimension(ion_ndens), intent(IN) :: specie303_densities
!   real, dimension(ion_ntemp), intent(IN) :: specie303_temperatures
!   real, dimension(ele_ndens), intent(IN) :: specie304_densities
!   real, dimension(ele_ntemp), intent(IN) :: specie304_temperatures
!   real, dimension(length), intent(OUT) :: commonGrid_points

!   lower_bound = max(specie303_densities(1),specie304_densities(1))

! end subroutine gridGen


!!
!!  subroutine terpol(LEFT, RIGHT, DOWN, UP, 1DIN, NT, t_ndens, t_ntemp, intC, NC, 2DOUT)
!!    implicit none
!!    integer, intent (in) :: NC                      !! number of elements of C arrays.
!!    integer, intent (in) :: t_ndens, t_ntemp        !! number of "x,y" points INPUT arrays.
!!    real, dimension (NC), intent (in) :: intC       !! array C.
!!    real, dimension (NT), intent (in) :: 1DIN       !! single-D INPUT array with information.
!!    real, dimension (2*NC) :: placeholder           !! double size as C-grid ??
!!    real, dimension (NC, NC), intent (out) :: 2DOUT !! 2-D array with interpolated data.
!!    real :: Delx11, Delx21, Dely11, Dely21, placeholder_y1, placeholder_y2
!!    integer :: i,j,k                                !! counters for DO loops
!!
!!  "t" will represent ions and electrons
!!  i,j are indexing to the C grid. L,R,U,D point to the t-grid indices.
!!
!!            do k = 1, 2*NC
!!            !! Interpolation in the density (x-direction):
!!                Delx11 = (array1R(k) - j)/(array1R(k)-array1L(k)) !! THESE ARE THE DELTAS AND TAUS
!!                Delx21 = (j - array1L(k))/(array1R(k)-array1L(k))
!!                placeholder_y1 = Delx11*intT(i,j)+Delx21*intT(i+1,j)
!!                placeholder_y2 = Delx11*intT(i,j+1)+Delx21*intT(i+1,j+1)
!!
!!            !! Interpolation in the density (x-direction):
!!               Dely11 = (array2U(k) - i)/(array2U(k)-array2D(k))
!!                Dely21 = (i - array2D(k))/(array2U(k)-array2D(k))
!!                placeholder(k) = Dely11*placeholder_y1+Dely21*placeholder_y2
!!            end do
!!
!!
!!    2DOUT = transpose(reshape(placeholder, shape(2DOUT))) !! To get row-major ordering
!!
!! end subroutine terpol
