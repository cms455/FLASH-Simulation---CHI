!!****if* source/physics/Eos/EosMain/Tabulated/eos_tabEditSesameTables
!!
!! NAME
!!
!!  eos_tabEditSesameTables
!!
!! SYNOPSIS
!!
!!  call eos_tabEditSesameTables (real   (in) :: ion_pressures,
!!                                real   (in) :: ion_energies,
!!                                real   (in) :: ion_densities,
!!                                real   (in) :: ion_temperatures,
!!                             integer   (in) :: ion_ndens,
!!                             integer   (in) :: ion_ntemp,
!!                                real   (in) :: ele_pressures,
!!                                real   (in) :: ele_energies,
!!                                real   (in) :: ele_densities,
!!                                real   (in) :: ele_temperatures,
!!                             integer   (in) :: ele_ndens,
!!                             integer   (in) :: ele_ntemp,
!!                             real   (inout) :: terpol_ipress,
!!                             real   (inout) :: terpol_iener,
!!                             real   (inout) :: terpol_epress,
!!                             real   (inout) :: terpol_eener,
!!                             integer   (in) :: terpol_ndens,
!!                             integer   (in) :: terpol_ntemp,
!!                                real   (in) :: Z,
!!                                real   (in) :: A,
!!                                real  (out) :: Zion,
!!                                real  (out) :: intCdens,
!!                                real  (out) :: intCtemp)
!!
!! DESCRIPTION
!!
!!  This subroutine takes in the size of the Common Grid to interpolate the 2D pressure and
!!  energy eentries for the 303 and 304 tables. First the Common Grid is generated from the
!!  common (rho, T) range established by conditioning 303 and 304 and the set resolution.
!!  The 2D inputs are folded into 1D arrays to ease access by the subroutines. The points
!!  on the Common Grid are then associated with the "neighboring" values on the 303 and 304
!!  tables, and then the interpolation maps the 1D pressure and energy from the 303 and 304
!!  into the Common Grid's 2D arrays. Finally the subroutine uses the data to calculate the
!!  TF ionization state based on an analytical model by Atzeni and Meyer-ter-Vehn
!!
!! NOTE
!!
!!  Since the allocation uses L and R for left and right neighbors, one needs to discern that
!!  these "left" and "right" notions apply only for 1D arrays of temperature and density.
!!  So in the way we built the 2D matrices which we'll be interpolating, temperature constitues
!!  the y-axis, and density the x-axis. Therefore we need to map these:
!!  
!!  T_0 ------------L<-*->R------------ T_MAX
!!  D_0 ------------L<-*->R------------ D_MAX
!!  
!!  to the 2D structure, where we have "L"eft and "R"ight, as well as "U"p and "D"own.
!!  Evidently, U and D correspond to R and L respectively for the temperature grid:
!!  
!!  T_MAX
!!    |
!!    |
!!    U
!!    ∧
!!    |
!!    * ............x
!!    |             .
!!    ∨             .
!!    D             .
!!    |             .
!!    |             .
!!   T_0            .
!!     D_0 ------L<-*->R------ D_MAX
!!  
!!  Here, "x" is taken for the pressure and energies arrays, using the particular combination
!!  of L, R, U, D.
!!  
!!  Then it makes use of basically the same approach as it is done elsewhere in FLASH.
!!  Get the current temperature and ion number density of the species and find:
!!  
!!    1) the temperature/density quadrant (T1,T2,D1,D2) boundary containing
!!       containing the species's temperature and density (x)
!!    2a) the table index quadrant (i,j,k,l) of the boundary, as indicated
!!       in the figure below.
!!    2b) the index quadrant, indicated by the figure ABOVE then reads:
!!       i == D, j == U, k == L, l == R
!!    3) the four tabulated values (o1,o2,o3,o4)=(Q11,Q21,Q12,Q22).
!!       Q's from Wiki of bilinear interpolation.
!!  
!!  
!!            o3=Q12------------Q22=o4   T2 (j)
!!                  |            |
!!                  |            |
!!                  |        x   |
!!                  |            |
!!                  |            |
!!            o1=Q11------------Q21=o2   T1 (i)
!!
!!                D1 (k)         D2 (l)
!!  
!!           This reads in (x,y)==(D,T) essentially as follows:
!!             o1: (L,D)
!!             o2: (R,D)
!!             o3: (L,U)
!!             o4: (R,U)
!!  
!!  In case the temperature and/or density of the species lay outside
!!  the tabulated boundaries, take the corresponding boundary values
!!  of the tables. The criteria as to when the species's temperature
!!  and density belong within the boundary are:
!!  
!!            T1 =< speciesTemperature =< T2
!!            D1 =<   speciesDensity   =< D2
!!
!! ARGUMENTS
!!
!!  ion_pressures    : 2D array of ion pressures
!!  ion_energies     : 2D array of ion energies
!!  ion_densities    : 1D array of ion density entries
!!  ion_temperatures : 1D array of ion temperature entries
!!  ion_ndens        : number of ion density entries
!!  ion_ntemp        : number of ion temperature entries
!!  ele_pressures    : 2D array of electron pressures
!!  ele_energies     : 2D array of electron energies
!!  ele_densities    : 1D array of electron density entries
!!  ele_temperatures : 1D array of electron temperature entries
!!  ele_ndens        : number of electron density entries
!!  ele_ntemp        : number of electron temperature entries
!!  terpol_ipress    : 1D array of ion pressures
!!  terpol_iener     : 1D array of ion energies
!!  terpol_epress    : 1D array of electron pressures
!!  terpol_eener     : 1D array of electron energies
!!  terpol_ndens     : density points of Common Grid
!!  terpol_ntemp     : temperature points of Common Grid
!!  Z                : atomic number of material
!!  A                : atomic mass of material
!!  Zion             : 1D array containing effective ionization
!!  intCdens         : 1D array containing the density values of the Common Grid
!!  intCtemp         : 1D array containing the temperature values of the Common Grid
!!
!!***
subroutine eos_tabEditSesameTables(ion_pressures, ion_energies, ion_densities, ion_temperatures, ion_ndens, & 
                        ion_ntemp, ele_pressures, ele_energies, ele_densities, ele_temperatures, ele_ndens, &
                        ele_ntemp, terpol_ipress, terpol_iener, terpol_epress, terpol_eener, terpol_ndens,  &
                        terpol_ntemp, Z, A, Zion, intCdens, intCtemp)

  use eos_tabData, ONLY : eos_tabUseGeoSpace

  implicit none

  integer :: i
  integer, intent(IN) :: ion_ndens, ion_ntemp, ele_ndens, ele_ntemp
  integer, intent(IN) :: terpol_ndens , terpol_ntemp
  integer, dimension(:), allocatable :: array1L, array1R, array1U, array1D
  integer, dimension(:), allocatable :: array2L, array2R, array2U, array2D

  real, intent (in) :: Z, A
  real :: LDENS, UDENS, LTEMP, UTEMP, deltaX, deltaY
  real, dimension(terpol_ndens,terpol_ntemp), intent (out) :: Zion
  real, dimension(terpol_ndens), intent (out) :: intCdens
  real, dimension(terpol_ntemp), intent (out) :: intCtemp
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
  !
  !
  !   ...Slicing, negative check already complete.
  !      Here is where the interpolation process actually begins. It will be repeated for the ion_pressures and *_energies,
  !      and the electron_pressures and *_energies. Firstly 2 times, to create one "common" or C grid for the ion pressures
  !      and energies, and one C grid for the electron pressures and energies, and then maybe(?) a third time, to match the
  !      two C grids into a third C grid.
  !
  !
  allocate(array1L(terpol_ndens))
  allocate(array1R(terpol_ndens))
  allocate(array1D(terpol_ntemp))
  allocate(array1U(terpol_ntemp))

  allocate(array2L(terpol_ndens))
  allocate(array2R(terpol_ndens))
  allocate(array2D(terpol_ntemp))
  allocate(array2U(terpol_ntemp))
  !
  !
  !   ...Generating Common Grid.
  !
  !
  LDENS = max(ele_densities(1),ion_densities(1))
  UDENS = min(ele_densities(ele_ndens),ion_densities(ion_ndens))
  if (LDENS <= 0.) then
    if (ele_densities(1) == 0.) then
      if (ion_densities(1) == 0.) then
        LDENS = max(ele_densities(2),ion_densities(2))
      else
        LDENS = max(ele_densities(2),ion_densities(1))
      endif
    endif
    if (ion_densities(1) == 0.) then
      if (ele_densities(1) == 0.) then
        LDENS = max(ion_densities(2),ele_densities(2))
      else
        LDENS = max(ion_densities(2),ele_densities(1))
      endif
    endif
    endif
  LTEMP = max(ele_temperatures(1),ion_temperatures(1))
  UTEMP = min(ele_temperatures(ele_ntemp),ion_temperatures(ion_ntemp))

  if (eos_tabUseGeoSpace) then
      deltaX = (UDENS/LDENS)**(1./(terpol_ndens-1))
      deltaY = (UTEMP/LTEMP)**(1./(terpol_ntemp-1))

      do i = 1, terpol_ndens
        intCdens(i) = LDENS * deltaX **(i-1)
      end do

      do i = 1, terpol_ntemp
        intCtemp(i) = LTEMP * deltaY **(i-1)
      end do
  else
      deltaX = (UDENS-LDENS) / (terpol_ndens-1)
      deltaY = (UTEMP-LTEMP) / (terpol_ntemp-1)

      do i = 1, terpol_ndens
        intCdens(i) = LDENS + (i - 1.) * deltaX
      end do

      do i = 1, terpol_ntemp
        intCtemp(i) = LTEMP + (i - 1.) * deltaY
      end do
  endif

  intCtemp(1) = LTEMP
  intCtemp(terpol_ntemp) = UTEMP
  intCdens(1) = LDENS
  intCdens(terpol_ndens) = UDENS
  !
  !
  !   ...Interpolating the 303 table for ions:
  !      wrap the 2D pressure and energy inputs into a 1D array;
  !      overlap the Common Grid with the 1D 303 table and find
  !      the 304 neighbors to each Common Grid point;
  !      interpolate for the pressure, then the energy.
  !
  !
  call transform(ion_pressures, ion_ndens, ion_ntemp, ion_pr_1D)
  call transform(ion_energies,  ion_ndens, ion_ntemp, ion_en_1D)

  call coord(terpol_ndens, ion_ndens, intCdens, ion_densities   , array2L, array2R)
  call coord(terpol_ntemp, ion_ntemp, intCtemp, ion_temperatures, array2D, array2U)

  call terpol(array2L, array2R, array2D, array2U, &
              ion_pr_1D, ion_ndens, ion_ntemp,    &
              ion_densities, ion_temperatures,    &
              terpol_ndens, terpol_ntemp,         &
              intCdens, intCtemp, terpol_ipress)

  call terpol(array2L, array2R, array2D, array2U, &
              ion_en_1D, ion_ndens, ion_ntemp,    &
              ion_densities, ion_temperatures,    &
              terpol_ndens, terpol_ntemp,         &
              intCdens, intCtemp, terpol_iener)
  !
  !
  !   ...Interpolating the 304 table for electrons:
  !      wrap the 2D pressure and energy inputs into a 1D array;
  !      overlap the Common Grid with the 1D 304 table and find
  !      the 304 neighbors to each Common Grid point;
  !      interpolate for the pressure, then the energy.
  !
  !
  call transform(ele_pressures, ele_ndens, ele_ntemp, ele_pr_1D)
  call transform(ele_energies,  ele_ndens, ele_ntemp, ele_en_1D)

  call coord(terpol_ndens, ele_ndens, intCdens, ele_densities,    array1L, array1R)
  call coord(terpol_ntemp, ele_ntemp, intCtemp, ele_temperatures, array1D, array1U)

  call terpol(array1L, array1R, array1D, array1U, &
              ele_pr_1D, ele_ndens, ele_ntemp,    &
              ele_densities, ele_temperatures,    &
              terpol_ndens, terpol_ntemp,         &
              intCdens, intCtemp, terpol_epress)

  call terpol(array1L, array1R, array1D, array1U, &
              ele_en_1D, ele_ndens, ele_ntemp,    &
              ele_densities, ele_temperatures,    &
              terpol_ndens, terpol_ntemp,         &
              intCdens, intCtemp, terpol_eener)
  !
  !
  !   ...Call the explicit formula for the ionization degree of the material
  !      (number of free electrons per ion) based on the Thomas-Fermi theory.
  !
  !
  call thomas_fermi_ionization(terpol_ntemp, terpol_ndens, intCtemp, intCdens, Z, A, Zion)
  !
  !
  !   ...Process complete! Deallocating memory.
  !
  !
  deallocate(array1L)
  deallocate(array1R)
  deallocate(array1D)
  deallocate(array1U)

  deallocate(array2L)
  deallocate(array2R)
  deallocate(array2D)
  deallocate(array2U)
  !
  !
  !   ...Ready! 
  !
  !

  ! *******************************************************************

  contains

    subroutine transform(t_input, t_ndens, t_ntemp, output_1D)

    !***** 2D to 1D array transform
    ! Converts a given 2D array (pressures and energies from 303 or 304) to a 1D array 
    ! Parameters:
    ! -----------
    !     - t_input  : 2D array containing pressures or energies of the 303 or 304 grids
    !     - t_ndens  : int, number of density points for the 303 or 304 array used
    !     - t_ntemp  : int, number of temperature points for the 303 or 304 array used
    ! Returns:
    !     - output_1D : 1D array containing pressures or energies of the 303 or 304 grids
    ! -----------
    !*****

    implicit none

    integer :: i, j, k
    integer, intent (in) :: t_ndens, t_ntemp

    real, dimension(t_ndens,t_ntemp), intent(IN) :: t_input
    real, dimension(t_ndens*t_ntemp), intent(OUT) :: output_1D

      k = 0

      do i = 1, t_ndens
        do j = 1, t_ntemp
          k=k+1
          output_1D(k) = t_input(i, j)
        enddo
      enddo

    end subroutine transform

    subroutine coord(N_OVERLAP, N_ORIGINAL, intC, intT, neighborL, neighborR)

    !***** Coordinate locator
    ! Locates for any Common Grid point its "neighbors" on the 303 and 304 tables
    ! Parameters:
    ! -----------
    !     - N_OVERLAP  : int, number of elements for the Common Grid array used (intC)
    !     - N_ORIGINAL : int, number of elements for the 303 or 304 array used (intC)
    !     - intC  : 1D array of either the density, or the temperature array from the Common Grid
    !     - intT  : 1D array of either the density, or the temperature array from 303 and 304
    ! Returns:
    !     - neighborL : 1D array containing the 303 or 304 left-hand-side "neighbors" for each Common Grid point
    !     - neighborR : 1D array containing the 303 or 304 right-hand-side "neighbors" for each Common Grid point
    ! -----------
    !*****

    implicit none

    integer, intent (in) :: N_OVERLAP, N_ORIGINAL

    real, dimension (N_OVERLAP), intent (in) :: intC
    real, dimension (N_ORIGINAL), intent (in) :: intT

    integer :: i,j
    integer, dimension (N_OVERLAP), intent(OUT) :: neighborL, neighborR

    do j = 1, N_OVERLAP
      do i = 1, N_ORIGINAL-1
        if (( intC(j)>=intT(i) ).AND.( intC(j)<=intT(i+1) )) then
          neighborL(j) = i
          neighborR(j) = i+1
        end if
      end do
    end do

    end subroutine coord

    subroutine terpol(LEFT, RIGHT, DOWN, UP, INPUT1D, t_ndens, &
                      t_ntemp, DENS, TEMP, c_ndens, c_ntemp,   &
                      intCdens, intCtemp, OUTPUT2D)

    !***** Interpolation routine
    ! Parameters:
    ! -----------
    ! It is advisable to consult the comment block at the start of the top-level subroutines for clarity
    !     - LEFT  : 1D array, contains 303 or 304 density points on the left of the interpolation point
    !     - RIGHT : 1D array, contains 303 or 304 density points on the right of the interpolation point
    !     - DOWN  : 1D array, contains 303 or 304 temperature points on the left of the interpolation point
    !     - UP    : 1D array, contains 303 or 304 temperature points on the right of the interpolation point
    !
    !     - t_ndens : int, # of density points in 303 or 304
    !     - t_ntemp : int, # of temperature points in 303 or 304
    !     - c_ndens : int, # of Common Grid's density points
    !     - c_ntemp : int, # of Common Grid's temperature points
    !
    !     - DENS    : 1D array; the density values of the 303 or 304 grid
    !     - TEMP    : 1D array; the temperature values of the 303 or 304 grid
    !     - intCdens  : 1D array; the density values of the Common Grid
    !     - intCtemp  : 1D array; the temperature values of the Common Grid
    !
    !     - INPUT1D   : 1D array; the pressure or energy values of the 303 or 304 table
    ! Returns:
    !     - OUTPUT2D : 2D array on the Common Grid containing the interpolated 303 or 304 pressures and energies
    ! -----------
    !*****

    implicit none

    integer :: i, j, k
    integer, intent (in) :: t_ndens, t_ntemp, c_ndens, c_ntemp
    integer, dimension (c_ndens*c_ntemp) :: L1, L2, L3, L4
    integer, dimension (c_ndens), intent (in) :: LEFT, RIGHT
    integer, dimension (c_ntemp), intent (in) :: DOWN, UP

    real :: delta, tau, O1, O2, O3, O4

    real, dimension (t_ndens), intent (in) :: DENS
    real, dimension (t_ntemp), intent (in) :: TEMP
    real, dimension(c_ndens), intent (in) :: intCdens
    real, dimension(c_ntemp), intent (in) :: intCtemp
    real, dimension (t_ndens*t_ntemp), intent (in) :: INPUT1D
    real, dimension (c_ndens, c_ntemp), intent (out) :: OUTPUT2D

      call grid(c_ndens, t_ntemp, LEFT, DOWN, c_ntemp, L1)
      call grid(c_ndens, t_ntemp, RIGHT, DOWN, c_ntemp, L2)
      call grid(c_ndens, t_ntemp, LEFT, UP, c_ntemp, L3)
      call grid(c_ndens, t_ntemp, RIGHT, UP, c_ntemp, L4)

      k = 0

      do k = 1, c_ndens*c_ntemp

        j = modulo(k - 1, c_ntemp) + 1 ! This is the column element
        i = (k - 1)/c_ntemp + 1        ! This is the row element

        O1 = INPUT1D(L1(k))
        O2 = INPUT1D(L2(k))
        O3 = INPUT1D(L3(k))
        O4 = INPUT1D(L4(k))

        delta = ( intCdens(i)-DENS(LEFT(i)) ) / ( DENS(RIGHT(i))-DENS(LEFT(i)) )
        tau   = ( intCtemp(j)-TEMP(DOWN(j)) ) / ( TEMP(UP(j))   -TEMP(DOWN(j)) )
        OUTPUT2D(i,j) = O1*(1-tau)*(1-delta) + O2*delta*(1-tau) + O3*tau*(1-delta) + O4*tau*delta

      enddo

    end subroutine terpol

    subroutine grid(c_ndens, t_ntemp, PRC, SUC, c_ntemp, LEN)

    !***** Common Grid
    ! This is the (rho, T) grid created by the commonly overlapping regions of the 303 and 304
    ! Parameters:
    ! -----------
    !     - c_ndens : int, # of Common Grid's density points
    !     - c_ntemp : int, # of Common Grid's temperature points
    !     - t_ntemp : int, # of temperature points in 303 or 304
    !     - PRC     : 1D array; the preceeding index, i.e. LEFT(k) for rho, or DOWN(k) for T
    !     - SUC     : 1D array; the succeeding index, i.e. RIGHT(k) for rho, or UP(k) for T
    ! Returns:
    !     - LEN : 1D array of Common Grid points to be used as neighbors of any "O" interpolation point
    ! -----------
    !*****

    implicit none

    integer, intent (in) :: c_ntemp, c_ndens, t_ntemp
    integer, dimension (c_ndens), intent(in) :: PRC
    integer, dimension (c_ntemp), intent(in) :: SUC
    integer, dimension (c_ndens*c_ntemp), intent(out) :: LEN

    integer :: i, j, k, l, m

      k = 1
      
      do l = 1, c_ndens
        do m = 1, c_ntemp
          i = PRC(l)
          j = SUC(m)
          LEN(k) = (i-1)*t_ntemp+j
          k = k + 1
        enddo
      enddo

    end subroutine grid

    subroutine thomas_fermi_ionization(c_ntemp, c_ndens, intCtemp, intCdens, Z, A, Zion)

    !***** Thomas Fermi pressure ionization
    ! The Physics of Inertial Fusion, Atzeni and Meyer-ter-Vehn (p335)
    ! Parameters:
    ! -----------
    !     - intCdens : 1D array REAL : density grid     [g.cc]
    !     - intCtemp : 1D array REAL : temperature grid [eV]
    !     - Z : REAL read by SESAME
    !     - A : REAL read by SESAME
    ! Returns:
    ! --------
    !     - Zion : 2D array REAL : average ionization
    !*****

    implicit none

    integer :: d, t
    integer, intent (in) :: c_ntemp, c_ndens

    real, dimension(c_ndens), intent (in) :: intCdens
    real, dimension(c_ndens)              :: intCdens1
    real, dimension(c_ndens,c_ntemp), intent (out) :: Zion
    real, dimension(c_ntemp), intent (in) :: intCtemp
    real, dimension(c_ntemp)              :: intCtemp1, intCtempf
    real, dimension(4) :: a_factor
    real, dimension(3) :: b_factor
    real, dimension(2) :: c_factor

    real :: Z, A, alpha, beta, Aye1, Bee, Cee, x, Q, Q1, KELVIN_TO_EV

      ! Convert Kelvin to eV:
      KELVIN_TO_EV = 1.0/11604.55

      alpha = 14.3139
      beta = 0.6624
      intCdens1 = intCdens / ( A * Z )

      ! T > 0 
      a_factor = (/ 0.0033230, 0.971832, 9.26148e-5, 3.10165 /)
      b_factor = (/ -1.763000, 1.431750, 0.31546             /)
      c_factor = (/ -0.366667, 0.983333                      /)

      intCtemp1 = (intCtemp * KELVIN_TO_EV) / Z ** (4./3)
      intCtempf = intCtemp1 / (1. + intCtemp1)

      do d = 1, c_ndens
        do t = 1, c_ntemp

          Aye1 = a_factor(1) * intCtemp1(t) ** a_factor(2) + a_factor(3) * intCtemp1(t) ** a_factor(4)
          Bee  = - exp( b_factor(1) + b_factor(2) * intCtempf(t) + b_factor(3) * intCtempf(t) ** 7)
          Cee  = c_factor(1) * intCtempf(t) + c_factor(2)
          Q1   = Aye1 * intCdens1(d) ** Bee
          Q    = (intCdens1(d) ** Cee + Q1 ** Cee) ** (1. / Cee)
          x    = alpha * Q ** beta

          Zion(d, t) = Z * x / (1. + x + sqrt(1. + 2 * x) )

        end do
      end do

    end subroutine thomas_fermi_ionization

end subroutine eos_tabEditSesameTables
