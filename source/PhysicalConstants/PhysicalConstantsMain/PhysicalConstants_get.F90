!!****if* source/PhysicalConstants/PhysicalConstantsMain/PhysicalConstants_get
!!
!! NAME
!!  PhysicalConstants_get
!!
!! SYNOPSIS
!!
!!  call PhysicalConstants_get(character(len=*)(IN) :: name,
!!            real(OUT) :: value,
!!            real(IN,OPTIONAL) :: unitLength,
!!            real(IN,OPTIONAL) :: unitTime,
!!            real(IN,OPTIONAL) :: unitMass,
!!            real(IN,OPTIONAL) :: unitTemp,
!!            real(IN,OPTIONAL) :: unitCharge,
!!            real(IN,OPTIONAL) :: unitSubstAmount)
!!
!! DESCRIPTION
!!    Retrieve the value of a physical constant.  Returns in CGS or MKS units, 
!!      depending upon status of runtime parameter pc_unitsBase.
!!    If called with optional unit arguments, the basic constant is converted and 
!!      returned with the requested units.
!!
!!    This interface can also be used to convert a know unit of length, mass, time,
!!    temperature, charge, or substance amount to either another known unit (when
!!    the corresponding optional unitFoo argument is present), or to the corresponding
!!    base unit in CGS or MKS (when unitFoo is not present). This will happen if name
!!    does not match the name of a know constant but does match the name if a known
!!    unit.
!!
!!    If the constant name is not recognized, or some other error, 
!!      returns value of 0
!!
!! ARGUMENTS
!!
!!  name:     character(len=*,IN) Name of the physical constant sought, or of an input unit
!!                                to convert.
!!                                See the implementation in PhysicalConstants_init.F90 or
!!                                any typical flash.log file for a list of implemented
!!                                constant names and unit names.
!!  value:      real(OUT)         returned value of the physical constant in appropriate units
!!  unitLength: real(IN,OPTIONAL) value will be returned with this requested unit for length
!!  unitMass:   real(IN,OPTIONAL) value will be returned with this requested unit for mass
!!  unitTime:   real(IN,OPTIONAL) value will be returned with this requested unit for time
!!  unitTemp:   real(IN,OPTIONAL) value will be returned with this requested unit for temperature
!!  unitCharge: real(IN,OPTIONAL) value will be returned with this requested unit for charge
!!  unitSubstAmount: real(IN,OPTIONAL) value will be returned with this requested unit for
!!                                     substance amount
!!
!! EXAMPLE
!!    Example of usage:
!!    use PhysicalConstants_interface, ONLY:  PhysicalConstants_get
!!    ............
!!    real ::   newton
!!    ............
!!    call PhysicalConstants_get("newton",newton,unitMass="kg",unitLength="cm")
!!
!!    ! Get conversion factor from atomic mass units to kg:
!!    call PhysicalConstants_get("amu", amu2kg, unitMass="kg")
!!
!!    ! Get conversion factor from atomic mass units to the current base
!!    ! unit for mass, either g or kg depending on the default system of units
!!    ! in effect:
!!    call PhysicalConstants_get("amu", atomic_mass_unit)
!!
!! NOTES
!!   
!!   Because PhysicalConstants_get has optional arguments in the interface,
!!   the interface file PhysicalConstants_interface must be used in the calling routine.
!!  
!!   The constant named "Newton" does not indicate the SI unit
!!   of force (which has dimensions LENGTH^1 * TIME^(-2) * MASS^1), but
!!   Newton's gravitational constant G.
!!
!!***

!************************************************************************

        subroutine PhysicalConstants_get (name, value,                          &
     &            unitLength, unitTime, unitMass, unitTemp, unitCharge, unitSubstAmount)

!------------------------------------------------------------------------
#include "constants.h"
        use PhysicalConstants_data, ONLY:   pc_arrayUnit, pc_arrayConstant,     &
     &          pc_typeConstant, pc_initialized, pc_SISystem,                   &
     &          pc_baseUnitLength, pc_baseUnitTime, pc_baseUnitTemp,            &
     &          pc_baseUnitCharge, pc_baseUnitMass, pc_baseUnitSubstAmount
        use PhysicalConstants_interface, ONLY : PhysicalConstants_init

        implicit none
        
 !------------------------------------------------------------------------ 
        character(len=*), intent(in)                :: name
        real, intent(out)                           :: value
        character(len=*), optional, intent(in)      :: unitLength, unitTime,    & 
     &                                                 unitMass, unitTemp,      &
     &                                                 unitCharge, unitSubstAmount

        type (pc_typeConstant)          :: constant
        real                            :: scaleLength, scaleTime, & 
     &                                     scaleMass, scaleTemp, & 
     &                                     scaleCharge, scaleSubstAmount
        integer                            :: indexConstant, indexUnit, MyPE, numProcs

!------------------------------------------------------------------------

! initializations
        if (.not. pc_initialized) then
            call PhysicalConstants_init()
        endif
        value = 0.0
 
!  Find the constant in the database.  If it's not found,
!       exit with a value of zero.

        call pc_findConstant (name, indexConstant)
        if (indexConstant == 0) then
           ! If name was not found as a CONSTANT, try it as a UNIT name:
            value = internal_getBaseUnitConversion(name)
            return
        else
            constant = pc_arrayConstant(indexConstant)
        endif

!  Establish the unit scaling.  If a unit is not found (or is illegally 
!   specified, e.g., unitTime="Mpc"), exit with a value of zero.
!   If MKS requested (pc_SISystem==2) then return in MKS units

        if (present(unitLength)) then
          call pc_findUnit (unitLength, pc_baseUnitLength, indexUnit)
          if (indexUnit == 0) return
          scaleLength = pc_arrayUnit(indexUnit)%cgsValue
        else
          scaleLength = 1.e0
          if (pc_SISystem == 2) scaleLength = 1.E2  ! meters
        endif

        if (present(unitTime)) then
          call pc_findUnit (unitTime, pc_baseUnitTime, indexUnit)
          if (indexUnit == 0) return
          scaleTime = pc_arrayUnit(indexUnit)%cgsValue
        else
          scaleTime = 1.e0
          if (pc_SISystem == 2) scaleTime = 1.0  ! seconds
        endif

        if (present(unitMass)) then
          call pc_findUnit (unitMass, pc_baseUnitMass, indexUnit)
          if (indexUnit == 0) return
          scaleMass = pc_arrayUnit(indexUnit)%cgsValue
        else
          scaleMass = 1.e0
          if (pc_SISystem == 2) scaleMass = 1.E3  ! kilograms
        endif

        if (present(unitTemp)) then
          call pc_findUnit (unitTemp, pc_baseUnitTemp, indexUnit)
          if (indexUnit == 0) return
          scaleTemp = pc_arrayUnit(indexUnit)%cgsValue
        else
          scaleTemp = 1.e0
          if (pc_SISystem == 2) scaleTemp = 1.e0  ! Kelvin
        endif

        if (present(unitCharge)) then
           call pc_findUnit (unitCharge, pc_baseUnitCharge, indexUnit)
           if (indexUnit == 0) return
           scaleCharge = pc_arrayUnit(indexUnit)%cgsValue
        else
          scaleCharge = 1.e0
           if (pc_SISystem == 2) scaleCharge = 2.99792458E9  ! Coulombs
        endif
   
        if (present(unitSubstAmount)) then
          call pc_findUnit (unitSubstAmount, pc_baseUnitSubstAmount, indexUnit)
          if (indexUnit == 0) return
          scaleSubstAmount = pc_arrayUnit(indexUnit)%cgsValue
        else
          scaleSubstAmount = 1.e0
          if (pc_SISystem == 2) scaleSubstAmount = 1.e0  ! mole
        endif


 
!    Convert the constant to the requested units and return it.

        value = constant%cgsValue / & 
     &          ( (scaleLength ** constant%unitExponent(pc_baseUnitLength)) *   & 
     &            (scaleTime ** constant%unitExponent(pc_baseUnitTime)) *       & 
     &            (scaleMass ** constant%unitExponent(pc_baseUnitMass)) *       & 
     &            (scaleTemp ** constant%unitExponent(pc_baseUnitTemp)) *       & 
     &            (scaleCharge ** constant%unitExponent(pc_baseUnitCharge)) *       & 
     &            (scaleSubstAmount ** constant%unitExponent(pc_baseUnitSubstAmount)) )

!------------------------------------------------------------------------

        return

      CONTAINS
        real function internal_getBaseUnitConversion(nameReq)
          character(len=*), intent(in)                :: nameReq

          integer                                     :: ireq
          integer                                     :: ibase
          real                                        :: scaleBaseUnit

          internal_getBaseUnitConversion = 0.0

          ! First check whether there is a (present and valid) optional arg unit*.
          ! If that is the case, look for the requested name among unit names that
          ! are for the same basic unit.
          do ibase = pc_baseUnitLength, pc_baseUnitSubstAmount ! This assumes ordering from "length" to "amount" !
             indexUnit = 0
             ireq = 0
             select case (ibase)
             case(pc_baseUnitLength)
                if (present(unitLength)) then
                   call pc_findUnit (unitLength, pc_baseUnitLength, indexUnit)
                end if
             case(pc_baseUnitTime)
                if (present(unitTime)) then
                   call pc_findUnit (unitTime, pc_baseUnitTime, indexUnit)
                end if
             case(pc_baseUnitMass)
                if (present(unitMass)) then
                   call pc_findUnit (unitMass, pc_baseUnitMass, indexUnit)
                end if
             case(pc_baseUnitTemp)
                if (present(unitTemp)) then
                   call pc_findUnit (unitTemp, pc_baseUnitTemp, indexUnit)
                end if
             case(pc_baseUnitCharge)
                if (present(unitCharge)) then
                   call pc_findUnit (unitCharge, pc_baseUnitCharge, indexUnit)
                end if
             case(pc_baseUnitSubstAmount)
                if (present(unitSubstAmount)) then
                   call pc_findUnit (unitSubstAmount, pc_baseUnitSubstAmount, indexUnit)
                end if
             end select
             if (indexUnit > 0) then
                call pc_findUnit (nameReq, ibase, ireq)
                if (ireq > 0) then
                   scaleBaseUnit = pc_arrayUnit(indexUnit)%cgsValue
                   internal_getBaseUnitConversion = pc_arrayUnit(ireq)%cgsValue / scaleBaseUnit
                   RETURN       ! DONE, return now!
                end if
             end if
          end do

          ! We did not find a match so far, try the list of all named units again.

          call pc_findUnit (nameReq, -1, ireq)
          if (ireq > 0) then
             scaleBaseUnit = 1.0
             if (pc_SISystem == 2) then
                ibase = pc_arrayUnit(ireq)%baseUnit
                select case (ibase)
                case(pc_baseUnitLength)
                   scaleBaseUnit = 1.E2  ! meters
                case(pc_baseUnitMass)
                   scaleBaseUnit = 1.E3  ! kilograms
                case(pc_baseUnitCharge)
                   scaleBaseUnit = 2.99792458E9  ! Coulombs
                end select
             end if
             internal_getBaseUnitConversion = pc_arrayUnit(ireq)%cgsValue / scaleBaseUnit
          end if

          return

        end function  internal_getBaseUnitConversion

      end subroutine PhysicalConstants_get

