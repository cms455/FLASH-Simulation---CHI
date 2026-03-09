!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Species/thsc_setAtomNames
!!
!! NAME
!!
!!  thsc_setAtomNames
!!
!! SYNOPSIS
!!
!!  call thsc_setAtomNames ()
!!
!! DESCRIPTION
!!
!!  This routine sets the atomic element names.
!!
!! ARGUMENTS
!!
!!***
subroutine thsc_setAtomNames ()

  use ThomsonScattering_Data,  ONLY : thsc_atomName,           &
                                      thsc_totalAtomicElements

  use Driver_interface,        ONLY : Driver_abortFlash

  implicit none
!
!
!   ...Allocate the atomic name array.
!
!
  if (thsc_totalAtomicElements < 100) then
      write (*,*) ' Total number of atomic elements = ',thsc_totalAtomicElements
      call Driver_abortFlash ('[thsc_setAtomNames] ERROR: Number of total atomic elements should be >= 100!')
  end if

  allocate (thsc_atomName (1:thsc_totalAtomicElements))
!
!
!   ...Set the atomic names.
!
!
  thsc_atomName (  1) = 'HYDROGEN'
  thsc_atomName (  2) = 'HELIUM'
  thsc_atomName (  3) = 'LITHIUM'
  thsc_atomName (  4) = 'BERRYLLIUM'
  thsc_atomName (  5) = 'BORON'
  thsc_atomName (  6) = 'CARBON'
  thsc_atomName (  7) = 'NITROGEN'
  thsc_atomName (  8) = 'OXYGEN'
  thsc_atomName (  9) = 'FLOURINE'
  thsc_atomName ( 10) = 'NEON'

  thsc_atomName ( 11) = 'SODIUM'
  thsc_atomName ( 12) = 'MAGNESIUM'
  thsc_atomName ( 13) = 'ALUMINIUM'
  thsc_atomName ( 14) = 'SILICON'
  thsc_atomName ( 15) = 'PHOSPHORUS'
  thsc_atomName ( 16) = 'SULFUR'
  thsc_atomName ( 17) = 'CHLORINE'
  thsc_atomName ( 18) = 'ARGON'
  thsc_atomName ( 19) = 'POTASSIUM'
  thsc_atomName ( 20) = 'CALCIUM'

  thsc_atomName ( 21) = 'SCANDIUM'
  thsc_atomName ( 22) = 'TITANIUM'
  thsc_atomName ( 23) = 'VANADIUM'
  thsc_atomName ( 24) = 'CHROMIUM'
  thsc_atomName ( 25) = 'MANGANESE'
  thsc_atomName ( 26) = 'IRON'
  thsc_atomName ( 27) = 'COBALT'
  thsc_atomName ( 28) = 'NICKEL'
  thsc_atomName ( 29) = 'COPPER'
  thsc_atomName ( 30) = 'ZINC'

  thsc_atomName ( 31) = 'GALLIUM'
  thsc_atomName ( 32) = 'GERMANIUM'
  thsc_atomName ( 33) = 'ARSENIC'
  thsc_atomName ( 34) = 'SELENIUM'
  thsc_atomName ( 35) = 'BROMINE'
  thsc_atomName ( 36) = 'KRYPTON'
  thsc_atomName ( 37) = 'RUBIDIUM'
  thsc_atomName ( 38) = 'STRONTIUM'
  thsc_atomName ( 39) = 'YTTRIUM'
  thsc_atomName ( 40) = 'ZIRCONIUM'

  thsc_atomName ( 41) = 'NIOBIUM'
  thsc_atomName ( 42) = 'MOLYBDENUM'
  thsc_atomName ( 43) = 'TECHNETIUM'
  thsc_atomName ( 44) = 'RUTHENIUM'
  thsc_atomName ( 45) = 'RHODIUM'
  thsc_atomName ( 46) = 'PALLADIUM'
  thsc_atomName ( 47) = 'SILVER'
  thsc_atomName ( 48) = 'CADMIUM'
  thsc_atomName ( 49) = 'INDIUM'
  thsc_atomName ( 50) = 'TIN'

  thsc_atomName ( 51) = 'ANTIMONY'
  thsc_atomName ( 52) = 'TELLURIUM'
  thsc_atomName ( 53) = 'IODINE'
  thsc_atomName ( 54) = 'XENON'
  thsc_atomName ( 55) = 'CESIUM'
  thsc_atomName ( 56) = 'BARIUM'
  thsc_atomName ( 57) = 'LANTHANUM'
  thsc_atomName ( 58) = 'CERIUM'
  thsc_atomName ( 59) = 'PRASEODYMIUM'
  thsc_atomName ( 60) = 'NEODYMIUM'

  thsc_atomName ( 61) = 'PROMETHIUM'
  thsc_atomName ( 62) = 'SAMARIUM'
  thsc_atomName ( 63) = 'EUROPIUM'
  thsc_atomName ( 64) = 'GADOLINIUM'
  thsc_atomName ( 65) = 'TERBIUM'
  thsc_atomName ( 66) = 'DYSPROSIUM'
  thsc_atomName ( 67) = 'HOLMIUM'
  thsc_atomName ( 68) = 'ERBIUM'
  thsc_atomName ( 69) = 'THULIUM'
  thsc_atomName ( 70) = 'YTTERBIUM'

  thsc_atomName ( 71) = 'LUTETIUM'
  thsc_atomName ( 72) = 'HAFNIUM'
  thsc_atomName ( 73) = 'TANTALUM'
  thsc_atomName ( 74) = 'TUNGSTEN'
  thsc_atomName ( 75) = 'RHENIUM'
  thsc_atomName ( 76) = 'OSMIUM'
  thsc_atomName ( 77) = 'IRIDIUM'
  thsc_atomName ( 78) = 'PLATINUM'
  thsc_atomName ( 79) = 'GOLD'
  thsc_atomName ( 80) = 'MERCURY'

  thsc_atomName ( 81) = 'THALLIUM'
  thsc_atomName ( 82) = 'LEAD'
  thsc_atomName ( 83) = 'BISMUTH'
  thsc_atomName ( 84) = 'POLONIUM'
  thsc_atomName ( 85) = 'ASTATINE'
  thsc_atomName ( 86) = 'RADON'
  thsc_atomName ( 87) = 'FRANCIUM'
  thsc_atomName ( 88) = 'RADIUM'
  thsc_atomName ( 89) = 'ACTINIUM'
  thsc_atomName ( 90) = 'THORIUM'

  thsc_atomName ( 91) = 'PROTACTINIUM'
  thsc_atomName ( 92) = 'URANIUM'
  thsc_atomName ( 93) = 'NEPTUNIUM'
  thsc_atomName ( 94) = 'PLUTONIUM'
  thsc_atomName ( 95) = 'AMERICIUM'
  thsc_atomName ( 96) = 'CURIUM'
  thsc_atomName ( 97) = 'BERKELIUM'
  thsc_atomName ( 98) = 'CALIFORNIUM'
  thsc_atomName ( 99) = 'EINSTEINIUM'
  thsc_atomName (100) = 'FERMIUM'
!
!
!   ...Ready! 
!
!
  return
end subroutine thsc_setAtomNames
