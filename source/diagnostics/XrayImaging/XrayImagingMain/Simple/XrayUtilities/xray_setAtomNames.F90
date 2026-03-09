!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_setAtomNames
!!
!! NAME
!!
!!  xray_setAtomNames
!!
!! SYNOPSIS
!!
!!  call xray_setAtomNames ()
!!
!! DESCRIPTION
!!
!!  This routine sets the atomic element names.
!!
!! ARGUMENTS
!!
!!***
subroutine xray_setAtomNames ()

  use XrayImaging_Data,   ONLY : xray_atomName,           &
                                 xray_totalAtomicElements

  use Driver_interface,   ONLY : Driver_abortFlash

  implicit none

  integer :: status
!
!
!   ...Allocate the atomic name array.
!
!
  if (xray_totalAtomicElements < 100) then
      write (*,*) ' Total number of atomic elements = ',xray_totalAtomicElements
      call Driver_abortFlash ('[xray_setAtomNames] ERROR: Number of total atomic elements should be >= 100!')
  end if

  allocate (xray_atomName (1:xray_totalAtomicElements), stat = status)

  if (status > 0) then
      call Driver_abortFlash ('[xray_setAtomNames] ERROR: xray_atomName () allocate failed')
  end if
!
!
!   ...Set the atomic names.
!
!
  xray_atomName (  1) = 'HYDROGEN'
  xray_atomName (  2) = 'HELIUM'
  xray_atomName (  3) = 'LITHIUM'
  xray_atomName (  4) = 'BERRYLLIUM'
  xray_atomName (  5) = 'BORON'
  xray_atomName (  6) = 'CARBON'
  xray_atomName (  7) = 'NITROGEN'
  xray_atomName (  8) = 'OXYGEN'
  xray_atomName (  9) = 'FLOURINE'
  xray_atomName ( 10) = 'NEON'

  xray_atomName ( 11) = 'SODIUM'
  xray_atomName ( 12) = 'MAGNESIUM'
  xray_atomName ( 13) = 'ALUMINIUM'
  xray_atomName ( 14) = 'SILICON'
  xray_atomName ( 15) = 'PHOSPHORUS'
  xray_atomName ( 16) = 'SULFUR'
  xray_atomName ( 17) = 'CHLORINE'
  xray_atomName ( 18) = 'ARGON'
  xray_atomName ( 19) = 'POTASSIUM'
  xray_atomName ( 20) = 'CALCIUM'

  xray_atomName ( 21) = 'SCANDIUM'
  xray_atomName ( 22) = 'TITANIUM'
  xray_atomName ( 23) = 'VANADIUM'
  xray_atomName ( 24) = 'CHROMIUM'
  xray_atomName ( 25) = 'MANGANESE'
  xray_atomName ( 26) = 'IRON'
  xray_atomName ( 27) = 'COBALT'
  xray_atomName ( 28) = 'NICKEL'
  xray_atomName ( 29) = 'COPPER'
  xray_atomName ( 30) = 'ZINC'

  xray_atomName ( 31) = 'GALLIUM'
  xray_atomName ( 32) = 'GERMANIUM'
  xray_atomName ( 33) = 'ARSENIC'
  xray_atomName ( 34) = 'SELENIUM'
  xray_atomName ( 35) = 'BROMINE'
  xray_atomName ( 36) = 'KRYPTON'
  xray_atomName ( 37) = 'RUBIDIUM'
  xray_atomName ( 38) = 'STRONTIUM'
  xray_atomName ( 39) = 'YTTRIUM'
  xray_atomName ( 40) = 'ZIRCONIUM'

  xray_atomName ( 41) = 'NIOBIUM'
  xray_atomName ( 42) = 'MOLYBDENUM'
  xray_atomName ( 43) = 'TECHNETIUM'
  xray_atomName ( 44) = 'RUTHENIUM'
  xray_atomName ( 45) = 'RHODIUM'
  xray_atomName ( 46) = 'PALLADIUM'
  xray_atomName ( 47) = 'SILVER'
  xray_atomName ( 48) = 'CADMIUM'
  xray_atomName ( 49) = 'INDIUM'
  xray_atomName ( 50) = 'TIN'

  xray_atomName ( 51) = 'ANTIMONY'
  xray_atomName ( 52) = 'TELLURIUM'
  xray_atomName ( 53) = 'IODINE'
  xray_atomName ( 54) = 'XENON'
  xray_atomName ( 55) = 'CESIUM'
  xray_atomName ( 56) = 'BARIUM'
  xray_atomName ( 57) = 'LANTHANUM'
  xray_atomName ( 58) = 'CERIUM'
  xray_atomName ( 59) = 'PRASEODYMIUM'
  xray_atomName ( 60) = 'NEODYMIUM'

  xray_atomName ( 61) = 'PROMETHIUM'
  xray_atomName ( 62) = 'SAMARIUM'
  xray_atomName ( 63) = 'EUROPIUM'
  xray_atomName ( 64) = 'GADOLINIUM'
  xray_atomName ( 65) = 'TERBIUM'
  xray_atomName ( 66) = 'DYSPROSIUM'
  xray_atomName ( 67) = 'HOLMIUM'
  xray_atomName ( 68) = 'ERBIUM'
  xray_atomName ( 69) = 'THULIUM'
  xray_atomName ( 70) = 'YTTERBIUM'

  xray_atomName ( 71) = 'LUTETIUM'
  xray_atomName ( 72) = 'HAFNIUM'
  xray_atomName ( 73) = 'TANTALUM'
  xray_atomName ( 74) = 'TUNGSTEN'
  xray_atomName ( 75) = 'RHENIUM'
  xray_atomName ( 76) = 'OSMIUM'
  xray_atomName ( 77) = 'IRIDIUM'
  xray_atomName ( 78) = 'PLATINUM'
  xray_atomName ( 79) = 'GOLD'
  xray_atomName ( 80) = 'MERCURY'

  xray_atomName ( 81) = 'THALLIUM'
  xray_atomName ( 82) = 'LEAD'
  xray_atomName ( 83) = 'BISMUTH'
  xray_atomName ( 84) = 'POLONIUM'
  xray_atomName ( 85) = 'ASTATINE'
  xray_atomName ( 86) = 'RADON'
  xray_atomName ( 87) = 'FRANCIUM'
  xray_atomName ( 88) = 'RADIUM'
  xray_atomName ( 89) = 'ACTINIUM'
  xray_atomName ( 90) = 'THORIUM'

  xray_atomName ( 91) = 'PROTACTINIUM'
  xray_atomName ( 92) = 'URANIUM'
  xray_atomName ( 93) = 'NEPTUNIUM'
  xray_atomName ( 94) = 'PLUTONIUM'
  xray_atomName ( 95) = 'AMERICIUM'
  xray_atomName ( 96) = 'CURIUM'
  xray_atomName ( 97) = 'BERKELIUM'
  xray_atomName ( 98) = 'CALIFORNIUM'
  xray_atomName ( 99) = 'EINSTEINIUM'
  xray_atomName (100) = 'FERMIUM'
!
!
!   ...Ready! 
!
!
  return
end subroutine xray_setAtomNames
