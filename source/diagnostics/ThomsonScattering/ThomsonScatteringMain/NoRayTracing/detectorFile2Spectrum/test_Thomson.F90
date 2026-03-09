!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/detectorFile2Spectrum/test_Thomson
!!
!! NAME
!!
!!  test_Thomson
!!
!! SYNOPSIS
!!
!!  PROGRAM test_Thomson
!!
!! DESCRIPTION
!!
!!  Standalone test of some Thomson Scattering routines.
!!
!!  This is not to be compield into the FLASH exacutable, but it is meant
!!  to be built as a standalone exacutable using the hacky Makefile.unitTest
!!  in the same directory where it resides.
!!
!!***
PROGRAM test_Thomson
  use thsc_interface, ONLY : thsc_loadExternalData, &
                             thsc_ThomsonFormFactor
  use ThomsonScattering_data, ONLY : thsc_numberOfDiagnostics,   &
                                     thsc_detectedRayDiagnostics,&
                                     thsc_detectorAttrCountFull,&
                                     thsc_detectorWriteAnglesInDeg, & 
                                     thsc_detectorWriteTempInKeV  , & 
                                     thsc_kelvin2keV,       &
                                     thsc_degrees2rad,      &
                                     thsc_spectrumLNwriteFormat,    &
                                     thsc_speedOfLightPar

  implicit none

#include "Flash.h"
#include "constants.h"
#include "ThomsonScattering.h"

  integer, parameter :: npts=1024 ! 50000
  integer, parameter :: lineskip = 0 !999 ! Skip this many lines from the detector file for each one handled

  character(len=128) :: fn
  integer :: baseAttrCount
  integer :: i, nComp
  integer :: lineno
  real, allocatable :: inline(:)
  real,dimension(MS_MAXELEMS) :: zvec,avec,fracVec
  real :: spectrum(npts), formFactor(npts)
  real :: omgs(npts), omgL, omgsMin, omgsMax
  real :: tion,tele
  real :: kelvin2keV, degrees2rad
  real, parameter :: pi2=2.0*PI
  integer :: zeroes, negatives
  integer :: fileUnit

  thsc_detectedRayDiagnostics = .TRUE.

  if (thsc_detectedRayDiagnostics) then
     baseAttrCount = DETECTOR_ATTRCOUNT0 + thsc_numberOfDiagnostics
  else
     baseAttrCount = DETECTOR_ATTRCOUNT0
  end if

  if (thsc_detectorWriteTempInKeV) then
     kelvin2keV = 1.0
  else
     kelvin2keV = thsc_kelvin2keV
  end if
  if (thsc_detectorWriteAnglesInDeg) then
     degrees2rad = thsc_degrees2rad
  else
     degrees2rad = 1.0
  end if


  omgL              =   3.577685787861E+15
  omgsMin           =   3.572596618888E+15
  omgsMax           =   3.582789476574E+15

  omgL              =   3.574291399068E+15
  omgsMin           =   3.570903445135E+15
  omgsMax           =   3.577685787861E+15

  if (npts > 1) then
     do i=1,npts
!!$        omgs(i) = omgL * (Real(npts-i)*minf + Real(i-1)*maxf) / Real(npts-1)
        omgs(i) = (Real(npts-i)*omgsMin + Real(i-1)*omgsMax) / Real(npts-1)
     end do
  else
     omgs(1) = omgL
  end if
  


  call thsc_loadExternalData()

  allocate(inline(1:baseAttrCount))
  spectrum(:) = 0.0

  print*,'Enter filename:'
  read*,fn

  open(10,file=fn,status='OLD')
  lineno = 0

  do
     read(10,*,END=123) inline(1:baseAttrCount),(zvec(i),avec(i),fracVec(i),i=1,int(inline(DETECTOR_NATOM)))
     lineno = lineno + 1
     if (lineskip>0 .AND. (mod(lineno-1,lineskip+1) .NE. 0)) CYCLE
     print*,inline
     nComp = int(inline(DETECTOR_NATOM))
888  format('Composition on line',I5,':',(0P,F8.3,F8.3,F6.3:x))
     print 888,lineno,(zvec(i),avec(i),fracVec(i),i=1,nComp)

     call thsc_ThomsonFormFactor(npts, nComp, &
                     inline(DETECTOR_TELE) * kelvin2keV, &
                     inline(DETECTOR_TION) * kelvin2keV, &
                     zvec, avec, fracVec, &
                     inline(DETECTOR_NELE), &
                     inline(DETECTOR_VPAR), inline(DETECTOR_VPERP), &
                     inline(DETECTOR_UD  ) * 0.00, &
                     omgs, omgL, &
                     inline(DETECTOR_SA  ) * degrees2rad, &
                     inline(DETECTOR_DPHI) * degrees2rad, &
                     inline(DETECTOR_GAMMA) * degrees2rad, &
                     formFactor)
     zeroes = count(formFactor == 0.0)
     negatives = count(formFactor < 0.0)
     if (zeroes > 0 .OR. negatives > 0) then
        print*,zeroes,' zeroes and', negatives,' negatives!'
     end if
     spectrum(:) = spectrum(:) + formFactor(:) * inline(DETECTOR_POWER)
  end do

123 continue
  close(10)

  fileUnit = 10
  if (ANY(spectrum(1:npts) .NE. 0.0)) then
     open(fileUnit,file='ThomsonSpectrum')
     do i=1,npts
        !! lams=(2*pi*C./omgs);           % scattered wavelength in cm
        !! lamsnm=lams*1e7;               % scattered wavelength in nm
        write (fileUnit, thsc_spectrumLNwriteFormat) &
                             pi2*thsc_speedOfLightPar/omgs(i)*1.0e7, spectrum(i)
     end do
     close(fileUnit,status='KEEP')
  end if

  deallocate(inline)

end PROGRAM test_Thomson


#ifdef STANDALONE_TEST
subroutine Driver_abortFlash(msg)
  implicit none
  character(len=*),intent(IN) :: msg

  print*,'Error abort:',msg
  STOP -1
end subroutine Driver_abortFlash
#endif
