!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_write2SpectrumFile
!!
!! NAME
!!
!!  thsc_write2SpectrumFile
!!
!! SYNOPSIS
!!
!!  call thsc_write2SpectrumFile (integer (in) :: detector,
!!                              integer (in) :: npts,
!!                              integer (in) :: npols,
!!                              real (in)    :: omgs(npts),
!!                              real (in)    :: spectrum(npts,npols))
!!
!! DESCRIPTION
!!
!!  Writes a Thomson scattering spectrum to the appropriate spectrum file on disk. The file is
!!  already open, and normally the spectrum data replaces any previous contents (if any).
!!  Only the master processor would nortmally call this.
!!
!! ARGUMENTS
!!
!!  detector      : The detector number
!!  npts          : The number of points making up each spectrum (number of wavelengths)
!!  npols         : The number of spectra (different polarizations)
!!  omgs          : Array of angular frequency values
!!  spectrum      : what it says
!!
!!***

subroutine thsc_write2SpectrumFile (detector, npts, npols, omgs, spectrum)

  use Driver_interface,    ONLY : Driver_abortFlash

  use ThomsonScattering_data, ONLY : thsc_spectrumFilesID,       &
                                  thsc_spectrumLNwriteFormat, &
                                  thsc_speedOfLight,          &
                                  thsc_globalMe

  implicit none

#include "constants.h"

  integer, intent (in) :: detector
  integer, intent (in) :: npts
  integer, intent (in) :: npols
  real,    intent (in) :: omgs(1:npts)
  real,    intent (in) :: spectrum(1:npts,npols)

  real, parameter :: pi2=2.0*PI
  integer :: fileUnit
  integer :: i

  real    :: wspectrum(1:npts,npols)
  
!
!
!   ...Write out the buckets only on the master processor.
!
!

  if (thsc_globalMe == MASTER_PE) then
      fileUnit = thsc_spectrumFilesID (detector)
#ifdef DEBUG_THOMSONSCATTERING
      print*,'thsc_write2SpectrumFile:',fileUnit,npts,npols,maxval(spectrum(1:npts,1:npols))
#endif
      if (ANY(spectrum(1:npts,1:npols) .NE. 0.0)) then
         do i=npts,1,-1
!! lams=(2*pi*C./omgs);           % scattered wavelength in cm
!! lamsnm=lams*1e7;               % scattered wavelength in nm
            wspectrum = spectrum
            where (abs(spectrum) < 1.e-99) wspectrum = 0.0
            if (maxval(abs(spectrum(i,1:npols))) > 1.e-100) &
            write (fileUnit, thsc_spectrumLNwriteFormat) &
                             pi2*thsc_speedOfLight/omgs(i)*1.0e7, wspectrum(i,1:npols)
         end do
      else if (fileUnit > 0) then
         do i=1,npts,max(1,npts-1)
!! lams=(2*pi*C./omgs);           % scattered wavelength in cm
!! lamsnm=lams*1e7;               % scattered wavelength in nm
            write (fileUnit, thsc_spectrumLNwriteFormat) &
                             pi2*thsc_speedOfLight/omgs(i)*1.0e7, spectrum(i,1:npols)
         end do
      end if
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_write2SpectrumFile
