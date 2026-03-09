!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_formGlobalSpectrum
!!
!! NAME
!!
!!  thsc_formGlobalSpectrum
!!
!! SYNOPSIS
!!
!!  call thsc_formGlobalSpectrum ()
!!
!! DESCRIPTION
!!
!!  The local Thomson spectrum for a specific laser/detector pair is combined on the master processor
!!  to form the global spectrum.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!***

subroutine thsc_formGlobalSpectrum ()

  use ThomsonScattering_data, ONLY : thsc_globalComm,       &
                                     thsc_globalMe,         &
                                     thsc_scatteredPower

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"

  integer :: error
  integer :: spectrumSize
!
!
!     ...Determine size of spectrum and collect the global spectrum on the master.
!
!
  spectrumSize = size (thsc_scatteredPower)

  if (thsc_globalMe == MASTER_PE) then

      call MPI_Reduce (MPI_IN_PLACE,          &
                       thsc_scatteredPower,   &
                       spectrumSize,          &
                       FLASH_REAL,            &
                       MPI_Sum,               &
                       MASTER_PE,             &
                       thsc_globalComm,       &
                       error                  )
  else
      call MPI_Reduce (thsc_scatteredPower,   &
                       thsc_scatteredPower,   &
                       spectrumSize,          &
                       FLASH_REAL,            &
                       MPI_Sum,               &
                       MASTER_PE,             &
                       thsc_globalComm,       &
                       error                  )
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_formGlobalSpectrum
