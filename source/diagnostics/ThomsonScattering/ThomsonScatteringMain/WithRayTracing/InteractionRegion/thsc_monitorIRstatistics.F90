!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/InteractionRegion/thsc_monitorIRstatistics
!!
!! NAME
!!
!!  thsc_monitorIRstatistics
!!
!! SYNOPSIS
!!
!!  call thsc_monitorIRstatistics (integer, intent (in) :: laserBeam, 
!!                                 integer, intent (in) :: detector)
!!
!! DESCRIPTION
!!
!!  Records some interaction region statistics for a specific laser/detector pair to the
!!  monitor file. Currently, the following is calculated globally and recorded:
!!
!!          1) Total number of interaction region (IR) cells found
!!          2) Total number of laser (I) rays found
!!          3) Total number of detector (S) rays found
!!          4) Largest IR cell array size needed
!!          5) Largest I ray array size needed
!!          6) Largest S ray array size needed
!!
!! ARGUMENTS
!!
!!  laserBeam : the laser beam ID
!!  detector  : the detector ID
!!
!!***

subroutine thsc_monitorIRstatistics (laserBeam, detector)

  use Driver_interface,       ONLY : Driver_abortFlash

  use ThomsonScattering_data, ONLY : thsc_globalComm,           &
                                     thsc_globalMe,             &
                                     thsc_localIrayCount,       &
                                     thsc_localIRcellCount,     &
                                     thsc_localSrayCount,       &
                                     thsc_maxIRcellIrayCount,   &
                                     thsc_maxIRcellSrayCount,   &
                                     thsc_monitorFileUnit,      &
                                     thsc_numberOfAtoms

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector

  integer :: error

  integer :: localCounts   (1:3)
  integer :: localMaxSize  (1:3)
  integer :: totalCounts   (1:3)
  integer :: globalMaxSize (1:3)
!
!
!     ...Get the total number counts on the master.
!
!
  localCounts (1) = thsc_localIRcellCount
  localCounts (2) = thsc_localIrayCount
  localCounts (3) = thsc_localSrayCount

  call MPI_Reduce (localCounts,     &
                   totalCounts,     &
                   3,               &
                   MPI_INTEGER,     &
                   MPI_SUM,         &
                   MASTER_PE,       &
                   thsc_globalComm, &
                   error            )
!
!
!     ...Calculate the largest array sizes needed on a processor. This largest size is
!        first calculated locally on the current processor and then the overall largest
!        maximum is formed on the master.
!
!
  localMaxSize (1) = (IR_CELL_ATTRCOUNT + thsc_numberOfAtoms)     * thsc_localIRcellCount
  localMaxSize (2) =  IR_RAYI_ATTRCOUNT * thsc_maxIRcellIrayCount * thsc_localIRcellCount
  localMaxSize (3) =  IR_RAYS_ATTRCOUNT * thsc_maxIRcellSrayCount * thsc_localIRcellCount

  call MPI_Reduce (localMaxSize,    &
                   globalMaxSize,   &
                   3,               &
                   MPI_INTEGER,     &
                   MPI_MAX,         &
                   MASTER_PE,       &
                   thsc_globalComm, &
                   error            )
!
!
!     ...Record this info onto the monitor file on the master.
!
!
  if (thsc_globalMe == MASTER_PE) then
      write (thsc_monitorFileUnit,'(a,2i4)') '    Laser beam/detector IDs = ',laserBeam, detector
      write (thsc_monitorFileUnit,'(a)'    ) ' --------------------------------------------------- '
      write (thsc_monitorFileUnit,'(a,i8)' ) '   Total number of IR cells = ',totalCounts   (1)
      write (thsc_monitorFileUnit,'(a,i8)' ) '   Total number of  I  rays = ',totalCounts   (2)
      write (thsc_monitorFileUnit,'(a,i8)' ) '   Total number of  S  rays = ',totalCounts   (3)
      write (thsc_monitorFileUnit,'(a,i8)' ) ' Largest IR cell array size = ',globalMaxSize (1)
      write (thsc_monitorFileUnit,'(a,i8)' ) ' Largest  I  ray array size = ',globalMaxSize (2)
      write (thsc_monitorFileUnit,'(a,i8)' ) ' Largest  S  ray array size = ',globalMaxSize (3)
      write (thsc_monitorFileUnit,'(a)'    ) ' --------------------------------------------------- '
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_monitorIRstatistics
