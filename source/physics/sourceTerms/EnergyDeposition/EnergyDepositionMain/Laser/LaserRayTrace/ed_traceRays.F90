!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserRayTrace/ed_traceRays
!!
!! NAME
!!
!!  ed_traceRays
!!
!! SYNOPSIS
!!
!!  call ed_traceRays (real, intent (in) :: timeStep)
!!
!! DESCRIPTION
!!
!!  Follows the collection of all rays at this stage through one block and deposits their energy
!!  in those blocks. This routine calls the appropriate subroutines according to the domain
!!  grid geometry specified.
!!
!! ARGUMENTS
!!
!!  timeStep : Current time step
!!
!!***

subroutine ed_traceRays (timeStep) 

  use Driver_interface,       ONLY : Driver_abortFlash

  use ed_interface,           ONLY : ed_confineRayAngles3DCyl, &
                                     ed_traceRays1DRec,        &
                                     ed_traceRays2DCyl3D,      &
                                     ed_traceRays2DRec,        &
                                     ed_traceRays3DCyl,        &
                                     ed_traceRays3DRec

  use EnergyDeposition_data,  ONLY : ed_gridGeometry,               &
                                     ed_laser3Din2D,                &
                                     ed_laserIONumberOfRaysWritten, &
                                     ed_meshComm,                   &
                                     ed_meshMe,                     &
                                     ed_rayCount,                   &
                                     ed_rayHitsNonNeighborBlock,    &
                                     ed_raysMovedIntoDomain,        &
                                     ed_useAsyncLaserComm

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "EnergyDeposition.h"

  real, intent (in) :: timeStep

  integer :: error
!
!
!     ...Initialize some indicators.
!
!
  ed_laserIONumberOfRaysWritten = 0
  ed_rayHitsNonNeighborBlock    = .false.
!
!
!     ...Select the appropriate subroutine.
!
!
  if (ed_rayCount > 0) then

      select case (ed_gridGeometry)

        case (GRID_1DCARTESIAN);   call ed_traceRays1DRec (timeStep)
        case (GRID_1DCYLINDRICAL); call ed_traceRays1DRec (timeStep)
        case (GRID_2DCARTESIAN);   call ed_traceRays2DRec (timeStep)
        case (GRID_3DCARTESIAN);   call ed_traceRays3DRec (timeStep)
        case (GRID_3DCYLINDRICAL); call ed_traceRays3DCyl (timeStep)
        case (GRID_2DCYLINDRICAL)

          if (ed_laser3Din2D) then
              call ed_traceRays2DCyl3D (timeStep)
          else
              call ed_traceRays2DRec (timeStep)
          end if

        case default
          call Driver_abortFlash ('[ed_traceRays] ERROR: unknown geometry')
      end select

  end if
!
!
!     ...Communicate to all processors, if at least one ray hits potentially
!        a non-neighboring block. If the case, we need to make sure that the
!        rays still considered in the domain actually have valid coordinates
!        within the domain. As an example, in 3D cylindrical geometries, the
!        rays may have an angle > 2pi due to nudging and still be considered
!        to be in the domain, if the angular dimension is periodic. In this
!        case, the correct angle would be obtained by subtracting 2pi.
!
!        !! WARNING !!
!
!        In case asynchronous laser communication was specified, the underlaying
!        structure of non-blocking MPI calls makes it impossible to place an
!        MPI allreduce call at this place, due to potential deadlocks. Hence
!        the MPI allreduce can only be called, if NO asynchronous laser transport
!        has been requested. Note that the tricks done below arise due to the
!        two ways the Grid particle unit can handle the transport of rays: 1)
!        point to point using block neighbor info and 2) the sieve algorithm
!        using ray coordinates to determine new blocks. Hence, if asynchronous
!        ray transport has been requested, we only need to make sure that the
!        ray coordinates are proper (confined), as the asynchronous transport
!        uses strictly ray coordinates for finding new blocks.
!
!
  if (.not.ed_useAsyncLaserComm) then

       call MPI_Allreduce (MPI_IN_PLACE,               &  ! output overwrites input
                           ed_rayHitsNonNeighborBlock, &  ! indicator
                           1,                          &  ! number of elements per processor
                           MPI_LOGICAL,                &  ! indicator type
                           MPI_LOR,                    &  ! at least 1 indicator true -> all true
                           ed_meshComm,                &  ! communicator handle
                           error                       )  ! error handle

       if (ed_rayHitsNonNeighborBlock) then
           if (ed_rayCount > 0) then
               select case (ed_gridGeometry)
                 case (GRID_3DCYLINDRICAL); call ed_confineRayAngles3DCyl ()
               end select
           end if
       end if
  else
       if (ed_rayCount > 0) then
           select case (ed_gridGeometry)
             case (GRID_3DCYLINDRICAL); call ed_confineRayAngles3DCyl ()
           end select
       end if
  end if

!  if (ed_meshMe == MASTER_PE) then
!      write (*,*) ' ed_rayHitsNonNeighborBlock = ',ed_rayHitsNonNeighborBlock
!  end if
!
!
!     ...After at least one call to the ray tracing routine, the rays have
!        moved into the domain.
!
!
  ed_raysMovedIntoDomain = .true.
!
!
!    ...Ready!
!
!
  return
end subroutine ed_traceRays
