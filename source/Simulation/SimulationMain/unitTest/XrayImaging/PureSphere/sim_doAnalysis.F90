!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere/sim_doAnalysis
!!
!! NAME 
!!
!!  sim_doAnalysis
!!
!! SYNOPSIS
!!
!!  sim_doAnalysis (logical (out) :: perfect)
!!
!! DESCRIPTION
!!
!!  This routine analyzes the X-ray imaging results. It gets the data recorded
!!  on the X-ray detector screen(s) and compares it to the theoretically expected
!!  results.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use Simulation_Data,         ONLY : sim_baseName,           &
                                      sim_centerX,            &
                                      sim_centerY,            &
                                      sim_centerZ,            &
                                      sim_densitySphere,      &
                                      sim_globalComm,         &
                                      sim_globalMe,           &
                                      sim_radiusInnersphere,  &
                                      sim_radiusOutersphere,  &
                                      sim_screenX,            &
                                      sim_screenY,            &
                                      sim_screenI,            &
                                      sim_sphereRadius
                                      
  use XrayImaging_Data,        ONLY : xray_detectorLNwriteFormat, &
                                      xray_detectors,             &
                                      xray_numberOfDetectors

  use Multispecies_interface,  ONLY : Multispecies_getProperty
  
  use Driver_interface,        ONLY : Driver_abortFlash

  use xray_interface,          ONLY : xray_atomicOpacity

#include "Flash_mpi_implicitNone.fh"

#include "Multispecies.h"
#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

  character (len = 2                ) :: charDetectorID
  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: distanceInnerGTzero, distanceExactGTzero, distanceOuterGTzero
  logical :: fileExists
  logical :: perpXrays

  integer :: detector
  integer :: energyLevels
  integer :: error
  integer :: fileUnit
  integer :: level
  integer :: n, nXrays
  integer :: ut_getFreeFileUnit

  integer :: Zvalue (1:MS_MAXELEMS)

  real    :: attenuation
  real    :: cLLx, cLLy, cLLz
  real    :: cLRx, cLRy, cLRz
  real    :: cosPhiSqr, sinPhiSqr
  real    :: cULx, cULy, cULz
  real    :: CSdotOs, CSMagSqr
  real    :: CSx, CSy, CSz
  real    :: Cx, Cy, Cz
  real    :: deltaD
  real    :: distance
  real    :: Dx, Dy, Dz
  real    :: energyXrays, energyFraction
  real    :: I, Iinner, Iexact, Iouter
  real    :: opacity, opacitySphere
  real    :: OSMagSqr
  real    :: OSx, OSy, OSz
  real    :: Ox, Oy, Oz
  real    :: rSqr, rInnerSqr, rExactSqr, rOuterSqr
  real    :: sideLength
  real    :: Sx, Sy, Sz
  real    :: x,y
!
!
!     ...Calculate first the inner and outer sphere radius for error control.
!
!
  call sim_radiusInnerOuterSphere ()
!
!
!     ...The 'perfect' indicator will be set initially to false as a default on all
!        processors. Only the master processor performs the analysis and has thus the
!        possibility to change its status to true. The logical status of this indicator
!        will be broadcast from the master to all processors after the analysis has been
!        performed.
!
!
  perfect = .false.                    ! assume nothing is 'perfect' initially

  if (sim_globalMe == MASTER_PE) then

      perfect = .true.                 ! assume a perfect situation unless proven below otherwise

      do detector = 1, xray_numberOfDetectors

         write (*,*) ' Analyzing detector # ',detector
         write (charDetectorID,'(I2.2)') detector
         fileName = trim (sim_baseName) // "XrayDetectorFile" // charDetectorID

         inquire (file = fileName, exist = fileExists)

         if (fileExists) then
             fileUnit = ut_getFreeFileUnit ()
             open (fileUnit, file = fileName)

             nXrays = 0
             do
               read (fileUnit, xray_detectorLNwriteFormat, end=10) x
               nXrays = nXrays + 1
             end do

 10          rewind (fileUnit)

             allocate (sim_screenX (1:nXrays))
             allocate (sim_screenY (1:nXrays))
             allocate (sim_screenI (1:nXrays))

             do n = 1,nXrays
                read (fileUnit, xray_detectorLNwriteFormat) x,y,I
                sim_screenX (n) = x
                sim_screenY (n) = y
                sim_screenI (n) = I
             end do

             close (fileUnit)
         else
             call Driver_abortFlash ('X-ray detector file does not exist!')
         endif
!
!
!     ...Analyze the X-ray intensities of current detector and compare them with
!        theoretical values.
!
!
         rInnerSqr = sim_radiusInnersphere * sim_radiusInnersphere
         rExactSqr = sim_sphereRadius      * sim_sphereRadius
         rOuterSqr = sim_radiusOutersphere * sim_radiusOutersphere

         energyLevels = xray_detectors (detector) % energyLevelCount
         perpXrays    = xray_detectors (detector) % perpendicularXrays
         sideLength   = xray_detectors (detector) % sideLength
         cLLx         = xray_detectors (detector) % cornerLowerLeftX
         cLLy         = xray_detectors (detector) % cornerLowerLeftY
         cLLz         = xray_detectors (detector) % cornerLowerLeftZ
         cLRx         = xray_detectors (detector) % cornerLowerRightX
         cLRy         = xray_detectors (detector) % cornerLowerRightY
         cLRz         = xray_detectors (detector) % cornerLowerRightZ
         cULx         = xray_detectors (detector) % cornerUpperLeftX
         cULy         = xray_detectors (detector) % cornerUpperLeftY
         cULz         = xray_detectors (detector) % cornerUpperLeftZ
         Dx           = xray_detectors (detector) % centerX
         Dy           = xray_detectors (detector) % centerY
         Dz           = xray_detectors (detector) % centerZ
         Ox           = xray_detectors (detector) % originX
         Oy           = xray_detectors (detector) % originY
         Oz           = xray_detectors (detector) % originZ
         Cx           = sim_centerX                                  ! center location
         Cy           = sim_centerY                                  ! of sphere
         Cz           = sim_centerZ                                  !
 
         call Multispecies_getProperty (SPHR_SPEC, MS_ZELEMS, Zvalue)

         opacitySphere = 0.0
         do level = 1, energyLevels
            energyXrays    = xray_detectors (detector) % energyLevels    (level)
            energyFraction = xray_detectors (detector) % energyFractions (level)
            call xray_atomicOpacity (Zvalue (1), energyXrays, opacity)
            opacitySphere = opacitySphere + energyFraction * opacity
         end do

         do n = 1,nXrays

            x = sim_screenX (n)
            y = sim_screenY (n)
            I = sim_screenI (n)

            Sx = (1.0 - x - y) * cLLx + x * cLRx + y * cULx      ! global screen point x-coordinate
            Sy = (1.0 - x - y) * cLLy + x * cLRy + y * cULy      ! global screen point y-coordinate
            Sz = (1.0 - x - y) * cLLz + x * cLRz + y * cULz      ! global screen point z-coordinate

            CSx = Cx - Sx
            CSy = Cy - Sy
            CSz = Cz - Sz

            if (perpXrays) then
                OSx = Cx - Dx        !
                OSy = Cy - Dy        ! mimics an infinite X-ray origin
                OSz = Cz - Dz        !
            else
                OSx = Ox - Sx
                OSy = Oy - Sy
                OSz = Oz - Sz
            end if

            CSdotOs   = CSx * OSx + CSy * OSy + CSz * OSz
            CSMagSqr  = CSx * CSx + CSy * CSy + CSz * CSz
            OSMagSqr  = OSx * OSx + OSy * OSy + OSz * OSz
            cosPhiSqr = CSdotOs * CSdotOs / (CSMagSqr * OSMagSqr)
            sinPhiSqr = 1.0 - cosPhiSqr

            distanceInnerGTzero = (rInnerSqr > sinPhiSqr * CSMagSqr)
            distanceExactGTzero = (rExactSqr > sinPhiSqr * CSMagSqr)
            distanceOuterGTzero = (rOuterSqr > sinPhiSqr * CSMagSqr)

!            write (*,*) ' ----------------------------------------- '
!            write (*,'(a,3(f20.12))') ' Sx,Sy,Sz    = ',Sx,Sy,Sz
!            write (*,'(a,3(f20.12))') ' Ox,Oy,Oz    = ',Ox,Oy,Oz
!            write (*,'(a,3(f20.12))') ' CSx,CSy,CSz = ',CSx,CSy,CSz
!            write (*,'(a,3(f20.12))') ' OSx,OSy,OSz = ',OSx,OSy,OSz
!            write (*,'(a,1(f20.12))') ' sinPhiSqr   = ',sinPhiSqr

            if (distanceInnerGTzero) then
                distance = 2.0 * sqrt (rInnerSqr - sinPhiSqr * CSMagSqr)
                attenuation = opacitySphere * sim_densitySphere * distance
                Iinner = exp (- attenuation)
            else
                Iinner = 1.0      ! no attenuation
            end if

            if (distanceExactGTzero) then
                distance = 2.0 * sqrt (rExactSqr - sinPhiSqr * CSMagSqr)
                attenuation = opacitySphere * sim_densitySphere * distance
                Iexact = exp (- attenuation)
            else
                Iexact = 1.0      ! no attenuation
            end if

            if (distanceOuterGTzero) then
                distance = 2.0 * sqrt (rOuterSqr - sinPhiSqr * CSMagSqr)
                attenuation = opacitySphere * sim_densitySphere * distance
                Iouter = exp (- attenuation)
            else
                Iouter = 1.0      ! no attenuation
            end if

            perfect = perfect .and. (I <= Iinner) .and. (I >= Iouter)

            if (.not.((I <= Iinner) .and. (I >= Iouter))) then
                 write (*,'(a,i8,4(f20.12))') ' n,Iinner,Iexact,Iouter,I = ',n,Iinner,Iexact,Iouter,I
            end if
         end do
!
!
!     ...Deallocate temporary arrays.
!
!
         if (allocated (sim_screenX) ) deallocate (sim_screenX)
         if (allocated (sim_screenY) ) deallocate (sim_screenY)
         if (allocated (sim_screenI) ) deallocate (sim_screenI)
!
!
!     ...Take next detector for analysis.
!
!
      end do
  end if
!
!
!     ...Broadcast the 'perfect' indicator.
!
!
  call MPI_Bcast (perfect,        &
                  1,              &
                  MPI_LOGICAL,    &
                  MASTER_PE,      &
                  sim_globalComm, &
                  error           )
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doAnalysis
