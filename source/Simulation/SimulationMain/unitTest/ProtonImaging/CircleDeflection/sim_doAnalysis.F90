!!****if* source/Simulation/SimulationMain/unitTest/ProtonImaging/CircleDeflection/sim_doAnalysis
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
!!  This routine analyzes the proton imaging results. It gets the data recorded
!!  on the proton detector screen and compares it to the theoretically expected
!!  results.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use Simulation_Data,         ONLY : sim_baseName,                &
                                      sim_globalComm,              &
                                      sim_globalMe,                &
                                      sim_electricField,           &
                                      sim_electricFieldDeflection, &
                                      sim_magneticFluxDensity,     &
                                      sim_screenX,                 &
                                      sim_screenY,                 &
                                      sim_screenJ,                 &
                                      sim_screenkx,                &
                                      sim_screenky,                &
                                      sim_screenkz,                &
                                      sim_xCenter,                 &
                                      sim_zCenter
                                      
  use ProtonImaging_Data,      ONLY : pi_beams,                   &
                                      pi_detectorLNwriteFormat,   &
                                      pi_MeV2erg,                 &
                                      pi_protonChargePerMass,     &
                                      pi_protonMass,              &
                                      pi_relativisticTracing,     &
                                      pi_screenProtonDiagnostics, &
                                      pi_speedOfLight

  use Driver_interface,        ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: fileExists

  integer :: error
  integer :: fileUnit
  integer :: n, nProtons
  integer :: ut_getFreeFileUnit

  real    :: c,m,E

  real    :: B, Blimit
  real    :: deltaR
  real    :: Dy
  real    :: J, kx, ky, kz, kMag
  real    :: maxDeltaR, maxMagk, maxValJ
  real    :: minDeltaR, minMagk, minValJ
  real    :: P
  real    :: r,x,y
  real    :: r0, v0
  real    :: Qm
  real    :: sumDeltaR, sumMagk, sumValJ
  real    :: thrDeltaR, thrMagk, thrValJ
  real    :: yInv
!
!
!     ...The 'perfect' indicator will be set initially to false as a default on all
!        processors. Only the master processor perfroms the analysis and has thus the
!        possibility to change its status to true. The logical status of this indicator
!        will be broadcast from the master to all processors after the analysis has been
!        performed.
!
!
  perfect = .false.

  if (sim_globalMe == MASTER_PE) then

      fileName = trim (sim_baseName) // "ProtonDetectorFile01"

      inquire (file = fileName, exist = fileExists)

      if (fileExists) then
          fileUnit = ut_getFreeFileUnit ()
          open (fileUnit, file = fileName)

          nProtons = 0
          do
            read (fileUnit, pi_detectorLNwriteFormat, end=10) x,y
            nProtons = nProtons + 1
          end do

 10       rewind (fileUnit)

          if (pi_screenProtonDiagnostics) then

              allocate (sim_screenX  (1:nProtons))
              allocate (sim_screenY  (1:nProtons))
              allocate (sim_screenJ  (1:nProtons))
              allocate (sim_screenkx (1:nProtons))
              allocate (sim_screenky (1:nProtons))
              allocate (sim_screenkz (1:nProtons))

              do n = 1,nProtons
                 read (fileUnit, pi_detectorLNwriteFormat) x,y,J,kx,ky,kz
                 sim_screenX  (n) = x
                 sim_screenY  (n) = y
                 sim_screenJ  (n) = J
                 sim_screenkx (n) = kx
                 sim_screenky (n) = ky
                 sim_screenkz (n) = kz
              end do

          else

              allocate (sim_screenX (1:nProtons))
              allocate (sim_screenY (1:nProtons))

              do n = 1,nProtons
                 read (fileUnit, pi_detectorLNwriteFormat) x,y
                 sim_screenX (n) = x
                 sim_screenY (n) = y
              end do

          end if
      else
          call Driver_abortFlash ('Proton detector file does not exist!')
      endif
!
!
!     ...Calculate theoretical data.
!
!
      c  = pi_speedOfLight
      m  = pi_protonMass
      E  = sim_electricField                      ! Gauss
      B  = sim_magneticFluxDensity                ! Gauss
      Qm = pi_protonChargePerMass
      v0 = pi_beams (1) % initialProtonSpeed      ! in cm/s
      Dy = 1.0                                    ! length of domain in y direction
      r0 = 0.5                                    ! radius of proton circle

      if (pi_relativisticTracing) then
          Qm = Qm * sqrt (1.0 - v0 * v0 / (pi_speedOfLight * pi_speedOfLight))
      end if

      Blimit = c * v0 / (Dy * Qm)
      write (*,'(a,es14.6)') ' B limit = ',Blimit

      if (sim_electricFieldDeflection) then
          P = Dy * E * Qm / (v0 + v0)
          thrDeltaR = Dy * P / v0
          if (pi_relativisticTracing) then
              P = P / c
              P = (sinh (P) ** 2) / (P * P)
              thrDeltaR = thrDeltaR * P
          end if
      else
          thrDeltaR = c * v0 * (1.0 - sqrt (1.0 - (Dy * B * Qm / (c * v0)) ** 2)) / (B * Qm)
      end if

      if (pi_screenProtonDiagnostics) then
          x    = Dy * B * Qm / (c * v0)
          yInv = c * v0 / (r0 * B * Qm)

          thrMagk = B * Dy * asin (x) / x
          thrValJ = B * (asin (x) - (2.0 * (1.0 + yInv) / sqrt (1.0 + yInv + yInv)) &
                       * atan (x * sqrt (1.0 + yInv + yInv) / (1.0 + sqrt (1.0 - x*x))))
      end if
!
!
!     ...Analyze the proton (x,y) pairs.
!
!
      sumDeltaR = 0.0
      minDeltaR = huge (1.0)
      maxDeltaR = 0.0

      do n = 1,nProtons
         x = sim_screenX (n) * 3.0     ! screen magnification
         y = sim_screenY (n) * 3.0     ! screen magnification
         x = x - sim_xCenter
         y = y - sim_zCenter
         r = sqrt (x * x + y * y)
         deltaR = r - 0.5              ! subtract the beam radius

         sumDeltaR = sumDeltaR + deltaR
         minDeltaR = min (DeltaR, minDeltaR)
         maxDeltaR = max (DeltaR, maxDeltaR)
      end do

      write (*,'(a,es14.5)') ' deltaR (max) = ',maxDeltaR
      write (*,'(a,es14.5)') ' deltaR (min) = ',minDeltaR
      write (*,'(a,es14.5)') ' deltaR (avg) = ',sumDeltaR / real (nProtons)
      write (*,'(a,es14.5)') ' deltaR (thr) = ',thrDeltaR
!
!
!     ...Analyze the magnitude of the magnetic diagnostics k and J.
!
!
      if (pi_screenProtonDiagnostics) then

          sumValJ = 0.0
          minValJ =   huge (1.0)
          maxValJ = - huge (1.0)

          do n = 1,nProtons
             J = sim_screenJ (n)
             sumValJ = sumValJ + J
             minValJ = min (J, minValJ)
             maxValJ = max (J, maxValJ)
          end do

          write (*,'(a,es14.5)') ' J (max) = ',maxValJ
          write (*,'(a,es14.5)') ' J (min) = ',minValJ
          write (*,'(a,es14.5)') ' J (avg) = ',sumValJ / real (nProtons)
          write (*,'(a,es14.5)') ' J (thr) = ',thrValJ

          sumMagk = 0.0
          minMagk =   huge (1.0)
          maxMagk = - huge (1.0)

          do n = 1,nProtons
             kx = sim_screenkx (n)
             ky = sim_screenky (n)
             kz = sim_screenkz (n)
             kMag = sqrt (kx * kx + ky * ky + kz * kz)
             sumMagk = sumMagk + kMag
             minMagk = min (kMag, minMagk)
             maxMagk = max (kMag, maxMagk)
          end do

          write (*,'(a,es14.5)') ' |k| (max) = ',maxMagk
          write (*,'(a,es14.5)') ' |k| (min) = ',minMagk
          write (*,'(a,es14.5)') ' |k| (avg) = ',sumMagk / real (nProtons)
          write (*,'(a,es14.5)') ' |k| (thr) = ',thrMagk

      end if
  end if
!
!
!     ...Broadcast the 'perfect' indicator.
!
!
  perfect = .false.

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
