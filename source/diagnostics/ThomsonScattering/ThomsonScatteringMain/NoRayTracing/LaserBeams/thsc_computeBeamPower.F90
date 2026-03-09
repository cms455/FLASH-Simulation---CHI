!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserBeams/thsc_computeBeamPower
!!
!! NAME
!!
!!  thsc_computeBeamPower
!!
!! SYNOPSIS
!!
!!  call thsc_computeBeamPower (real (in)   :: timeStep,
!!                              real (in)   :: timeSimulation,
!!                              integer(in) :: pulseNumber, 
!!                              real (out)  :: beamPower)
!!
!! DESCRIPTION
!!
!!  Computes the average power of the beam between the time frame:
!!
!!             timeSimulation --> timeSimulation + timeStep
!!
!!  from the pulse data supplied. Zero beam power is returned, if the time
!!  frame is outside the pulse defining time range.
!!
!! ARGUMENTS
!!
!!  timeStep       : current time step value
!!  timeSimulation : current simulation time
!!  pulseNumber    : pulse identification number
!!  beamPower      : the average beam power obtained
!!
!! NOTES
!!
!!***

subroutine thsc_computeBeamPower (timeStep, timeSimulation, pulseNumber, beamPower)

  use ThomsonScattering_data,   ONLY : thsc_numberOfPulses,        &
                                       thsc_pulseNumberOfSections, &
                                       thsc_pulses

  use Driver_interface,         ONLY : Driver_abortFlash
  
  use ut_interpolationInterface,ONLY : ut_hunt, ut_polint
  implicit none


  real,    intent (in)  :: timeStep
  real,    intent (in)  :: timeSimulation
  integer, intent (in)  :: pulseNumber
  real,    intent (out) :: beamPower

  logical :: noPulse

  integer, PARAMETER :: op = 2  ! interpolation is linear
  integer :: i1
  integer :: numberOfSections

  real    :: ignoredError
  real    :: timeMax, timeMaxPulse
  real    ::          timeMinPulse
!
!
!     ...Catch bad pulse ID number and set time window limits.
!
!
  if ((pulseNumber < 1) .or. (pulseNumber > thsc_numberOfPulses)) then
       call Driver_abortFlash ("thsc_computeBeamPower: invalid pulse number!")
  end if

  timeMax = timeSimulation ! timeStep has already been added to the interval star time
!
!
!     ...Check, if time window is out of pulse time boundaries. Return with zero
!        beam power in this case.
!
!
!
!             P |
!               |
!               |                /o------o\
!               |               / |      | \
!               |              /  |      |  \
!               |             /   |      |   \     /o
!               |            o    |      |    \   / |
!               |            |    |      |     \ /  |
!               |            |    |      |      o   |
!               |            |    |      |      |   |
!                ------------------------------------------------
!                           t1   t2     t3     t4  t5           T
!                  ^      ^                            ^      ^
!                  |      |                            |      |
!                  |      |                            |      |
!                  |   timeMax                         |   timeMax
!               timeMin                             timeMin
!
!
!
  numberOfSections = thsc_pulseNumberOfSections    (pulseNumber)
  timeMinPulse     = thsc_pulses (1               , pulseNumber) % pulseTime
  timeMaxPulse     = thsc_pulses (numberOfSections, pulseNumber) % pulseTime

  noPulse = (timeMax < timeMinPulse) .or. (timeMax > timeMaxPulse)

  if (noPulse) then
      beamPower = 0.0
      return
  end if

!!$  call ut_hunt(x,n,y_c,kat)
!!$  kat = max(1, min(kat - op/2 + 1, n - op + 1))
!!$  call ut_polint(x(kat),var(kat),op,y_c,var_c,err_int)

  call ut_hunt(thsc_pulses(:,pulseNumber)%pulseTime,numberOfSections,timeMax,i1)
  i1 = max(1, min(i1 - op/2 + 1, numberOfSections - op + 1))
  call ut_polint(thsc_pulses(i1:i1+op-1,pulseNumber)%pulseTime,  &
                 thsc_pulses(i1:i1+op-1,pulseNumber)%pulsePower, &
                 op, &
                 timeMax, beamPower,                     &
                 ignoredError)
  return
end subroutine thsc_computeBeamPower
