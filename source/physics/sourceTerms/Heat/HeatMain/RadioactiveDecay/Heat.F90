!!****if* source/physics/sourceTerms/Heat/HeatMain/RadioactiveDecay/Heat
!!
!! NAME
!!  
!!  Heat 
!!
!!
!! SYNOPSIS
!! 
!!  call Heat (integer(IN) :: blockCount,
!!             integer(IN) :: blockList(blockCount),
!!             real(IN)    :: dt,
!!             real(IN)    :: time)
!!
!!  
!!  
!! DESCRIPTION
!!
!!  Apply the Ni-Co heatting source term operator to a block of
!!  zones. The energy generation rate is used to update the
!!  internal energy in the zone. This implementation essentially
!!  follows the SNEC code.
!!
!!  After we update variables, call the eos if necessary to update
!!  pressures and temperatures based on the phenomenological
!!  heating.
!!  
!!
!! ARGUMENTS
!!
!!  blockCount : number of blocks to operate on
!!  blockList  : list of blocks to operate on
!!  dt         : current timestep
!!  time       : current time
!!
!! SIDE EFFECTS
!!
!!  May modify the following variables in UNK:
!!
!!    ht_iprimeVar    (e.g., IPRI_MSCALAR - for saving expensive part of last computed deposition rate, if defined)
!!    ht_depoVar      (e.g., DEPO_VAR - for viz or postprocessing, or for saving last computed deposition rate, if defined)
!!    EDEP_VAR        (for viz or postprocessing, if defined)
!!    ht_heatAccumVar (e.g., HTAC_MSCALAR - for viz or postprocessing, if defined)
!!    ENER_VAR
!!    EINT_VAR
!!    EELE_VAR
!!    other variables that may change as a result of calling Eos_wrapped
!!
!!***
subroutine Heat (blockCount,blockList,dt,time)
  !
  !==============================================================================
!!$  use Heat_data, ONLY: ht_x0, ht_y0, ht_z0,&
!!$       ht_stat, ht_q, ht_sig, ht_tstar, ht_t0, ht_tau, ht_tmin, &
!!$       useHeat, ht_meshMe, ht_numProcs

  use Heat_data
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_getBlkIndexLimits, &
       Grid_getCellCoords, Grid_releaseBlkPtr
  use Eos_interface, ONLY : Eos_wrapped
  use Driver_interface, ONLY: Driver_abortFlash
  use ut_interpolationInterface, ONLY: ut_hunt, ut_polint
  !
#include "constants.h"
#include "Flash.h"
#include "Flash_mpi_implicitNone.fh"


  integer,intent(IN) :: blockCount
  integer,dimension(blockCount),intent(IN)::blockList
  real,intent(IN) :: dt,time
  integer :: blockID,lb
  real,pointer,dimension(:,:,:,:):: solnData
  real :: tranheat, argm, sdot
  !
  real :: tmp, rho, ei, ek
  !
  real,allocatable, dimension(:) :: xCenter, yCenter, zCenter
  real :: xx, yy, zz
  integer,dimension(MDIM)  :: dimSize
  logical :: gcell = .true.
  integer,dimension(LOW:HIGH,MDIM) :: blkLimits,blkLimitsGC

  integer :: i,j,k
  !===========================NI56 HEATING=================================================

  real :: day, ni56, r_Ni, nimin, ye, theta_min, theta_max, delta_theta, theta, prev_theta
  real :: delta_r
  real :: I_dep_av, I_dep, r_x, r_max, r_j, dens_j, kappa_gamma_j, ni56_j, eps_ni, error
  integer :: i_Ni, imax, ierr, blockcountlocal, icount, global_blockcount, l, jj, kk
  integer :: i_global, i_j, ii_r, ii_th
  integer, parameter :: N_angular = 100, N_radial = 1000
  real, parameter :: tau_co = 113.6, tau_ni = 8.8
  real, allocatable, DIMENSION(:) :: dens_global, ni56_global, rr_global 
  integer, DIMENSION(ht_numProcs) :: blockcounts, receivedispl
  real, allocatable :: sendbuff(:,:), receivebuff(:,:)
  real, allocatable :: kappa_gamma(:)
  logical, save :: itsanewday = .FALSE.
  integer, save :: currentday = -1

  !========================================================================================
  !
  day = 86400. !86400.
  nimin = 1.0d-5 ! Minimum Ni-56 mass fraction for determination of r_Ni
  theta_max = PI

  if(.not.useHeat) return

  if(time < 0.0 * day) return   !M: When to start depositing radioactive energy

  if(int(time/day) >= currentday + 1) then
     currentday = int(time/day)
     itsanewday = .TRUE.
  endif

  if (itsanewday) then
999  format('[Heat] Day',I4,' has just begun!')
     if (ht_meshMe == MASTER_PE) print 999,currentday
  else
     if (ht_iprimeVar .LE. 0 .AND. ht_depoVar .LE. 0) then
        ! Every time is like a new day if iprimevar and depovar go away.
        if (ht_meshMe == MASTER_PE) print*,'There are no iprime and no depo variables, so we have to do a lot of work.'
        itsanewday = .TRUE.        !pretend every step that it is a new day
     end if
  end if


  eps_ni = 3.9e+10*exp(-(time/86400.)/tau_ni) + 6.78e+09*(exp(-(time/86400.)/tau_co)-exp(-(time/86400.)/tau_ni))

  if (itsanewday) then

     blockcountlocal = blockCount

     call MPI_Allgather(blockcountlocal, 1, FLASH_INTEGER, blockcounts, 1, FLASH_INTEGER, &
          ht_meshComm, ierr)

     global_blockCount = sum(blockCounts)

     allocate(sendbuff(4,1:NXB*blockCount))

     icount = 0
     do lb = 1, blockCount
        blockID=blockList(lb)
        call Grid_getBlkPtr(blockID,solnData)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        dimSize(:)=blkLimitsGC(HIGH,:)-blkLimitsGC(LOW,:)+1

        allocate(xCenter(dimSize(IAXIS)))
        call Grid_getCellCoords(IAXIS,blockID,&
             CENTER,gcell,xCenter,dimSize(IAXIS))

        do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
           if (NDIM == 3) zz = zCenter(k)
           !
           do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
              if (NDIM >= 2) yy = yCenter(j)

              do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

                 icount = icount + 1

                 sendbuff(1,icount) = xCenter(i)
                 sendbuff(2,icount) = solnData(DENS_VAR,i,j,k)
                 sendbuff(3,icount) = solnData(NI56_SPEC,i,j,k)
                 sendbuff(4,icount) = solnData(YE_MSCALAR,i,j,k)

              enddo

           enddo

        enddo

        deallocate(xCenter)
        call Grid_releaseBlkPtr(blockID,solndata)

     enddo

     allocate(receivebuff(4,NXB*global_blockCount))

     receivedispl(1) = 0

     do l = 2,ht_numProcs

        receivedispl(l) = receivedispl(l-1) + blockCounts(l-1)

     enddo

     call MPI_Allgatherv(sendbuff,  NXB*blockCount*4, FLASH_REAL, receivebuff, blockCounts(:)*NXB*4, receivedispl(:)*NXB*4, &
          FLASH_REAL, ht_meshComm, ierr)

     deallocate(sendbuff)

     allocate(dens_global(1:global_blockCount*NXB))
     allocate(kappa_gamma(1:global_blockCount*NXB))
     allocate(ni56_global(1:global_blockCount*NXB))
     allocate(rr_global(1:global_blockCount*NXB))

     rr_global(:) = receivebuff(1,:)
     dens_global(:) = receivebuff(2,:)
     ni56_global(:) = receivebuff(3,:)
     kappa_gamma(:) = 0.06 * receivebuff(4,:)

     deallocate(receivebuff)

     ! Calculate radius of Nickel sphere
     i_Ni = 0
     do kk = size(rr_global),1,-1
        if(ni56_global(kk).gt.nimin) then
           r_Ni = rr_global(kk)
           i_Ni = kk
           exit
        endif
     enddo

     if (i_Ni == 0) then
        call Driver_abortFlash('There is no Ni-56 in the model')
     endif

     if (i_Ni == size(rr_global)) then
        r_Ni = r_Ni + 0.5*(r_Ni - rr_global(i_Ni-1))
     else
        r_Ni = 0.5 * (r_Ni + rr_global(i_Ni+1))
     end if


     do lb = 1, blockCount
        blockID=blockList(lb)
        !
        call Grid_getBlkPtr(blockID,solnData)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        dimSize(:)=blkLimitsGC(HIGH,:)-blkLimitsGC(LOW,:)+1
        if (NDIM > 2)then
           allocate(zCenter(dimSize(KAXIS)))
           call Grid_getCellCoords(KAXIS,blockID,&
                CENTER,gcell,zCenter,dimSize(KAXIS))
        end if
        if (NDIM > 1)then
           allocate(yCenter(dimSize(JAXIS)))
           call Grid_getCellCoords(JAXIS,blockID,&
                CENTER,gcell,yCenter,dimSize(JAXIS))
        end if

        allocate(xCenter(dimSize(IAXIS)))
        call Grid_getCellCoords(IAXIS,blockID,&
             CENTER,gcell,xCenter,dimSize(IAXIS))



        do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
           if (NDIM == 3) zz = zCenter(k)
           !
           do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
              if (NDIM >= 2) yy = yCenter(j)

              do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

                 i_global = i - blkLimits(LOW,IAXIS) + 1 + (lb-1)*NXB + receivedispl(ht_meshMe+1)*NXB

                 if(i_global.lt.i_Ni)then
                    theta_min = 0.0
                 elseif(i_global == i_Ni)then
                    theta_min = PI/2.0
                 else
                    theta_min = acos(-sqrt(rr_global(i_global)**2-r_Ni**2)/rr_global(i_global))
                 endif

                 I_dep_av = 0.0
                 delta_theta = (theta_max - theta_min)/N_angular
                 theta = theta_max

                 do ii_th = N_angular,1,-1
                    theta = (real(2*ii_th-1            )/real(2*N_angular)) * theta_max + &
                            (real(2*(N_angular-ii_th)+1)/real(2*N_angular)) * theta_min
                    if (ii_th .NE. N_angular) delta_theta = prev_theta - theta

                    if((rr_global(i_global)*cos(theta))**2 &
                         -(rr_global(i_global)**2-r_Ni**2) <= 0.) then

                       print*,'TESTING', rr_global(i_global), r_Ni, theta, cos(theta)

                    endif

                    r_max = -rr_global(i_global)*cos(theta) + sqrt( &
                         ABS( (rr_global(i_global)*cos(theta))**2 &
                             -(rr_global(i_global)**2-r_Ni**2) )) ! ABS within sqrt to protect against numerical crap


                    delta_r = r_max/N_radial
                    I_dep = 0.
                    r_x = r_max

                    do ii_r = N_radial,1,-1
                       r_x = r_max * (real(ii_r)-0.5)/real(N_radial) 
                       r_j = sqrt(rr_global(i_global)**2 + r_x**2 + 2.0d0*rr_global(i_global)*r_x*cos(theta))

                       call ut_hunt(rr_global,size(rr_global),r_j,i_j)

                       if (i_j .ge. size(rr_global)) then
                          i_j = size(rr_global) - 1
                       endif

                       i_j = max(i_j,1)

                       call ut_polint(rr_global(i_j),dens_global(i_j),2,r_j,dens_j,error)
                       call ut_polint(rr_global(i_j),kappa_gamma(i_j),2,r_j,kappa_gamma_j,error)
                       call ut_polint(rr_global(i_j),ni56_global(i_j),2,r_j,ni56_j,error)

                       I_dep = I_dep*exp(-delta_r*kappa_gamma_j*dens_j) + &
                            ni56_j*(1.0-exp(-delta_r*kappa_gamma_j*dens_j))

                       !                       if(xCenter(i).gt.2.0*r_Ni)then
                       !                       print*,'Testing deposition',theta,r_j,delta_r,I_dep,kappa_gamma_j,dens_j
                       !                       endif


                    enddo

                    I_dep_av = I_dep_av + I_dep*sin(theta)*delta_theta/2.0d0

                    prev_theta = theta

                 enddo



!!$                 eps_ni = 3.9e+10*exp(-(time/86400.)/tau_ni) + 6.78e+09*(exp(-(time/86400.)/tau_co)-exp(-(time/86400.)/tau_ni))

                 sdot = I_dep_av * eps_ni

!!$                 sdot = max(sdot,1.E-30)

                 if(sdot < 0.)then

                    print*,'NEGATIVE SDOT = ',sdot, blockID,i,ht_meshMe
                    call Driver_abortFLash('Negative radioactive heating')

                 endif

                 if (ht_iprimeVar > 0) then
                    solnData(ht_iprimeVar,i,j,k) = I_dep_av
                 end if

                 if (ht_depoVar > 0) then
                    !
                    ! store the phenomenological heating rate -- it may be
                    ! useful to be able to refine on this variable.
                    ! The Burn unit uses ENUC_VAR in a similar way.
                    !
                    solnData(ht_depoVar,i,j,k) = sdot
                 end if

#ifdef EDEP_VAR
                 solnData(EDEP_VAR,i,j,k) = sdot * dt
#endif
                 if (ht_heatAccumVar > 0) &
                      solnData(ht_heatAccumVar,i,j,k) = solnData(ht_heatAccumVar,i,j,k) + sdot * dt

                 if (ht_applyHeating) then
                    !
                    ! change in internal energy due to phenomenological heating
                    ek = 0.5e0*(solnData(VELX_VAR,i,j,k)**2 +                   &
                         &                    solnData(VELY_VAR,i,j,k)**2 +                   &
                         &                    solnData(VELZ_VAR,i,j,k)**2)
                    !
                    ei = solnData(ENER_VAR,i,j,k) - ek
                    ei = ei + dt*sdot
                    !
                    ! update the global thermodynamic quantities due to the phen. heating
                    solnData(ENER_VAR,i,j,k) = ei + ek
#ifdef EINT_VAR
                    solnData(EINT_VAR,i,j,k) = ei
#endif

#ifdef EELE_VAR
                    solnData(EELE_VAR,i,j,k) = solnData(EELE_VAR,i,j,k) + sdot * dt
#endif

                 endif
              enddo
           enddo
        enddo
        !

        if (ht_applyHeating) then
#ifdef EELE_VAR
           call Eos_wrapped(MODE_DENS_EI_GATHER,blkLimits,blockID)
#else
           call Eos_wrapped(MODE_DENS_EI,blkLimits,blockID)
#endif
        endif

        call Grid_releaseBlkPtr(blockID,solndata)
        deallocate(xCenter)
        if(NDIM>1)deallocate(yCenter)
        if(NDIM>2)deallocate(zCenter)
     enddo

     deallocate(dens_global)
     deallocate(ni56_global)
     deallocate(rr_global)
     deallocate(kappa_gamma)

  else                          ! use the rate previously stored in the depo variable

     do lb = 1, blockCount
        blockID=blockList(lb)
        call Grid_getBlkPtr(blockID,solnData)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

                 if (ht_iprimeVar > 0) then
                    I_dep_av = solnData(ht_iprimeVar,i,j,k)
                    sdot = I_dep_av * eps_ni
                    if (ht_depoVar > 0) solnData(ht_depoVar,i,j,k) = sdot
                 else
                    if (ht_depoVar > 0) sdot = solnData(ht_depoVar,i,j,k)
                 end if

#ifdef EDEP_VAR
                 solnData(EDEP_VAR,i,j,k) = sdot * dt
#endif
                 if (ht_heatAccumVar > 0) &
                      solnData(ht_heatAccumVar,i,j,k) = solnData(ht_heatAccumVar,i,j,k) + sdot * dt
                 if (ht_applyHeating) then
                    ! change in internal energy due to phenomenological heating
                    ek = 0.5e0*(solnData(VELX_VAR,i,j,k)**2 +                   &
                         &                    solnData(VELY_VAR,i,j,k)**2 +                   &
                         &                    solnData(VELZ_VAR,i,j,k)**2)
                    !
                    ei = solnData(ENER_VAR,i,j,k) - ek
                    ei = ei + dt*sdot
                    !
                    ! update the global thermodynamic quantities due to the phen. heating
                    solnData(ENER_VAR,i,j,k) = ei + ek
#ifdef EINT_VAR
                    solnData(EINT_VAR,i,j,k) = ei
#endif

#ifdef EELE_VAR
                    solnData(EELE_VAR,i,j,k) = solnData(EELE_VAR,i,j,k) + sdot * dt   ! CHANGED FROM EELE
#endif
                    !
                    ! store the phenomenological heating rate -- we store it along with the
                    ! solution variables since it is useful to be able to refine on enuc.
                    ! This is the only storage that can currently be refined on.
                    !               solnData(ENUC_VAR,i,j,k) = sdot
                    !
                 endif
              enddo
           enddo
        enddo
        call Grid_releaseBlkPtr(blockID,solndata)
        if (ht_applyHeating) then
#ifdef EELE_VAR  !!! CHANGED FROM EELE!
           call Eos_wrapped(MODE_DENS_EI_GATHER,blkLimits,blockID)
#else
           call Eos_wrapped(MODE_DENS_EI,blkLimits,blockID)
#endif
        endif
     end do

  end if
  itsanewday = .FALSE.

  return
end subroutine Heat


