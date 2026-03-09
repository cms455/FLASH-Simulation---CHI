subroutine Simulation_initBlock(blockId)

  use Simulation_data
!  use Multispecies_interface,  ONLY : Multispecies_getProperty
  use Eos_data, ONLY : eos_singleSpeciesA, eos_singleSpeciesZ 
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, Grid_releaseBlkPtr,&
    Grid_getCellCoords, Grid_putPointData, Grid_getDomainBoundBox

  
  implicit none

#include "constants.h"
#include "Flash.h"
!#include "UHD.h"

  integer,intent(IN) ::  blockId

  ! declare all local variables.
  integer :: i, j, k, n
  integer :: blkLimits(2, MDIM)
  integer :: blkLimitsGC(2, MDIM)
  integer :: axis(MDIM)
  real, allocatable :: xcent(:), ycent(:), zcent(:)
  real :: mu_0, kb, mp, loc_pi
  real :: rho, tele, trad, tion, zbar, abar, beta, ne, p_th, p_mag
  real :: Bx, By, Bz, phaseB
  integer :: species
  real, pointer, dimension(:,:,:,:) :: facexData,faceyData,facezData
  real, dimension(2, MDIM) :: domainDimensions


  ! get the coordinate information for the current block from the database
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)
  allocate(xcent(blkLimitsGC(HIGH, IAXIS)))
  call Grid_getCellCoords(IAXIS, blockId, CENTER, .true., &
       xcent, blkLimitsGC(HIGH, IAXIS))
  allocate(ycent(blkLimitsGC(HIGH, JAXIS)))
  call Grid_getCellCoords(JAXIS, blockId, CENTER, .true., &
       ycent, blkLimitsGC(HIGH, JAXIS))
  allocate(zcent(blkLimitsGC(HIGH, KAXIS)))
  call Grid_getCellCoords(KAXIS, blockId, CENTER, .true., &
       zcent, blkLimitsGC(HIGH, KAXIS))

  ! Get the dimensions of the global domain
  call Grid_getDomainBoundBox(domainDimensions)

#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_getBlkPtr(blockID,facexData,FACEX)
     call Grid_getBlkPtr(blockID,faceyData,FACEY)
     call Grid_getBlkPtr(blockID,facezData,FACEZ)
     facexData(:,:,:,:)=0.0
     faceyData(:,:,:,:)=0.0
     facezData(:,:,:,:)=0.0
  endif
#endif

           ! print*, "IAXIS,JAXIS,KAXIS", IAXIS,JAXIS,KAXIS
           ! print*, "Bounds X:", domainDimensions(1,IAXIS),domainDimensions(2,IAXIS)
           ! print*, "Bounds Y:", domainDimensions(1,JAXIS),domainDimensions(2,JAXIS)
           ! print*, "Bounds Z:", domainDimensions(1,KAXIS),domainDimensions(2,KAXIS)

  !------------------------------------------------------------------------------
  mu_0 = 12.566370614e-7
  kb = 1.38e-23
  mp = 1.672649e-27*1.0e3
  loc_pi = PI

  ne = sim_neAmbient*1.0e6
  beta = sim_betaAmbient

  p_mag = 1.0e-8*(sim_BxAmbient*sim_BxAmbient)/(2.0*mu_0)
  p_th = sim_betaAmbient*p_mag

  abar = eos_singleSpeciesA
  zbar = eos_singleSpeciesZ

  tion = zbar*p_th/((1.0+zbar)*ne*kb)
  tele = tion

!  call Multispecies_getProperty (CHAM_SPEC, A, abar)
!  call Multispecies_getProperty (CHAM_SPEC, Z, zbar)

  rho = sim_neAmbient*(abar*mp)/zbar

  ! for magnetic pertubation
  phaseB = 2.0*loc_pi*sim_modeNumb/domainDimensions(2,IAXIS)
  !------------------------------------------------------------------------------

  ! Loop over cells and set the initial state
  do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

           call Grid_putPointData(blockId, CENTER, DENS_VAR, EXTERIOR, axis, rho)           
           call Grid_putPointData(blockId, CENTER, TEMP_VAR, EXTERIOR, axis, tele)
           call Grid_putPointData(blockId, CENTER, TION_VAR, EXTERIOR, axis, tion)
           call Grid_putPointData(blockId, CENTER, TELE_VAR, EXTERIOR, axis, tele)

           Bx = sim_BxAmbient/sqrt(4.0*loc_pi)
           By = sim_dBPert*sin(phaseB*xcent(i))/sqrt(4.0*loc_pi)
           Bz = sim_dBPert*cos(phaseB*xcent(i))/sqrt(4.0*loc_pi)

           ! Cell-centered field
           call Grid_putPointData(blockId, CENTER, MAGX_VAR, EXTERIOR, axis, Bx) 
           call Grid_putPointData(blockId, CENTER, MAGY_VAR, EXTERIOR, axis, By) 
           call Grid_putPointData(blockId, CENTER, MAGZ_VAR, EXTERIOR, axis, Bz) 

           ! Cell face-centered field eeded for StaggeredMesh scheme
#if NFACE_VARS > 0
           if (sim_killdivb) then
              facexData(MAG_FACE_VAR,i,j,k)= Bx
              faceyData(MAG_FACE_VAR,i,j,k)= By
              facezData(MAG_FACE_VAR,i,j,k)= Bz
           endif
#endif

        enddo
     enddo
  enddo


#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_releaseBlkPtr(blockID,facexData,FACEX)
     call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
     call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
  endif
#endif

  deallocate(xcent)
  deallocate(ycent)
  deallocate(zcent)

   return
end subroutine Simulation_initBlock