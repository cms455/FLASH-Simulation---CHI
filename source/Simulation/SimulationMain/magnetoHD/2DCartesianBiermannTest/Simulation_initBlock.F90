subroutine Simulation_initBlock(blockId)

  use Simulation_data
!  use Multispecies_interface,  ONLY : Multispecies_getProperty
  use Eos_data, ONLY : eos_singleSpeciesA, eos_singleSpeciesZ 
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, Grid_releaseBlkPtr,&
    Grid_getCellCoords, Grid_putPointData, Grid_getDomainBoundBox
  use Eos_interface,   ONLY : Eos, Eos_wrapped
  
  implicit none

#include "constants.h"
#include "Flash.h"
#include "Eos.h"
!#include "UHD.h"

  integer,intent(IN) ::  blockId

  ! declare all local variables.
  integer :: i, j, k, n
  integer :: blkLimits(2, MDIM)
  integer :: blkLimitsGC(2, MDIM)
  integer :: axis(MDIM)
  real, allocatable :: xcent(:), ycent(:), zcent(:)
  real :: mu_0, kb, mp, loc_pi
  real :: rho0, rho, tele, trad, tion, zbar, abar, beta, ne, p_th, p_mag, Te0, Teb
  real :: Bx, By, Bz, phaseB, loc_vx, loc_vy, loc_vz, loc_var, C0_loc, sigma, x0_loc
  integer :: species
  real, pointer, dimension(:,:,:,:) :: facexData,faceyData,facezData
  real, dimension(2, MDIM) :: domainDimensions
  logical,dimension(EOS_VARS+1:EOS_NUM)::eosMask=.false.
  real, dimension(EOS_NUM)  ::  eosData
  real, dimension(NSPECIES) :: eosMf
  integer :: eosMode = MODE_DENS_TEMP_GATHER !! TOFIX: can be retrieved in a cleaner manner ?
  integer :: vecLen = 1 !! TOFIX : why ?
  real, pointer :: blkPtr(:,:,:,:)

  ! EOS stuff
  eosMask(EOS_EINTION) = .TRUE.
  eosMask(EOS_EINTELE) = .TRUE.
  eosMask(EOS_EINTRAD) = .TRUE.
  eosMask(EOS_PRESION) = .TRUE.
  eosMask(EOS_PRESELE) = .TRUE.
  eosMask(EOS_PRESRAD) = .TRUE.
#ifdef EOS_ENTRELE
  eosMask(EOS_ENTRELE) = .TRUE.
#endif
#ifdef EOS_ENTRRAD
  eosMask(EOS_ENTRRAD) = .TRUE.
#endif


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

   call Grid_getBlkPtr(blockId, blkPtr)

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

  !------------------------------------------------------------------------------
  mu_0 = 12.566370614e-7
  kb = 1.38e-23
  mp = 1.672649e-27*1.0e3
  loc_pi = PI

  abar = eos_singleSpeciesA
  zbar = eos_singleSpeciesZ

!  call Multispecies_getProperty (CHAM_SPEC, A, abar)
!  call Multispecies_getProperty (CHAM_SPEC, Z, zbar)

  rho0 = 1.0e-4
  Te0 = 2.0e6
  Teb = 300.0

  C0_loc = log(1.0/rho0)/domainDimensions(2,JAXIS)

  x0_loc = 0.1
  sigma = x0_loc**2.0/LOG(Te0/Teb)

  !------------------------------------------------------------------------------

  ! Loop over cells and set the initial state
  do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

           rho = rho0 !*EXP(C0_loc*ycent(j))
           tele = Te0*EXP(-(xcent(i)-x0_loc)**2.0/sigma)
           tion = tele

           call Grid_putPointData(blockId, CENTER, DENS_VAR, EXTERIOR, axis, rho)           
           call Grid_putPointData(blockId, CENTER, TEMP_VAR, EXTERIOR, axis, tele)
           call Grid_putPointData(blockId, CENTER, TION_VAR, EXTERIOR, axis, tion)
           call Grid_putPointData(blockId, CENTER, TELE_VAR, EXTERIOR, axis, tele)
           call Grid_putPointData(blockId, CENTER, TRAD_VAR, EXTERIOR, axis, 0.0)

           loc_vx = 0.0
           loc_vy = 0.0
           loc_vz = 0.0

           call Grid_putPointData(blockId, CENTER, VELX_VAR, EXTERIOR, axis, loc_vx)           
           call Grid_putPointData(blockId, CENTER, VELY_VAR, EXTERIOR, axis, loc_vy)
           call Grid_putPointData(blockId, CENTER, VELZ_VAR, EXTERIOR, axis, loc_vz)

           Bx = 0.0
           By = 0.0
           Bz = 0.0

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

  !!!! EOS 
  call Eos_wrapped(eosMode,blkLimits,blockId)

#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_releaseBlkPtr(blockID,facexData,FACEX)
     call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
     call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
  endif
#endif

  call Grid_releaseBlkPtr(blockID,blkPtr)
  deallocate(xcent)
  deallocate(ycent)
  deallocate(zcent)

   return
end subroutine Simulation_initBlock