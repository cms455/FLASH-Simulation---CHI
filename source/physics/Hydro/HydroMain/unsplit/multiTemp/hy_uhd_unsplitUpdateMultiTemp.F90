!!****if* source/physics/Hidro/HydroMain/unsplit/multiTemp/hy_uhd_unsplitUpdateMultiTemp
!!
!! NAME
!!
!!  hy_uhd_unsplitUpdateMultiTemp
!!
!! SYNOPSIS
!!
!!  hy_uhd_unsplitUpdateMultiTemp( integer(IN) :: blockID,
!!                                 integer(IN) :: rangeSwitch,
!!                                 integer(IN) :: blkLimits(2,MDIM),
!!                                 integer(IN) :: dataSize(3),
!!                                 real(IN)    :: dt,
!!                                 real(IN)    :: del(MDM),
!!                                 real(IN)    :: xflux(:,:,:,:),
!!                                 real(IN)    :: yflux(:,:,:,:),
!!                                 real(IN)    :: zflux(:,:,:,:),
!!                                 real(IN)    :: gravX(3,:,:,:),
!!                                 real(IN)    :: gravY(3,:,:,:),
!!                                 real(IN)    :: gravZ(3,:,:,:))
!!
!! ARGUMENTS
!!
!!   blockID      - current block ID
!!   dt           - timestep
!!   del          - deltas in {x,y,z} directions
!!   dataSize     - size of the current block
!!   blkLimits    - an array that holds the lower and upper indices of the section
!!                  of block without the guard cells
!!   xflux,yflux,zflux - cell face centered fluxes at each {=x,y,z} direction
!!   gravX,gravY,gravZ - gravity components in x,y,z directions
!!
!! DESCRIPTION
!!
!!   This routine updates the cell-centered conservative variables and intermediate
!!   internal energy to the next time step using an directionally unsplit scheme.
!!
!! SIDE EFFECTS
!!
!!   This routine updates the following cell-centered conservative variables:
!!     EION_VAR
!!     EELE_VAR
!!     ERAD_VAR
!!
!!***

!!REORDER(4): U, scrch_Ptr, [xyz]flux

Subroutine hy_uhd_unsplitUpdateMultiTemp &
     (blockID,rangeSwitch,blkLimits,datasize,dt,del,xflux,yflux,zflux, scrch_Ptr)

  use Hydro_data,           ONLY : hy_geometry
  use Hydro_data,           ONLY : hy_3TMode, hy_useViscosity

  use Hydro_interface,      ONLY : Hydro_recalibrateEints

  use Driver_interface,     ONLY : Driver_abortFlash

  use hy_uhd_MultiTempData, ONLY : hy_3Ttry_B, &
                                   hy_3Ttry_E, &
                                   hy_3Ttry_F, &
                                   hy_3Ttry_G, &
                                   hy_3Ttry_I, &
                                   hy_3Ttry_D, &
                                   hy_3Ttry_B_rad, &
                                   hy_3T_rageLikeMaxIterations

  use Grid_interface,       ONLY : Grid_getBlkPtr, &
                                   Grid_releaseBlkPtr, &
                                   Grid_getBlkData, &
                                   Grid_getCellCoords, &
                                   Grid_getBlkIndexLimits

  use Logfile_interface,    ONLY : Logfile_stampMessage

  use hy_uhd_interface,     ONLY : hy_uhd_ragelike

#include "constants.h"
#include "Flash.h"
#include "Eos.h"
#include "UHD.h"
  use hy_uhd_interface,       ONLY : &
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
                                    hy_uhd_addOhmicHeating, &
#endif
                                    hy_uhd_addViscousHeating 
  use Viscosity_interface,           ONLY : Viscosity

#ifdef FLASH_USM_MHD
 use Hydro_data,           ONLY : hy_hallVelocity, hy_useMagneticResistivity, &
                                  hy_useBiermann3T, hy_eswitch,hy_useAuxEintEqn
#ifdef FLASH_UHD_3T
  use hy_uhd_interface,ONLY : hy_uhd_getCurrents
#endif
#endif

 implicit none


  !! ---- Arguments ---------------------------------
  integer,intent(IN) :: blockID, rangeSwitch
  integer,intent(IN) :: blkLimits  (LOW:HIGH,MDIM)
  integer,intent(IN) :: datasize(MDIM)
  real, intent(IN) :: dt
  real, intent(IN) :: del(MDIM)
#ifdef FIXEDBLOCKSIZE
  real, intent(in) :: xflux(NFLUXES,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
  real, intent(in) :: yflux(NFLUXES,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
  real, intent(in) :: zflux(NFLUXES,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
#else
  real, intent(in) :: xflux(NFLUXES,datasize(IAXIS),datasize(JAXIS),datasize(KAXIS))
  real, intent(in) :: yflux(NFLUXES,datasize(IAXIS),datasize(JAXIS),datasize(KAXIS))
  real, intent(in) :: zflux(NFLUXES,datasize(IAXIS),datasize(JAXIS),datasize(KAXIS))
#endif
  !!---------------------------------------------------

  real :: aux1,PeP, PiP, PrP, velx_left, velx_right, &
          dutot, &
          duele_adv,&
          duion_adv,&
          durad_adv,&
          duele, &
          duion, &
          durad, &
          uion_adv, &
          uele_adv, &
          urad_adv, &
          eion_old, uion_old, uion_new, uion_ragelike, &
          eele_old, uele_old, uele_new, uele_ragelike, &
          erad_old, urad_old, urad_new, urad_ragelike, &
          dens_old, dens_new, densNewInv,&
          utot_old, utot_new, dutot_adv, &
          work_ele, work_rad, workComb, divv, Qohm, Qvisc, ekin, &
          emag, eint, peDivJ

  real :: viscDynamic, viscKinematicUnused
  integer :: blklmts(LOW:HIGH,MDIM)
  integer :: blklmtsgc(LOW:HIGH,MDIM)

  integer :: i,j,k,iskip,kx,ky,kz
  integer :: imin,imax,jmin,jmax,kmin,kmax
  real    :: dx, dy, dz
  real, pointer, dimension(:,:,:,:) :: U
  real, pointer, dimension(:,:,:,:) :: scrch_Ptr ! this holds old density (VAR1) and old internal energy (VAR2)
  real, dimension(dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)) :: faceAreas, cellVolumes
  real, dimension(3, dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)) :: Jp, Jm
  real, allocatable, dimension(:,:,:,:) :: Jp_HallVel, Jm_HallVel !! For Bierman3T-related implementation (Drift velocities j/ene)
  real, allocatable :: xcent(:), ycent(:), zcent(:)
  character(len=MAX_STRING_LENGTH) errmsg

  real :: lf, rf, lfj, rfj
  integer :: isize, jsize, ksize

  real    :: pele, pcombNph
  real    :: pion, pion_adv
  real    :: prad, prad_adv

  real, dimension(3) :: energy3T, delAdv, duAdv
  real :: duWork, delPdV
  logical :: negativeAdvEnergy
  integer :: iteration, comp
  real :: dEkin, dEtot



  pcombNph = -1.0
  pion_adv = -1.0
  prad_adv = -1.0
  pele     = -1.0
  prad     = -1.0
  work_ele = -1.0
  work_rad = -1.0
  workComb = -1.0

  iSize = blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS)+1
  jSize = blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS)+1
  kSize = blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS)+1

  Jp = 0.0
  Jm = 0.0

  faceAreas = 0.
  call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
       (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
       faceAreas(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                 blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                 blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
       (/isize+1, jsize, ksize/) )

  cellVolumes = 0.
  call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR, &
       (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
       cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
                   blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
                   blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
       (/isize, jsize, ksize/) )


  !! Set ranges for update
  imin  = blkLimits(LOW, IAXIS)
  imax  = blkLimits(HIGH,IAXIS)
  jmin  = 1
  jmax  = 1
  kmin  = 1
  kmax  = 1

  dx = del(DIR_X)
  dy = 1.
  dz = 1.
  if (NDIM >= 2) then
     jmin  = blkLimits(LOW, JAXIS)
     jmax  = blkLimits(HIGH,JAXIS)
     dy = del(DIR_Y)
     if (NDIM == 3) then
        kmin  = blkLimits(LOW, KAXIS)
        kmax  = blkLimits(HIGH,KAXIS)
        dz = del(DIR_Z)
     endif
  endif

  !! Set regions to update depending on update mode
  iskip = 1
  if (rangeSwitch==UPDATE_INTERIOR) then
     imin  = imin+1
     imax  = imax-1
     !iskip = 1
     if (NDIM >= 2) then
        jmin  = jmin+1
        jmax  = jmax-1
        if (NDIM == 3) then
           kmin  = kmin+1
           kmax  = kmax-1
        endif
     endif
  endif

  call Grid_getBlkIndexLimits(blockId,blklmts,blklmtsgc)

  allocate(xcent(blklmts(LOW, IAXIS) : blklmts(HIGH, IAXIS)))
  allocate(ycent(blklmts(LOW, JAXIS) : blklmts(HIGH, JAXIS)))
  allocate(zcent(blklmts(LOW, KAXIS) : blklmts(HIGH, KAXIS)))

  call Grid_getCellCoords(IAXIS, blockId, CENTER, .FALSE., xcent, size(xcent))
  call Grid_getCellCoords(JAXIS, blockId, CENTER, .FALSE., ycent, size(ycent))
  call Grid_getCellCoords(KAXIS, blockId, CENTER, .FALSE., zcent, size(zcent))


  ! Get block pointers
  call Grid_getBlkPtr(blockID,U,CENTER)

#ifdef FLASH_USM_MHD
#ifdef FLASH_UHD_3T
  if (hy_hallVelocity) then
  ! Get currents
    call hy_uhd_getCurrents(blockID, rangeSwitch, blkLimits,datasize, del, Jp, Jm, 1, &
                            scrch_Ptr)
  endif

  if (hy_useBiermann3T) then
    allocate(Jp_HallVel(3,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
    allocate(Jm_HallVel(3,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
    ! allocate(HallVel_x(dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
    ! allocate(HallVel_y(dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))
    ! allocate(HallVel_z(dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS)))

    Jp_HallVel = 0.0
    Jm_HallVel = 0.0
  ! Get HallVelocity
    call hy_uhd_getCurrents(blockID, rangeSwitch, blkLimits,datasize, del, Jp_HallVel, Jm_HallVel, 5, &
                            scrch_Ptr)

  endif

#endif
#endif

  ! define dimension dependent switches
  kx=0
  ky=0
  kz=0

  if (NDIM > 1) then
     ky=1
     if (NDIM > 2) then
        kz=1
     endif
  endif

  iskip = 1
  if (NDIM == 1 .and. rangeSwitch .eq. UPDATE_BOUND) iskip = imax-imin

  do k=kmin-kx*kz,kmax+kx*kz
     do j=jmin-kx*ky,jmax+kx*ky
        if (NDIM >= 2) then
           iskip = 1
           if (rangeSwitch == UPDATE_BOUND .and. j > jmin .and. j < jmax) then
              iskip = imax-imin
              if (NDIM == 3) then
                 iskip = 1
                 if (k > kmin .and. k < kmax) then
                    iskip = imax-imin
                 endif
              endif
           endif
        endif

        do i=imin-kx,imax+kx,iskip
           ! Loop over cells in block...

#ifdef BDRY_VAR
           if(U(BDRY_VAR,i,j,k) > 0.0) cycle
#endif

           ! Compute lf/rf -> these are geometric factors which will
           ! be 1 in Cartesian coordinates, but are needed in
           ! cylindrical coordinates...
           if(hy_geometry == CARTESIAN) then
              lf = 1.0
              rf = 1.0
           else if(hy_geometry == SPHERICAL) then
              lf = (xcent(i) - dx/2)**2 / xcent(i)**2
              rf = (xcent(i) + dx/2)**2 / xcent(i)**2
           else  !  CYLINDRICAL or POLAR
              lf = (xcent(i) - dx/2) / xcent(i)
              rf = (xcent(i) + dx/2) / xcent(i)
           end if


           ! **************************************************************
           ! *   Load variables into temporary variables for easier use   *
           ! **************************************************************
           dens_old = scrch_Ptr(HY_VAR1_SCRATCHCTR_VAR,i,j,k)
           dens_new = U(DENS_VAR,i,j,k)
           densNewInv = 1. / dens_new

           !!! Added for Biermann-related implementation
           ekin = 0.5*dot_product(U(VELX_VAR:VELZ_VAR,i,j,k),U(VELX_VAR:VELZ_VAR,i,j,k))
           emag = 0.0
           eint = U(ENER_VAR,i,j,k) - ekin
           peDivJ = 0.0

#ifdef FLASH_USM_MHD
#ifdef FLASH_UHD_3T
           emag = 0.5*dot_product(U(MAGX_VAR:MAGZ_VAR,i,j,k),U(MAGX_VAR:MAGZ_VAR,i,j,k))
           emag = emag/dens_new

           if (hy_useBiermann3T) then
                  peDivJ =   (dt/dx)*(rf*Jp_HallVel(1,i,  j,    k    )   - lf*Jm_HallVel(1,i,j,k)) &
                           + (dt/dy)*(   Jp_HallVel(2,i,    j,k    )   -    Jm_HallVel(2,i,j,k)) &
                           + (dt/dz)*(   Jp_HallVel(3,i,    j,    k)   -    Jm_HallVel(3,i,j,k))
                  peDivJ = U(PELE_VAR,i,j,k)*peDivJ  !!! pdV work on electrons associated to the drift velocity j/ene
          end if

           !! If total internal energy equation is solved separatly--- for Biermann-related implementation
           if (hy_useAuxEintEqn .and. eint <= hy_eswitch*(ekin+emag)) then
             U(EINT_VAR,i,j,k) = U(EINT_VAR,i,j,k) + peDivJ/dens_new
           endif

#endif
#endif


           utot_new = U(DENS_VAR,i,j,k)*U(EINT_VAR,i,j,k)
           if (utot_new < 0.) call Driver_abortFlash("[hy_uhd_unsplitUpdateMultiTemp] Negative total internal energy, CHECK LOG")
           utot_old = scrch_Ptr(HY_VAR1_SCRATCHCTR_VAR,i,j,k)*scrch_Ptr(HY_VAR2_SCRATCHCTR_VAR,i,j,k)

           eele_old = U(EELE_VAR,i,j,k)
           eion_old = U(EION_VAR,i,j,k)
           erad_old = U(ERAD_VAR,i,j,k)

           uele_old = eele_old * dens_old
           uion_old = eion_old * dens_old
           urad_old = erad_old * dens_old
!!$print*,i,j,k
!!$!print*,dens_old,dens_new,utot_new,utot_old,eele_old,eion_old,erad_old
!!$print*,scrch_Ptr(HY_VAR1_SCRATCHCTR_VAR,i,j,k),scrch_Ptr(HY_VAR2_SCRATCHCTR_VAR,i,j,k)
!!$if (i==5) stop
           ! ******************************************
           ! *   Compute advected internal energies   *
           ! ******************************************

           ! Compute change in cell internal energy over the timestep:
           dutot =  utot_new - utot_old

           ! Compute change in ion/electron/radiation internal
           ! energies due to advection:
           durad_adv = - (dt/dx)*(rf*xflux(HY_ERAD_FLUX,i+1,j,    k    ) - lf*xflux(HY_ERAD_FLUX,i,j,k)) &
                       - (dt/dy)*(   yflux(HY_ERAD_FLUX,i,  j+K2D,k    ) -    yflux(HY_ERAD_FLUX,i,j,k)) &
                       - (dt/dz)*(   zflux(HY_ERAD_FLUX,i,  j,    k+K3D) -    zflux(HY_ERAD_FLUX,i,j,k))

           duele_adv = - (dt/dx)*(rf*xflux(HY_EELE_FLUX,i+1,j,    k    ) - lf*xflux(HY_EELE_FLUX,i,j,k)) &
                       - (dt/dy)*(   yflux(HY_EELE_FLUX,i,  j+K2D,k    ) -    yflux(HY_EELE_FLUX,i,j,k)) &
                       - (dt/dz)*(   zflux(HY_EELE_FLUX,i,  j,    k+K3D) -    zflux(HY_EELE_FLUX,i,j,k))

           duion_adv = - (dt/dx)*(rf*xflux(HY_EION_FLUX,i+1,j,    k    ) - lf*xflux(HY_EION_FLUX,i,j,k)) &
                       - (dt/dy)*(   yflux(HY_EION_FLUX,i,  j+K2D,k    ) -    yflux(HY_EION_FLUX,i,j,k)) &
                       - (dt/dz)*(   zflux(HY_EION_FLUX,i,  j,    k+K3D) -    zflux(HY_EION_FLUX,i,j,k))

#ifdef FLASH_USM_MHD
#ifdef FLASH_UHD_3T
           if (hy_hallVelocity) then
             duele_adv = - (dt/dx)*(rf*(xflux(HY_EELE_FLUX,i+1,j,    k    ) - Jp(1,i,j,    k    )) &
                         -          lf*(xflux(HY_EELE_FLUX,i  ,j,    k    ) - Jm(1,i,j,    k    ))) &
                         - (dt/dy)*(    yflux(HY_EELE_FLUX,i,  j+K2D,k    ) - Jp(2,i,j+K2D,k    ) &
                         -              yflux(HY_EELE_FLUX,i,  j    ,k    ) - Jm(2,i,j    ,k    )) &
                         - (dt/dz)*(    zflux(HY_EELE_FLUX,i,  j,    k+K3D) - Jp(3,i,j,    k+K3D) &
                         -              zflux(HY_EELE_FLUX,i,  j,    k    ) - Jm(3,i,j,    k    ))

             durad_adv = - (dt/dx)*(rf*xflux(HY_ERAD_FLUX,i+1,j,    k    ) - lf*xflux(HY_ERAD_FLUX,i,j,k)) &
                         - (dt/dy)*(   yflux(HY_ERAD_FLUX,i,  j+K2D,k    ) -    yflux(HY_ERAD_FLUX,i,j,k)) &
                         - (dt/dz)*(   zflux(HY_ERAD_FLUX,i,  j,    k+K3D) -    zflux(HY_ERAD_FLUX,i,j,k))

             duion_adv = - (dt/dx)*(rf*xflux(HY_EION_FLUX,i+1,j,    k    ) - lf*xflux(HY_EION_FLUX,i,j,k)) &
                         - (dt/dy)*(   yflux(HY_EION_FLUX,i,  j+K2D,k    ) -    yflux(HY_EION_FLUX,i,j,k)) &
                         - (dt/dz)*(   zflux(HY_EION_FLUX,i,  j,    k+K3D) -    zflux(HY_EION_FLUX,i,j,k))
           endif
#endif
#endif
           ! Compute the total advected interal energy. There are two ways to do this:
           !   1) Directly from HY_EINT_FLUX
           !   2) As the sum of the electron, ion, radiation internal energies.
           !
           ! In a perfect world, these would be the same. However -
           ! they are not. Since we are scaling the component
           ! energies, I think it is more appropriate to go with
           ! option (2)
           !
           ! This is how you would use HY_EINT_FLUX directly if you want...
           ! dutot_adv = - (dt/dx)*(rf*xflux(HY_EINT_FLUX,i+1,j,    k    ) - lf*xflux(HY_EINT_FLUX,i,j,k)) &
           !             - (dt/dy)*(   yflux(HY_EINT_FLUX,i,  j+K2D,k    ) -    yflux(HY_EINT_FLUX,i,j,k)) &
           !             - (dt/dz)*(   zflux(HY_EINT_FLUX,i,  j,    k+K3D) -    zflux(HY_EINT_FLUX,i,j,k))

           dutot_adv = durad_adv + duion_adv + duele_adv

           ! Compute advected ion/electron/radiation internal energies:
           uele_adv =  uele_old + duele_adv
           uion_adv =  uion_old + duion_adv
           urad_adv =  urad_old + durad_adv

           duion = duion_adv
           duele = duele_adv
           durad = durad_adv

           uele_new = uele_old + duele ! initially, same as uele_adv.
           uion_new = uion_old + duion
           urad_new = urad_old + durad

           if (.not. hy_3Ttry_I) then
           ! Check for negative advected internal energies:
            if( uele_adv <= 0.0 .or. uion_adv <= 0.0 .or. urad_adv < 0.0 ) then
               ! The call is here to produce potentially useful u(ele|ion|rad)_new info in the log.
               call internal_shiftEints(duion, &
                       duele, &
                       durad, &
                       U(EION_VAR,i,j,k),U(EELE_VAR,i,j,k), &
                       U(ERAD_VAR,i,j,k), &
                       dens_old, U(DENS_VAR,i,j,k), i,j,k)
               uele_new = uele_old + duele
               uion_new = uion_old + duion
               urad_new = urad_old + durad

               call adv_err_chk(.FALSE.) ! This call will abort the simulation.
            end if
           endif
           !! Subtract Qohm from Eint and add it after ragelike to eele
           Qohm = 0.0
           Qvisc = 0.0
#ifdef FLASH_USM_MHD
           if (hy_useMagneticResistivity) then
             Qohm = scrch_Ptr(HY_XN07_SCRATCHCTR_VAR,i,j,k)
           endif
           if (hy_useViscosity) then
            Qvisc = scrch_Ptr(HY_XN06_SCRATCHCTR_VAR,i,j,k)
           endif
#else
           if (hy_useViscosity) then
            Qvisc = scrch_Ptr(HY_XN01_SCRATCHCTR_VAR,i,j,k)
           endif
#endif
#ifdef FLASH_HEATING3T
           ! We infer the individual heating terms from the change in kinetic energy and the ideal fluxes
           ! unsplitUpdate has the term:
           ! 0.5*( mom^2 + 2*mom.dMom_ideal + dMom_ideal^2 )^n = dens^n+1*( E^n + dE_ideal  )
           ! dE_nonIdeal = E^n+1 - (E^n + dE_ideal)
           ! Qvisc = dEtot-dE_nonIdeal
           if (hy_useViscosity) then
               dEkin = dens_new*ekin - 1./dens_new*Qvisc
               dEtot = - (dt/dx)*(rf*xflux(HY_VNRG_FLUX,i+1,j,    k    ) - lf*xflux(HY_VNRG_FLUX,i,j,k)) &
                       - (dt/dy)*(   yflux(HY_VNRG_FLUX,i,  j+K2D,k    ) -    yflux(HY_VNRG_FLUX,i,j,k)) &
                       - (dt/dz)*(   zflux(HY_VNRG_FLUX,i,  j,    k+K3D) -    zflux(HY_VNRG_FLUX,i,j,k))
               Qvisc = dEtot - dEkin
           endif
#endif
           if (.not. hy_3Ttry_I) then
            if (hy_3TMode == HY3T_RAGELIKE) then
               ! Modify uele_new,uion_new,urad_new by distributing dutot-(dutot_adv+Qohm+peDivJ) over components:
               call hy_uhd_ragelike(dutot-dutot_adv-Qohm-peDivJ-Qvisc, U(:,i,j,k), dens_old, &
                    duele   , duion   , durad   , &
                    xcent(i), ycent(j), zcent(k), &
                    uele_new, uion_new, urad_new, &
                    stepFactor=0.25*real(hy_3Ttry_G))
            end if
           else
            duWork = dutot-dutot_adv-Qohm-peDivJ-Qvisc
            duAdv = (/duele_adv, duion_adv, durad_adv/)
            energy3T = (/uele_old, uion_old, urad_old/)
            ! call updateEnergy3T(U(:,i,j,k), dens_old, energy3T  , &
            !     delAdv, delPdV, (/xcent(i), ycent(j), zcent(k)/), negativeAdvEnergy)

            iteration = 1
            do while (.true.)
               iteration = iteration + 1
               delAdv = duAdv
               delPdV = duWork

               if (iteration > hy_3T_rageLikeMaxIterations) then
                  call updateEnergy3T(U(:,i,j,k), dens_old, energy3T  , &
                      delAdv, delPdV, (/xcent(i), ycent(j), zcent(k)/), negativeAdvEnergy&
                      ,forceUpdate=.true.)
                  exit
               endif

               call updateEnergy3T(U(:,i,j,k), dens_old, energy3T  , &
                   delAdv, delPdV, (/xcent(i), ycent(j), zcent(k)/), negativeAdvEnergy)

               if (.not. negativeAdvEnergy) exit


               delAdv = delAdv
               delPdV = delPdV
               call updateEnergy3T(U(:,i,j,k), dens_old, energy3T  , &
                   delAdv, delPdV, (/xcent(i), ycent(j), zcent(k)/), negativeAdvEnergy&
                   , iter=.true.)
               duAdv  = duAdv  - delAdv
               duWork = duWork - delPdV
              enddo
              if (iteration == hy_3T_rageLikeMaxIterations .and. negativeAdvEnergy) then
               call Logfile_stampMessage("[hy_uhd_unsplitUpdateMultiTemp] ERROR DETECTED", .true.)
               call Logfile_stampMessage("Max iterations reached in unsplitUpdateMultiTemp&
                                          , zero or negative internal energy advection", .true.)
              endif
              uele_new = energy3T(1)
              uion_new = energy3T(2)
              urad_new = energy3T(3)
            endif


           !! Update Uele with Qohm (it is actually dens*Qohm*dt at t = n) and peDivJ
           uele_new = uele_new + Qohm + peDivJ
           uion_new = uion_new + Qvisc

           U(EELE_VAR,i,j,k) = uele_new / dens_new
           U(EION_VAR,i,j,k) = uion_new / dens_new
           U(ERAD_VAR,i,j,k) = urad_new / dens_new

           ! The values of eion, eele, or erad may be negative or zero
           ! at this point for unknown reasons. Check for this:
           if( U(EELE_VAR, i,j,k) <= 0.0 .or. &
               U(EION_VAR, i,j,k) <= 0.0 .or. &
               U(ERAD_VAR, i,j,k) <  0.0) then

              call Logfile_stampMessage("[hy_uhd_unsplitUpdateMultiTemp] ERROR DETECTED", .true.)
              call Logfile_stampMessage("  Zero or negative new specific internal energy detected", .true.)

              write(errmsg, "(a,1pe20.13)") "  DENS_OLD = ", dens_old
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  DENS_NEW = ", dens_new
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  DUTOT_ADV = ", dutot_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  DUTOT_NEW = ", dutot
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  UTOT_OLD = ", utot_old
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  UTOT_NEW = ", utot_new
              call Logfile_stampMessage(trim(errmsg), .true.)

              call Logfile_stampMessage("  OLD INTERNAL ENERGY DENSITIES:")
              write(errmsg, "(a,1pe20.13)") "    UELE_OLD = ", uele_old
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    UION_OLD = ", uion_old
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    URAD_OLD = ", urad_old
              call Logfile_stampMessage(trim(errmsg), .true.)

              call Logfile_stampMessage("  NEW INTERNAL ENERGY DENSITIES:")
              write(errmsg, "(a,1pe20.13)") "    UELE_NEW = ", U(EELE_VAR,i,j,k) * U(DENS_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    UION_NEW = ", U(EION_VAR,i,j,k) * U(DENS_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    URAD_NEW = ", U(ERAD_VAR,i,j,k) * U(DENS_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    duele     = ", duele
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    duion     = ", duion
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    durad     = ", durad
              call Logfile_stampMessage(trim(errmsg), .true.)

              call Logfile_stampMessage("  NEW SPECIFIC INTERNAL ENERGIES:")
              write(errmsg, "(a,1pe20.13)") "    EELE_VAR = ", U(EELE_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    EION_VAR = ", U(EION_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    ERAD_VAR = ", U(ERAD_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              call Logfile_stampMessage("  ADVECTED INTERNAL ENERGY DENSITIES:")
              write(errmsg, "(a,1pe20.13)") "    uele_adv  = ", uele_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    uion_adv  = ", uion_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    urad_adv  = ", urad_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    duele_adv = ", duele_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    duion_adv = ", duion_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    durad_adv = ", durad_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  PELE_VAR = ", U(PELE_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  PION_VAR = ", U(PION_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  PRAD_VAR = ", U(PRAD_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              call computeAddtlDiagTerms()
#if (0)
              write(errmsg, "(a,1pe20.13)") "  PELE_ADV = ", pele_adv
              call Logfile_stampMessage(trim(errmsg), .true.)
#endif

              write(errmsg, "(a,1pe20.13)") "  PION_ADV = ", pion_adv
              call Logfile_stampMessage(trim(errmsg), .true.)

#if (0)
              write(errmsg, "(a,1pe20.13)") "  PRAD_ADV = ", prad_adv
              call Logfile_stampMessage(trim(errmsg), .true.)
#endif

              write(errmsg, "(a,1pe20.13)") "  P^N+1/2  = ", pcombNph
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  TELE_VAR = ", U(TELE_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  TION_VAR = ", U(TION_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  TRAD_VAR = ", U(TRAD_VAR,i,j,k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  CELL X = ", xcent(i)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  CELL Y = ", ycent(j)
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "  CELL Z = ", zcent(k)
              call Logfile_stampMessage(trim(errmsg), .true.)

              call Logfile_stampMessage("  You might be able to get things to keep running by trying", .true.)
              call Logfile_stampMessage("  more diffusive hydro options (reduce CFL, order, etc...)", .true.)

              if(uion_adv < 0.0) then
                 call Logfile_stampMessage("", .true.)
                 call Logfile_stampMessage("NEGATIVE ADVECTED ION ENERGY:", .true.)
                 call flux_error(HY_EION_FLUX)
              end if

              if(uele_adv < 0.0) then
                 call Logfile_stampMessage("", .true.)
                 call Logfile_stampMessage("NEGATIVE ADVECTED ELECTRON ENERGY:", .true.)
                 call flux_error(HY_EELE_FLUX)
              end if

              if(urad_adv < 0.0) then
                 call Logfile_stampMessage("", .true.)
                 call Logfile_stampMessage("NEGATIVE ADVECTED RADIATION ENERGY:", .true.)
                 call flux_error(HY_ERAD_FLUX)
              end if

              call Logfile_stampMessage("  WORK TERMS:")

              write(errmsg, "(a,1pe20.13)") "    divv = ", divv
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    pele = ", pele
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    prad = ", prad
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    work_ele = ", work_ele
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    work_rad = ", work_rad
              call Logfile_stampMessage(trim(errmsg), .true.)

              write(errmsg, "(a,1pe20.13)") "    workComb = ", workComb
              call Logfile_stampMessage(trim(errmsg), .true.)

              call Driver_abortFlash("[hy_uhd_unsplitUpdateMultiTemp] Negative 3T internal energy, CHECK LOG")

           end if

        end do
     end do
  end do

  ! Release block pointers
  call Grid_releaseBlkPtr(blockID,U,CENTER)

  ! Deallocate arrays:
  deallocate(xcent)
  deallocate(ycent)
  deallocate(zcent)

#ifdef FLASH_USM_MHD
  if (hy_useBiermann3T) then
    deallocate(Jp_HallVel, Jm_HallVel)
  end if
#endif

contains
  subroutine updateEnergy3T(solnVec, densOld, energies, du_adv, du_pdV, xyz&
                           , anyNegative, forceUpdate, iter)

   implicit none

   real, dimension(NUNK_VARS), intent(IN)    :: solnVec
   real, dimension(3   )     , intent(IN)    ::  du_adv
   real, dimension(3   )     , intent(INOUT) :: energies
   real, dimension(MDIM)     , intent(IN)    :: xyz
   real,                       intent(IN)    :: du_pdV, densOld
   logical,                    intent(OUT)   :: anyNegative
   logical, optional         , intent(IN)    :: forceUpdate, iter

   real, dimension(3) :: u_adv, delAdv
   integer :: T
   real :: delW, pdV, advFac
   logical :: advAfter

   advFac = 1.!0.25
   if (present(iter)) then
      advFac = 0.
   endif
   delAdv = du_adv*(1.0-advFac)
   pdV = du_pdV
   if (present (iter)) then
      ! when called with the iter argument we are having negative advected energies
      ! let's try doing ragelike first, using the time level n pressure ratios
      u_adv = energies
      call hy_uhd_ragelike(pdV, solnVec, densOld, &
           advFac*du_adv(1), advFac*du_adv(2), advFac*du_adv(3)         , &
              xyz(1),    xyz(2),    xyz(3)         , &
            u_adv(1),  u_adv(2),  u_adv(3)           )
      u_adv(:) = u_adv(:) + du_adv(:)
      anyNegative = any(u_adv < 0.)

      if (anyNegative) return

      energies = u_adv
      return
   endif
   u_adv(:) = energies(:) + du_adv(:)*advFac
   anyNegative = any(u_adv < 0.)
   if (present(forceUpdate)) then
      call hy_uhd_ragelike(du_pdV, solnVec, densOld, &
           du_adv(1), du_adv(2), du_adv(3)         , &
              xyz(1),    xyz(2),    xyz(3)         , &
            u_adv(1),  u_adv(2),  u_adv(3)         , &
            stepFactor=0.25*real(hy_3Ttry_G))

      energies = u_adv + delAdv
      return
   endif

   if (anyNegative) return

   call hy_uhd_ragelike(pdV, solnVec, densOld, &
        advFac*du_adv(1), advFac*du_adv(2), advFac*du_adv(3)         , &
           xyz(1),    xyz(2),    xyz(3)         , &
         u_adv(1),  u_adv(2),  u_adv(3)           )

   energies = u_adv + delAdv
   return
  end subroutine updateEnergy3T

  subroutine computeAddtlDiagTerms()
    real :: avgPcomb, avgPion

    if (uele_old+duele_adv   >  0.0 .AND. &
        uion_old+duion_adv .GE. 0.0 .AND. &
        urad_old+durad_adv .GE. 0.0) then
       avgPcomb = &
                  (xflux(HY_P_FLUX,i+1,j,    k    )+xflux(HY_P_FLUX,i,j,k))
       if (NDIM>1) then
          avgPcomb = avgPcomb  &
                + (yflux(HY_P_FLUX,i,  j+K2D,k    )-yflux(HY_P_FLUX,i,j,k))
          if (NDIM>2) then
             avgPcomb = avgPcomb  &
                  + (zflux(HY_P_FLUX,i,  j,    k+K3D)-zflux(HY_P_FLUX,i,j,k))
             avgPcomb = avgPcomb  / 6.0
          else
             avgPcomb = avgPcomb  * 0.25
          end if
       else
          avgPcomb = avgPcomb  * 0.5
       end if
       avgPion = -1.0            !diag only
    else
       avgPcomb = &
                  (xflux(HY_P_FLUX,i+1,j,    k    )+xflux(HY_P_FLUX,i,j,k))
       if (NDIM>1) then
          avgPcomb = avgPcomb  &
                + (yflux(HY_P_FLUX,i,  j+K2D,k    )-yflux(HY_P_FLUX,i,j,k))
          if (NDIM>2) then
             avgPcomb = avgPcomb  &
                  + (zflux(HY_P_FLUX,i,  j,    k+K3D)-zflux(HY_P_FLUX,i,j,k))
             avgPcomb = avgPcomb  / 6.0
          else
             avgPcomb = avgPcomb  * 0.25
          end if
       else
          avgPcomb = avgPcomb  * 0.5
       end if
       avgPion = 0.0            !DEV: review later

    end if

    pcombNph = avgPcomb
    pion_adv = avgPion

    divv = &
                  (1.0/dx)* &
                 (rf*xflux(HY_VOLU_FLUX,i+1,j,    k    )-lf*xflux(HY_VOLU_FLUX,i,j,k)) &
                + (1.0/dy)* &
                 (yflux(HY_VOLU_FLUX,i,  j+K2D,k    )-yflux(HY_VOLU_FLUX,i,j,k)) &
                + (1.0/dz)* &
                 (zflux(HY_VOLU_FLUX,i,  j,    k+K3D)-zflux(HY_VOLU_FLUX,i,j,k))

    work_ele = &
                  (1.0/dx)*(U(PELE_VAR,i,j,k)) &
                *(rf*xflux(HY_VOLU_FLUX,i+1,j,    k    )-lf*xflux(HY_VOLU_FLUX,i,j,k)) &
                + (1.0/dy)*(U(PELE_VAR,i,j,k)) &
                *(yflux(HY_VOLU_FLUX,i,  j+K2D,k    )-yflux(HY_VOLU_FLUX,i,j,k)) &
                + (1.0/dz)*(U(PELE_VAR,i,j,k)) &
                *(zflux(HY_VOLU_FLUX,i,  j,    k+K3D)-zflux(HY_VOLU_FLUX,i,j,k))
    work_ele = - dt * work_ele

    work_rad = &
                  (1.0/dx)*(U(PRAD_VAR,i,j,k)) &
                *(rf*xflux(HY_VOLU_FLUX,i+1,j,    k    )-lf*xflux(HY_VOLU_FLUX,i,j,k)) &
                + (1.0/dy)*(U(PRAD_VAR,i,j,k)) &
                *(yflux(HY_VOLU_FLUX,i,  j+K2D,k    )-yflux(HY_VOLU_FLUX,i,j,k)) &
                + (1.0/dz)*(U(PRAD_VAR,i,j,k)) &
                *(zflux(HY_VOLU_FLUX,i,  j,    k+K3D)-zflux(HY_VOLU_FLUX,i,j,k))
    work_rad = - dt * work_rad

    workComb = &
                  (0.5/dx)*(xflux(HY_P_FLUX,i+1,j,    k    )+xflux(HY_P_FLUX,i,j,k)) &
                *(xflux(HY_VOLU_FLUX,i+1,j,    k    )-xflux(HY_VOLU_FLUX,i,j,k)) &
                + (0.5/dy)*(yflux(HY_P_FLUX,i,  j+K2D,k    )+yflux(HY_P_FLUX,i,j,k)) &
                *(yflux(HY_VOLU_FLUX,i,  j+K2D,k    )-yflux(HY_VOLU_FLUX,i,j,k)) &
                + (0.5/dz)*(zflux(HY_P_FLUX,i,  j,    k+K3D)+zflux(HY_P_FLUX,i,j,k)) &
                *(zflux(HY_VOLU_FLUX,i,  j,    k+K3D)-zflux(HY_VOLU_FLUX,i,j,k))
    workComb = - dt * workComb

    if (uele_old+duele_adv   >  0.0 .AND. &
        uion_old+duion_adv .GE. 0.0 .AND. &
        urad_old+durad_adv .GE. 0.0) then
       call hy_uhd_getPressure( &
            (uele_old+duele_adv) / dens_new, &
            (uion_old+duion_adv) / dens_new, &
            (urad_old+durad_adv) / dens_new, &
            U(:,i,j,k), &
            pele, &
            pion_adv, &
            prad)
    end if

  end subroutine computeAddtlDiagTerms


  subroutine adv_err_chk(cont)
    implicit none
    logical,optional,intent(in) :: cont

    call Logfile_stampMessage("[hy_uhd_unsplitUpdateMultiTemp] ERROR DETECTED (adv_err_chk)", .true.)
    call Logfile_stampMessage("  Zero or negative advected internal energy detected", .true.)

    write(errmsg, "(a,1pe20.13)") "  DENS_OLD = ", dens_old
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  DENS_NEW = ", dens_new
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  DUTOT_ADV = ", dutot_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  DUTOT_NEW = ", dutot
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  UTOT_OLD = ", utot_old
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  UTOT_NEW = ", utot_new
    call Logfile_stampMessage(trim(errmsg), .true.)

    call Logfile_stampMessage("  OLD INTERNAL ENERGY DENSITIES:")
    write(errmsg, "(a,1pe20.13)") "    UELE_OLD = ", uele_old
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    UION_OLD = ", uion_old
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    URAD_OLD = ", urad_old
    call Logfile_stampMessage(trim(errmsg), .true.)

    call Logfile_stampMessage("  NEW INTERNAL ENERGY DENSITIES:")
    write(errmsg, "(a,1pe20.13)") "    UELE_NEW = ", uele_new
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    UION_NEW = ", uion_new
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    URAD_NEW = ", urad_new
    call Logfile_stampMessage(trim(errmsg), .true.)

    if (uele_new-uele_old-duele .NE. 0.0 .OR. &
        uion_new-uion_old-duion .NE. 0.0 .OR. &
        urad_new-urad_old-durad .NE. 0.0) then
        write(errmsg, "(a,1pe20.13)") "    added duele= ", uele_new-uele_old-duele
        call Logfile_stampMessage(trim(errmsg), .true.)

        write(errmsg, "(a,1pe20.13)") "    added durad= ", urad_new-urad_old-durad
        call Logfile_stampMessage(trim(errmsg), .true.)
     end if

    write(errmsg, "(a,1pe20.13)") "    duele     = ", duele
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    duion     = ", duion
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    durad     = ", durad
    call Logfile_stampMessage(trim(errmsg), .true.)

    call Logfile_stampMessage("  ADVECTED INTERNAL ENERGY DENSITIES:")
    write(errmsg, "(a,1pe20.13)") "    uele_adv  = ", uele_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    uion_adv  = ", uion_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    urad_adv  = ", urad_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    duele_adv = ", duele_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    duion_adv = ", duion_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "    durad_adv = ", durad_adv
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  TELE_VAR = ", U(TELE_VAR,i,j,k)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  TION_VAR = ", U(TION_VAR,i,j,k)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  TRAD_VAR = ", U(TRAD_VAR,i,j,k)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  CELL X = ", xcent(i)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  CELL Y = ", ycent(j)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1pe20.13)") "  CELL Z = ", zcent(k)
    call Logfile_stampMessage(trim(errmsg), .true.)

    call Logfile_stampMessage("  You might be able to get things to keep running by trying", .true.)
    call Logfile_stampMessage("  more diffusive hydro options (reduce CFL, order, etc...)", .true.)

    if(uion_adv < 0.0) then
       call Logfile_stampMessage("", .true.)
       call Logfile_stampMessage("NEGATIVE ADVECTED ION ENERGY:", .true.)
       call flux_error(HY_EION_FLUX)
    end if

    if(uele_adv < 0.0) then
       call Logfile_stampMessage("", .true.)
       call Logfile_stampMessage("NEGATIVE ADVECTED ELECTRON ENERGY:", .true.)
       call flux_error(HY_EELE_FLUX)
    end if

    if(urad_adv < 0.0) then
       call Logfile_stampMessage("", .true.)
       call Logfile_stampMessage("NEGATIVE ADVECTED RADIATION ENERGY:", .true.)
       call flux_error(HY_ERAD_FLUX)
    end if

    if (.NOT. cont) &
         call Driver_abortFlash("[hy_uhd_unsplitUpdateMultiTemp] Negative 3T internal energy, CHECK LOG")

  end subroutine adv_err_chk


  subroutine flux_error(flux)
    implicit none
    integer, intent(in) :: flux

    write(errmsg, "(a,2(1pe20.13))") "  Geometric Factors: ", lf, rf
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,2(1pe20.13))") "  XFLUXES: ", xflux(flux,i,j,k), xflux(flux,i+1,j,k)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,2(1pe20.13))") "  YFLUXES: ", yflux(flux,i,j,k), yflux(flux,i,j+K2D,k)
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,2(1pe20.13))") "  ZFLUXES: ", zflux(flux,i,j,k), zflux(flux,i,j,k+K3D)
    call Logfile_stampMessage(trim(errmsg), .true.)

    call Logfile_stampMessage("  CHANGE IN ENERGY DENSITY DUE TO FLUXES IN EACH DIRECTION:", .true.)

    write(errmsg, "(a,1(1pe20.13))") "  X DIR: ", &
         - (dt/dx)*(rf*xflux(flux,i+1,j,k) - lf*xflux(flux,i,j,k))
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1(1pe20.13))") "  Y DIR: ", &
         - (dt/dy)*(yflux(flux,i,j+K2D,k) - yflux(flux,i,j,k))
    call Logfile_stampMessage(trim(errmsg), .true.)

    write(errmsg, "(a,1(1pe20.13))") "  Z DIR: ", &
         - (dt/dz)*(zflux(flux,i,j,k+K3D) - zflux(flux,i,j,k))
    call Logfile_stampMessage(trim(errmsg), .true.)

  end subroutine flux_error

  subroutine internal_shiftEints(deltaEion,deltaEele, &
                               deltaErad, &
                               eintIon_o,eintEle_o, &
                               eintRad_o, &
                               rho_o, newDens, i,j,k)

    use hy_uhd_MultiTempData, ONLY : hy_smallEion,hy_smallEele,hy_smallErad

    implicit none
    real,intent(INOUT)          :: deltaEion,deltaEele
    real,intent(INOUT),OPTIONAL :: deltaErad
    real,intent(in),OPTIONAL    :: eintIon_o,eintEle_o,eintRad_o
    real,intent(in),OPTIONAL    :: rho_o, newDens
    integer,intent(in),OPTIONAL :: i,j,k

    real :: oldRho, newRho, newRhoInv
    real :: eIonNewAbove, eEleNewAbove, eRadNewAbove, eAllNewAbove
    real :: eIonUnder, eEleUnder, eRadUnder, eAllUnder
    if (present(rho_o)) then
       oldRho = rho_o
    else
       oldRho = 1.0
    end if
    if (present(newDens)) then
       newRho = newDens
    else
       newRho = oldRho
    end if

    newRhoInv = 1.0 / newRho

    eIonNewAbove = (eintIon_o * oldRho + deltaEion)*newRhoInv - hy_smallEion
    eEleNewAbove = (eintEle_o * oldRho + deltaEele)*newRhoInv - hy_smallEele
    eRadNewAbove = (eintRad_o * oldRho + deltaErad)*newRhoInv - hy_smallErad
    eAllNewAbove = eIonNewAbove + eEleNewAbove + eRadNewAbove
    if (eAllNewAbove .LT. -0.5*spacing(hy_smallEion+hy_smallEele+hy_smallErad)) then
       ! Cannot possibly shift energy around among components to remedy the
       ! combined energy deficit.
       return !RETURN, giving up!
    end if
    if (eIonNewAbove .GE. 0.0 .AND. eEleNewAbove .GE. 0.0) then
       if (eRadNewAbove .GE. 0.0) then
          ! Everything is peachy.
          return !RETURN, nothing to do!
       end if
    end if
!#define DEBUG_MAR2015
#ifdef DEBUG_MAR2015
    if (oldRho .LE. 0.0 .OR. newRho .LE. 0.0 .OR. newRhoInv .LE. 0.0) &
         print*,'!!oldRho,newRho,newRhoInv:',oldRho,newRho,newRhoInv,'!!!!!'
!!$    print*,'e{All,Ion,Ele,Rad}NewAbove =',eAllNewAbove, eIonNewAbove, eEleNewAbove, eRadNewAbove,i,inShock
800 format(a,1P,3(G26.19),' @ (',i3,',',i3,',',i3,')')
    print 800,'_shift deltas BEFORE:',deltaEion,deltaEele,deltaErad,i,j,k
#endif

    eIonUnder = min(eintIon_o * oldRho + deltaEion - hy_smallEion*newRho, 0.0)
    eEleUnder = min(eintEle_o * oldRho + deltaEele - hy_smallEele*newRho, 0.0)
    eRadUnder = min(eintRad_o * oldRho + deltaErad - hy_smallErad*newRho, 0.0)

#ifdef DEBUG_MAR2015
    print 800,'_shift Unders BEFORE:',eIonUnder,eEleUnder,eRadUnder,i,j,k
#endif
    if (eIonUnder < 0.0) then
       deltaEion = deltaEion - eIonUnder
       if (eeleUnder == 0.0) then
#ifdef DEBUG_MAR2015
801       format('Shifting ',1P,G25.18,' from ',a,' to ',a,'...')
          print 801, -eIonUnder,'Electrons','Ions'
#endif
!!$           print '(a,2(G30.20))','deltaEele bef.:', deltaEele,eIonUnder
          deltaEele = deltaEele + eIonUnder !shift ion energy deficit to electrons
!!$           print '(a,2(G30.20))','deltaEele aft.:', deltaEele,spacing(deltaEele)
          eEleUnder = min(eintEle_o * oldRho + deltaEele - hy_smallEele*newRho, 0.0)
       else
#ifdef DEBUG_MAR2015
          print 801, -eIonUnder,'Radiation','Ions'
#endif
          deltaErad = deltaErad + eIonUnder !shift ion energy deficit to radiation
          eRadUnder = min(eintRad_o * oldRho + deltaErad - hy_smallErad*newRho, 0.0)
       end if
       eIonUnder = 0.0
    end if
    if (eEleUnder < 0.0) then  !last ditch effort:
#ifdef DEBUG_MAR2015
       print 801, -eEleUnder,'Radiation','Electrons'
#endif
       deltaEele = deltaEele - eEleUnder
       deltaErad = deltaErad + eEleUnder !shift electron energy deficit to radiation
       eRadUnder = min(eintRad_o * oldRho + deltaErad - hy_smallErad*newRho, 0.0)
       eEleUnder = 0.0
    end if


    if (eRadUnder < 0.0) then
       deltaErad = deltaErad - eRadUnder
       if (eeleUnder == 0.0) then
#ifdef DEBUG_MAR2015
          print 801, -eRadUnder,'Electrons','Radiation'
#endif
          deltaEele = deltaEele + eRadUnder !shift radiations energy deficit to electrons
!!$           eEleUnder = min(eintEle_o * oldRho + deltaEele - hy_smallEele*newRho, 0.0)
       else
#ifdef DEBUG_MAR2015
          print 801, -eRadUnder,'Ions','Radiation'
#endif
          deltaEion = deltaEion + eRadUnder !shift radiation energy deficit to ions
!!$           eIonUnder = min(eintIon_o * oldRho + deltaEion - hy_smallEion*newRho, 0.0)
       end if
    end if

#ifdef DEBUG_MAR2015
    print 800,'_shift deltas AFTER: ',deltaEion,deltaEele,deltaErad,i,j,k
#endif
  end subroutine internal_shiftEints

end Subroutine hy_uhd_unsplitUpdateMultiTemp
