!!****if* source/physics/Hydro/HydroMain/unsplit/multiTemp/hy_uhd_unsplitUpdateVOF
!!
!! NAME
!!
!!  hy_uhd_unsplitUpdateVOF
!!
!! SYNOPSIS
!!
!!  call hy_uhd_unsplitUpdateVOF( integer(IN) :: blockID,
!!                        integer(IN) :: rangeSwitch,
!!                        real(IN)    :: dt,
!!                        real(IN)    :: del(MDM),
!!                        integer(IN) :: dataSize(MDIM),
!!                        integer(IN) :: blkLimits(2,MDIM),
!!                        integer(IN) :: blkLimitsGC(2,MDIM),
!!                        real(IN)    :: xflux(:,:,:,:), 
!!                        real(IN)    :: yflux(:,:,:,:), 
!!                        real(IN)    :: zflux(:,:,:,:),
!!                        real,POINTER, dimension(:,:,:,:) :: scrch_Ptr)
!!
!! ARGUMENTS
!!
!!   blockID      - current block ID
!!   rangeSwitch  - switch for selective updates on AMR (only valid for hydro and not for MHD).
!!                  One of the following values (defined in UHD.h)
!!                    UPDATE_ALL,              update all variables in all cells.
!!                    UPDATE_INTERIOR,         update all variables in interior cells.
!!                    UPDATE_BOUND,            update all variables in boundary cells.
!!                    UPDATE_SPECMS_INTERIOR,  update species and mass scalar variables in interior cells;
!!                                             values of those variables in those cells
!!                                             will be left in multiplied-by-density form.
!!                    UPDATE_ALL_SPECMSBOUND,  update non-species / non-mass-scalar variables in all
!!                                             cells; update species and mass scalar variables in
!!                                             boundary cells; and finish updating of species and mass
!!                                             scalar variables in interior cells,
!!                                             by dividing those values by the updated density.
!!                  Boundary cells here are cells that have at least one face at a block boundary;
!!                  interior cells are the remaining cells of a block.
!!                  Note that neither boundary cells nor interior cells, in the sense used here,
!!                  are guard cells! Guard cells should not be modified by this routine.
!!   dt           - timestep
!!   del          - coordinate spacings in {X,Y,Z} directions
!!   dataSize     - size of the current block
!!   blkLimits    - an array that holds the lower and upper indices of the section
!!                  of block without the guard cells
!!   blkLimitsGC    - an array that holds the lower and upper indices of the section
!!                  of block with the guard cells
!!   xflux,yflux,zflux - cell face centered fluxes at each {=X,Y,Z} direction
!!   scrch_Ptr      - pointer to scratch space; used both for receiving some data, and
!!                    for storing some data for later processing in the FLASH_UHD_3T case.
!!
!!***

!!REORDER(4): U, scrch_Ptr, [xyz]flux

subroutine hy_uhd_unsplitUpdateVOF(blockID,rangeSwitch,dt,del,dataSize,blkLimits,&
                                   blkLimitsGC,xflux,yflux,zflux,&
                                   scrch_Ptr)  

  use Grid_interface,       ONLY : Grid_getBlkPtr, &
                                   Grid_releaseBlkPtr, &
                                   Grid_getBlkData, &
                                   Grid_getCellCoords, &
                                   Grid_getBlkIndexLimits

#include "Flash.h"
#include "Eos.h"
#include "constants.h"
#include "UHD.h"


    use Hydro_data,            ONLY: hy_smalldens, hy_geometry

    implicit none
    !! ---- Arguments ---------------------------------
    integer,intent(IN) :: blockID, rangeSwitch
    real, intent(IN)   :: dt
    real, intent(IN)   :: del(MDIM)
    integer,dimension(MDIM),intent(IN) :: dataSize
    integer,intent(IN) :: blkLimits(LOW:HIGH,MDIM)
    integer,intent(IN) :: blkLimitsGC(LOW:HIGH,MDIM)
#ifdef FIXEDBLOCKSIZE
    real, intent(in) :: xflux(NFLUXES,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
    real, intent(in) :: yflux(NFLUXES,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
    real, intent(in) :: zflux(NFLUXES,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
#else
    real, intent(in) :: xflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))
    real, intent(in) :: yflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))  
    real, intent(in) :: zflux(NFLUXES,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))
#endif
    !!---------------------------------------------------



    integer :: i,j,k
    integer :: ivert, jvert, kvert
#ifdef FIXEDBLOCKSIZE
    real :: xvolu(2,NFLUIDS,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
    real :: yvolu(2,NFLUIDS,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
    real :: zvolu(2,NFLUIDS,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
    real :: PLIC(2,NDIM ,GRID_IHI_GC,GRID_JHI_GC,GRID_KHI_GC)
#else
    real :: xvolu(2,NFLUIDS,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))
    real :: yvolu(2,NFLUIDS,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))  
    real :: zvolu(2,NFLUIDS,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))
    real :: PLIC(2,NDIM ,dataSize(IAXIS),dataSize(JAXIS),dataSize(KAXIS))
#endif
    real, pointer, dimension(:,:,:,:) :: U
    real, allocatable, dimension(:,:,:) :: UmultiD
    real, dimension(NUNK_VARS) :: Udat, UL, UR
    real, pointer, dimension(:,:,:,:) :: scrch_Ptr ! this holds old density (VAR1) and old internal energy (VAR2)
    integer :: iSize, jSize, kSize, ix, iy, iz
    integer :: imin, imax, jmin, jmax, kmin, kmax, iskip, k2, k3
#ifdef FIXEDBLOCKSIZE
    real, dimension(GRID_IHI_GC) :: xCenter, xLeft, xRight
#else
    real, dimension(dataSize(IAXIS)) :: xCenter, xLeft, xRight
#endif
#if NDIM == 3
#  ifdef FIXEDBLOCKSIZE
    real, dimension(GRID_JLO:GRID_JHI) :: yCenter
#  else
    real, dimension(blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)) :: yCenter
#  endif
#else
    real, dimension(0) :: yCenter
#endif

    real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
        blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
        blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) :: faceAreas
#if NDIM > 1
    real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)  ,&
        blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+1,&
        blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) :: faceAreasY
#endif
    real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),&
        blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
        blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) :: cellVolumes

    real :: dx, dy, dxv, dyv, dz, vol
    real :: DomDep, velx, vely, velz
    real, dimension(MDIM) :: dtdx
    real, dimension(NFLUXES) :: FL,FR,GL,GR,HL,HR
    real, dimension(2,NFLUIDS) :: VFL,VFR,VGL,VGR,VHL,VHR
    real, dimension(2,NDIM) :: line
    real, dimension(2) :: volA, volB
    integer :: iwind, jwind, kwind, var

    PLIC = 0.
    iSize = blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS)+1
    jSize = blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS)+1
    kSize = blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS)+1
    !! Set ranges for update
    imin  = blkLimits(LOW, IAXIS)
    imax  = blkLimits(HIGH,IAXIS)
    jmin  = 1
    jmax  = 1
    kmin  = 1
    kmax  = 1
    k2 = 0
    k3 = 0

    vol = 1.
    dx = del(DIR_X)
    dy = 1.
    dz = 1.
    if (NDIM >= 2) then
      jmin  = blkLimits(LOW, JAXIS)
      jmax  = blkLimits(HIGH,JAXIS)
      dy = del(DIR_Y)
      k2 = 1
      vol = dx*dy
      if (NDIM == 3) then
        kmin  = blkLimits(LOW, KAXIS)
        kmax  = blkLimits(HIGH,KAXIS)
        dz = del(DIR_Z)
        k3 = 1
      endif
    endif
    dxv = dx
    dtdx = dt/(del+1.e-36)
    allocate(UmultiD(3,2*k2+1,2*k3+1))
    ix = 1
    iy = 0
    iz = 0
#if NDIM > 1
    iy = 1
#if NDIM > 2
    iz = 1
#endif
#endif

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

    ! Get block pointers
    call Grid_getBlkPtr(blockID,U,CENTER)
    ! U(XTRA_VAR,:,:,:) = 0.

    if (hy_geometry /= CARTESIAN) then
      faceAreas = 0.
      call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
          (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
          faceAreas(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
          (/isize+1, jsize, ksize/) )
#if NDIM > 1
      if (hy_geometry == SPHERICAL) then
        call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
            (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
            faceAreasY(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),&
            blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+1,  &
            blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
            (/isize, jsize+1, ksize/) )
      end if
#endif

      cellVolumes = 0.
      call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR, &
          (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
          cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
          (/isize, jsize, ksize/) )
    endif
    !loop over cells
    do k = kmin, kmax
      do j = jmin-2, jmax+2
      ! do j = jmin,jmax
        if (NDIM >= 2) then
          iskip = 1
          ! if (rangeSwitch == UPDATE_BOUND .and. j > jmin .and. j < jmax) then
          !   iskip = imax-imin
          !   if (NDIM == 3) then
          !     iskip = 1
          !     if (k > kmin .and. k < kmax) then
          !       iskip = imax-imin
          !     endif
          !   endif
          ! endif
        endif
        do i=imin-2,imax+2,iskip

          !TODO: interface constructions
          !calculate gradients
          !construct interface -> PLIC(:,:,i,j,k)
          !interfaces defined by interface normal & 
          ! if (U(MIX_DENS,i,j,k) > -0.) then
          if (.true.) then
            !I think this might be wrong for 2D?
            ! if (U(MFA_FRAC,i,j,k) == 1.) then
            ! U(XTRA_VAR,i,j,k) = 0.
            ! if (.false.) then
            if (U(MFB_FRAC,i,j,k) < 1.e-8) then
              ! pure fluids don't need anything fancy
              PLIC(2,1,i,j,k) = 1./real(NDIM) ! line constant
              !point towards dark 
              PLIC(1,:,i,j,k) = -1./(sqrt(real(NDIM)))  !normal
#if NDIM > 1
              PLIC(2,1,i,j,k) = PLIC(2,1,i,j,k)*(del(DIR_X)+del(DIR_Y))*1./sqrt(real(NDIM))
#endif
            elseif (U(MFA_FRAC,i,j,k) < 1.e-8) then
              ! pure fluids don't need anything fancy
              PLIC(2,1,i,j,k) = 1./real(NDIM)
              PLIC(1,:,i,j,k) = 1./(sqrt(real(NDIM)))
#if NDIM > 1
              PLIC(2,1,i,j,k) = PLIC(2,1,i,j,k)*(del(DIR_X)+del(DIR_Y))*1./sqrt(real(NDIM))
#endif
            else 
              UmultiD = U(MFA_FRAC,i-1:i+1,j-k2:j+k2,k-k3:k+k3)
              call hy_uhd_constructInterface(UmultiD, PLIC(:,:,i,j,k), del)
            endif
          endif
        enddo !end of i loop
      enddo !end of j loop
    enddo !end of k loop

    !TODO: flux volumes
    !loop over faces
    !TODO: need to double check the rangeswitch logic here
    ! x fluxes first
    xvolu = 0.
    do k = kmin, kmax
      do j = jmin, jmax
        do i = imin-2,imax+2
          !calculate volume flux of each fluid through interface
          !TODO: for the y-sweep I need to think a little about what factor
          !      needs to multiply this to account for the aspect ratio of the cell
          DomDep = dtdx(DIR_X)*xflux(HY_VOLU_FLUX,i,j,k)
          ! U(XTRA_VAR,i,j,k) = DomDep
          ! if (DomDep .ne. 0.)print *, 'domdep', DomDep, dtdx(DIR_X), xflux(HY_DENS_FLUX,i,j,k)
          if (abs(DomDep) < 1.e-14) then
            xvolu(:,:,i,j,k) = 0.
          elseif (DomDep > 0.) then
            call hy_uhd_getAdvVolu(del,DIR_X,PLIC(:,:,i-1,j,k)  , DomDep,&
                U(:,i-1,j,k)  , xvolu(:,1,i,j,k), xvolu(:,2,i,j,k))
          else
            call hy_uhd_getAdvVolu(del,DIR_X,PLIC(:,:,i,j,k), DomDep,&
                U(:,i,j,k), xvolu(:,1,i,j,k), xvolu(:,2,i,j,k))
          endif
          ! U(XTRA_VAR,i,j,k) = xvolu(1,1,i,j,k)
        enddo !end of i loop
      enddo !end of j loop
    enddo !end of k loop

    !TODO: y & z sweeps
#if NDIM > 1
    !y-sweep
    yvolu = 0.
    do k = kmin, kmax
      do j = jmin-2, jmax+2
        do i = imin,imax
          !calculate volume flux of each fluid through interface
          !TODO: for the y-sweep I need to think a little about what factor
          !      needs to multiply this to account for the aspect ratio of the cell
          DomDep = dtdx(DIR_Y)*yflux(HY_VOLU_FLUX,i,j,k)
          if (DomDep > 0.) then
            call hy_uhd_getAdvVolu(del,DIR_Y,PLIC(:,:,i,j-1,k)  , DomDep, U(:,i,j-1,k)  , yvolu(:,1,i,j,k), yvolu(:,2,i,j,k))
          elseif (DomDep < 0.) then
            call hy_uhd_getAdvVolu(del,DIR_Y,PLIC(:,:,i,j,k), DomDep, U(:,i,j,k), yvolu(:,1,i,j,k), yvolu(:,2,i,j,k))
          else
            yvolu(:,:,i,j,k) = 0.
          endif
        enddo !end of i loop
      enddo !end of j loop
    enddo !end of k loop
#endif


    !after fluxing volumes in normal directions we need to correct corner transport a the mesh vertices 
    ! this is necessary for the dimensionally unsplit update
#if NDIM > 1
    !loop over x-faces & correct x-normal fluxes with corrections from j+/-1/2 vertices
    do k = kmin, kmax
      do j = jmin, jmax
        do i = imin,imax+1
          !first correct the x-flux
          !loop over vertices at the face i-1/2,j,k
            ! we perform the correction for the two vertices at the (i-1/2,j) face
            ! first upwind at the (i-1/2,j) face for the x-velocity
            velx = xflux(HY_VOLU_FLUX,i,j,k)
            if ( velx > 0.) then
              iwind = i-1
            else
              iwind = i
            endif
            ! start with (i-1/2,j-1/2)
            vely = yflux(HY_VOLU_FLUX,iwind,j,k)
            ! print *, velx, vely, iwind, i, j
            ! stop
            call upwind_trans_vel(DIR_Y, velx, vely, iwind, j, k, line, Udat)
            call hy_uhd_correctCornerVol2D(dt,del, DIR_X, velx, vely, line,&
                                           volA, volB,Udat)
            !add cornver volume correction to xflux depending on sign of vely
            do var = 1, 2
              volA(var) = SIGN(volA(var), xvolu(var,1,i,j,k))
              volB(var) = SIGN(volB(var), xvolu(var,2,i,j,k))
            enddo
            if (vely > 0.) then
              !positive velocity -> add to volume flux
              xvolu(:,1,i,j,k) = xvolu(:,1,i,j,k) + volA
              xvolu(:,2,i,j,k) = xvolu(:,2,i,j,k) + volB
            else
              !negative velocity -> subtract from volume flux
              xvolu(:,1,i,j,k) = xvolu(:,1,i,j,k) - volA
              xvolu(:,2,i,j,k) = xvolu(:,2,i,j,k) - volB
            endif

            !next we  correct corner volume at (i-1/2,j+1/2)
            vely = yflux(HY_VOLU_FLUX,iwind,j+1,k)
            call upwind_trans_vel(DIR_Y, velx, vely, iwind, j+1, k, line, Udat)
            call hy_uhd_correctCornerVol2D(dt,del, DIR_X, velx, vely, line,&
                                           volA, volB,Udat)
            !add cornver volume correction to xflux depending on sign of vely
            ! U(XTRA_VAR,i,j,k) = volB(1)
            ! if (abs(volA(1)) > 0.) then
            !   print *, velx, vely
            !   print *, volA
            !   print *, ''
            ! endif
            do var = 1, 2
              volA(var) = SIGN(volA(var), xvolu(var,1,i,j,k))
              volB(var) = SIGN(volB(var), xvolu(var,2,i,j,k))
            enddo
            if (vely < 0.) then
              !negative velocity -> add to volume flux
              xvolu(:,1,i,j,k) = xvolu(:,1,i,j,k) + volA
              xvolu(:,2,i,j,k) = xvolu(:,2,i,j,k) + volB
            else
              !positive velocity -> subtract from volume flux
              xvolu(:,1,i,j,k) = xvolu(:,1,i,j,k) - volA
              xvolu(:,2,i,j,k) = xvolu(:,2,i,j,k) - volB
            endif
          enddo
      enddo
    enddo
    ! stop
    !loop over y-faces & correct y-normal fluxes with corrections from i+/-1/2 vertices
    do k = kmin, kmax
      do j = jmin, jmax+1
        do i = imin,imax

          ! correct the y-flux
            vely = yflux(HY_VOLU_FLUX,i,j,k)
            if ( vely > 0.) then
              jwind = j-1
            else
              jwind = j
            endif
            ! start with (i-1/2,j-1/2)
            velx = xflux(HY_VOLU_FLUX,i,jwind,k)
            call upwind_trans_vel(DIR_X, vely, velx, i, jwind, k, line, Udat)
            call hy_uhd_correctCornerVol2D(dt,del, DIR_Y, velx, vely, line,&
                                           volA, volB,Udat)
            !add cornver volume correction to yflux depending on sign of velx
            do var = 1, 2
              volA(var) = SIGN(volA(var), yvolu(var,1,i,j,k))
              volB(var) = SIGN(volB(var), yvolu(var,2,i,j,k))
            enddo
            if (velx > 0.) then
              !positive velocity -> add to volume flux
              yvolu(:,1,i,j,k) = yvolu(:,1,i,j,k) + volA
              yvolu(:,2,i,j,k) = yvolu(:,2,i,j,k) + volB
            else
              !negative velocity -> subtract from volume flux
              yvolu(:,1,i,j,k) = yvolu(:,1,i,j,k) - volA
              yvolu(:,2,i,j,k) = yvolu(:,2,i,j,k) - volB
            endif

            !next we  correct corner volume at (i+1/2,j-1/2)
            velx = xflux(HY_VOLU_FLUX,i+1,jwind,k)
            call upwind_trans_vel(DIR_X, vely, velx, i+1, jwind, k, line, Udat)
            call hy_uhd_correctCornerVol2D(dt,del, DIR_Y, velx, vely, line,&
                                           volA, volB,Udat)
            ! U(XTRA_VAR,i,j,k) = volA(1)
            !add cornver volume correction to xflux depending on sign of velx
            do var = 1, 2
              volA(var) = SIGN(volA(var), yvolu(var,1,i,j,k))
              volB(var) = SIGN(volB(var), yvolu(var,2,i,j,k))
            enddo
            if (velx < 0.) then
              !negative velocity -> add to volume flux
              yvolu(:,1,i,j,k) = yvolu(:,1,i,j,k) + volA
              yvolu(:,2,i,j,k) = yvolu(:,2,i,j,k) + volB
            else
              !positive velocity -> subtract from volume flux
              yvolu(:,1,i,j,k) = yvolu(:,1,i,j,k) - volA
              yvolu(:,2,i,j,k) = yvolu(:,2,i,j,k) - volB
            endif
        enddo
      enddo
    enddo

#endif

    !loop over cells
    do k = kmin, kmax
      do j = jmin, jmax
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
        do i = imin,imax,iskip
          if (U(MIXD_VAR,i,j,k) == 0.) then
            if (U(MFB_FRAC,i,j,k) < 1.e-13) then
              U(MFA_FRAC,i,j,k) = 1.
              U(MFB_FRAC,i,j,k) = 0.
              U(MFA_DENS,i,j,k) = U(DENS_VAR,i,j,k)
              U(MFA_EINT,i,j,k) = U(EINT_VAR,i,j,k)
              U(MFB_EINT,i,j,k) = 0.
            else
              U(MFB_FRAC,i,j,k) = 1.
              U(MFA_FRAC,i,j,k) = 0.
              U(MFB_DENS,i,j,k) = U(DENS_VAR,i,j,k)
              U(MFB_EINT,i,j,k) = U(EINT_VAR,i,j,k)
              U(MFA_EINT,i,j,k) = 0.
            endif
          else
            !update vol. fractions, densities & energies
            FL  = xflux(:,  i,j,k)
            GL  = yflux(:,  i,j,k)
            HL  = zflux(:,  i,j,k)
            VFL = xvolu(:,:,i,j,k)
            VGL = yvolu(:,:,i,j,k)
            VHL = zvolu(:,:,i,j,k)

            FR  = xflux(:,  i+ix,j  ,k  )
            GR  = yflux(:,  i  ,j+iy,k  )
            HR  = zflux(:,  i  ,j  ,k+iz)
            VFR = xvolu(:,:,i+ix,j  ,k  )
            VGR = yvolu(:,:,i  ,j+iy,k  )
            VHR = zvolu(:,:,i  ,j  ,k+iz)

            Udat = U(1:NUNK_VARS,i,j,k)
            call hy_uhd_updateFracVars(Udat, FL, FR, GL, GR, HL, HR, VFL, VFR, VGL, VGR, VHL, VHR, dt, del)
            U(:,i,j,k) = Udat
          endif
        enddo !end of i loop
      enddo !end of j loop
    enddo !end of k loop



    deallocate(UmultiD)

    contains
      subroutine upwind_trans_vel(tDir, nVel, Tvel, i, j, k, lineDat, Uc)
          !after upwinding in the normal direction, we upwind in the transverse direction
          !to get the cell information of the vertex upwinded cell
          !this is the cell corner that we will be applying the corner correction to
          integer, intent(IN) :: tDir, i, j, k
          real, intent(IN) :: nVel, tVel
          real, dimension(2,NDIM), intent(OUT) :: lineDat
          real, dimension(NUNK_VARS), intent(OUT) :: Uc
          integer :: iw, jw
          if (tDir == DIR_Y) then
            !upwind y-transverse velocity
            iw = i
            if (Tvel > 0.) then
              jw = j-1
            else
              jw = j
            endif
          else if( tDir == DIR_X) then
            jw = j
            !upwind x-transverse velocity
            if (Tvel > 0.) then
              iw = i-1
            else
              iw = i
            endif
          endif
          lineDat = PLIC(:,:,iw,jw,k)
          Uc =         U(  :,iw,jw,k)

      end subroutine upwind_trans_vel 

End Subroutine hy_uhd_unsplitUpdateVOF
