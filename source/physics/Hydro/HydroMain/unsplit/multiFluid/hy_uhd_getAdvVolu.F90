! calculates the advected volumes of fluids A & B through an interface
! given the domain of dependence normal to the interface and the reconstructed
! material interface

subroutine hy_uhd_getAdvVolu(del, dir, PLIC, DomDep,  U, volA, volB)
#include "Flash.h"
#include "UHD.h"
    use hy_uhd_VOFgeometry2D

    real, intent(IN)   :: del(MDIM)
    integer, intent(IN) :: dir
    real, dimension(2,NDIM), intent(IN) :: PLIC
    real, intent(IN) :: DomDep !domain of dependence is normalized to grid size in normal direction
    real, dimension(2), intent(OUT) :: volA, volB
    real, dimension(NUNK_VARS), intent(INOUT) :: U
    !real, pointer, dimension(:)         :: U
    real :: x1, x2, vol1, vol2, c1, dydx, dzdx, deldir
    real, dimension(2,NDIM) :: line
    integer :: i
#if NDIM == 2
    real, dimension(2,4) :: verts
#endif

    !TODO: implement advective volume subroutines in 2D & 3D
    ! AR: I think this should hav some "dir" logic like we do for the VEL{1,2,3}_VARS
    !     in hydro to scale the volumes to the direction we're considering
    !DomDep is scaled to del(dir)
    !   for 1D this is fine
    !   in 2D/3D we scale back to the physical coordinates
    dydx = 1.
    dzdx = 1.
    deldir = 1.
#if NDIM > 1
    deldir = del(DIR_X)*del(DIR_Y)
#if NDIM > 2
    dzdx = del(DIR_Z)/del(DIR_X)
#endif
#endif

! print *, dir, U(MFA_FRAC), U(MFB_FRAC)
! print *, ''
    ! DomDep = DomDepNrm!*deldir
    if (DomDep > 0.) then
      x1 = 1. - DomDep
      x2 = 1.
    else
      x1 = 0.
      x2 = -DomDep
    endif

    if (U(MFB_FRAC) < 1.e-8) then
      volA(1) = DomDep*deldir
      volB(1) = 0.
      volA(2) = volA(1)/U(MFA_GAMC)
      volB(2) = 0.
    ! print *, 'get adv'
    ! print *, volA(1), volB(1), DomDep, deldir
    ! print *, 'A', volA(1)/deldir, U(MFA_FRAC), U(MFB_FRAC)
      ! U(XTRA_VAR) = 100.
      ! U(XTRA_VAR) =volA(1)
      return
    elseif (U(MFA_FRAC) < 1.e-8) then
      volB(1) = DomDep*deldir
      volA(1) = 0.
      volB(2) = volB(1)/U(MFB_GAMC)
      volA(2) = 0.
      ! U(XTRA_VAR) = volA(1)!/(deldir*DomDep+1.e-36)
      ! U(XTRA_VAR) =volA(1)
    ! print *, 'B', volB(1)/deldir, U(MFA_FRAC), U(MFB_FRAC)
      return
    else
      volA = 0.
      volB = 0.
    endif
      ! U(XTRA_VAR) =volA(1)
#if NDIM > 1
    ! for multiD rescale to physical coords
    ! x1 = x1*del(dir)
    ! x2 = x2*del(dir)
#endif
    ! volA(1) = volA(1)*dydx*dzdx
    ! volB(1) = volB(1)*dydx*dzdx
    ! print *, volA(1), volB(1), dydx, DomDep

    !some logic to rotate coordinates of PLIC depending on normal direction
    !TODO: make sure this is correct in 2D/3D
    ! I don't really remember why I did this, but I think I can omit it
    ! instead for 2D/3D we give the vertices of the advected volume, which will be cut by the interface
    line = PLIC
    select case(dir)
    case(DIR_Y)
      ! line(1,:) = cshift(PLIC(1,:),1)
      ! line(2,:) = cshift(PLIC(2,:),1)
#if NDIM == 2
      verts(:,1) = (/-0.5, x2-0.5 /)
      verts(:,2) = (/ 0.5, x2-0.5 /)
      verts(:,3) = (/ 0.5, x1-0.5 /)
      verts(:,4) = (/-0.5, x1-0.5 /)
#endif
    case(DIR_Z)
      ! line(1,:) = cshift(PLIC(1,:),2)
      ! line(2,:) = cshift(PLIC(2,:),2)
    case default
      !x-dir sweep no need to do anything
#if NDIM == 2
      verts(:,1) = (/x1-0.5, -0.5 /)
      verts(:,2) = (/x1-0.5,  0.5 /)
      verts(:,3) = (/x2-0.5,  0.5 /)
      verts(:,4) = (/x2-0.5, -0.5 /)
#endif
    endselect
    ! print *, verts(:,1)
    ! print *, verts(:,2)
    ! print *, verts(:,3)
    ! print *, verts(:,4)
    ! print *, ''
    ! stop
    ! ordered vertices that define volume
    ! depends on sign of velocity at interface
    !x1 = modulo(   min(-DomDep,0.), 1.)
    !x2 = 1. - modulo(1.+max(-DomDep,0.), 1.)


    
#if NDIM == 1
    if ((line(2,1)-x1)*(line(2,1)-x2) <= 0.) then
      c1 = line(2,1)
      vol1 = c1 - x1
      vol2 = x2-c1
    else
      c1 = -100.
      vol1 = x2 - x1
      vol2 = 0.
    endif

    !vol1 = c1 - x1
    !vol2 = x2 - c1
    !
    if ( line(1,1)*(line(2,1)-x1) <= 0. ) then
      volA(1) = vol1
      volB(1) = vol2
    else
      volA(1) = vol2
      volB(1) = vol1
    endif

#elif NDIM == 2
    !call hy_uhd_cutNormalVol2D
    !TODO: The vertices need to be rescaled to the physical coordinates
    !      also has an effect on DomDep
    !      probably better to multiply by an aspect ratio normalized to dx, also for the interface
    verts(DIR_X,:) = verts(DIR_X,:)*del(DIR_X)
    verts(DIR_Y,:) = verts(DIR_Y,:)*del(DIR_Y)
    call sort_verts(verts, 4)
    !this is given the vertices spanned by the advected volume
    ! and the subroutine calculates how much of that area is given by fluid A
    volA(1) = calc_area(PLIC(1,:), PLIC(2,1), verts, 4) !double check these indices
    volB(1) = poly_area(verts, 4) - volA(1)

    ! if (volA(1)*volB(1) < 0.)then
    !   print *, 'getadv'
    !   print *, volA(1), poly_area(verts,4), volB(1)
    !   print *, calc_area(PLIC(1,:),PLIC(2,1),verts,4)
    !   print *, PLIC(1,:), PLIC(2,1)
    ! endif
    ! U(XTRA_VAR) = PLIC(2,1)
    ! print *, DomDep, del(1), DomDep*del(1)
    ! print *, PLIC(1,:)
    ! print *, PLIC(2,1)
      ! do i = 1 , 4
      !   print *, i, verts(:,i)
      ! enddo
      ! if (volA(1) > 0. .and. volB(1) > 0.) then
      !   print *, volA(1), volB(1)
      !   print *, PLIC(1,:)
      !   print *, PLIC(2,1)
      !   print *, ''
      ! endif
    !   stop
#elif NDIM == 3
    !call hy_uhd_cutNormalVol3D
#endif
! #if NDIM == 1
!     print *, 'vol', U(MFA_FRAC)*del(DIR_X), U(MFB_FRAC)*del(DIR_X)
! #else
!     print *, 'vol', U(MFA_FRAC), U(MFB_FRAC)
! #endif
!     print *, volA(1)/deldir, volB(1)/deldir
!     print *, PLIC(1,:)
!     print *, PLIC(2,1)
!     print *, ''
    !volume weightetd gammas
    ! print *, 'mixed'
    ! print *, volA(1), volB(1), DomDep
    !ensure correct sign of volume flux
    volA(1) = SIGN(volA(1),DomDep)
    volB(1) = SIGN(volB(1),DomDep)
    volA(2) = volA(1)/U(MFA_GAMC)
    volB(2) = volB(1)/U(MFB_GAMC)
    ! print *, volA(1), volB(1), DomDep, U(MFA_FRAC)
    ! print *, x1, x2, (PLIC(2,1)+del(1)/2.)/del(1), PLIC(1,:)
    ! U(XTRA_VAR) = volB(1)!/(deldir*DomDep+1.e-36)
    ! if (dir == DIR_Y) then
    !   volA = 0.
    !   volB = 0.
    ! endif
    ! U(XTRA_VAR) =volA(1)
endsubroutine hy_uhd_getAdvVolu
