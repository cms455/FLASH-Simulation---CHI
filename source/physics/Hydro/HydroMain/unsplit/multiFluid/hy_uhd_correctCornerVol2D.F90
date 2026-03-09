!does vertex volume advection correction for 2D geometry

subroutine hy_uhd_correctCornerVol2D(dt, del, dir, velx, vely, PLIC, volA, volB, U)
#include "Flash.h"
#include "UHD.h"
    use hy_uhd_VOFgeometry2D

    real                         , intent(IN   ) :: velx, vely, dt
    integer                      , intent(IN   ) :: dir
    real   , dimension(MDIM     ), intent(IN   ) :: del
    real   , dimension(2,NDIM   ), intent(IN   ) :: PLIC
    real   , dimension(2        ), intent(INOUT) :: volA, volB
    real   , dimension(NUNK_VARS), intent(IN   ) :: U

    real, dimension(2,3) :: verts
    real, dimension(2,2) :: line
    real :: cutA, cutB, pm
    integer :: n
    ! volA = 0.
    ! volB = 0.
    ! return
    ! if (velx == 0. .or. vely == 0.) then
    !   volA = 0.
    !   volB = 0.
    !   return
    ! endif


    verts(1,1) = SIGN(0.5*del(DIR_X), velx)
    verts(2,1) = SIGN(0.5*del(DIR_Y), vely)
    verts(:,2) = verts(:,1)
    select case (dir)
    case (DIR_X)
      verts(1,2) = verts(1,2) - velx*dt
    case(DIR_Y)
      verts(2,2) = verts(2,2) - vely*dt
    end select

    verts(:,3) = verts(:,1) - dt*(/velx,vely /)
    ! print *, verts(:,1)
    ! print *, verts(:,2)
    ! print *, verts(:,3)
    ! stop
    call sort_verts(verts,3)
    if (U(MFA_FRAC) == 1) then
      cutA = poly_area(verts,3)
      cutB = 0.
    elseif (U(MFB_FRAC) == 1) then
      cutB = poly_area(verts,3)
      cutA = 0.
    else
      line(2,1) = 1./real(NDIM)
      line(2,1) = line(2,1)*(del(DIR_X)+del(DIR_Y))*1./sqrt(real(NDIM))
      line(1,:) = -1./(sqrt(real(NDIM)))
      cutA = calc_area(PLIC(1,:), PLIC(2,1), verts, 3)
      ! cutA = calc_area(line(1,:), line(2,1),verts, 3)
      cutB = poly_area(verts,3) - cutA
      ! cutA = poly_area(verts,3)
    endif
      ! if (abs(velx) > 1.e-12) then
      !   print *, verts(:,3)
      !   print *, verts(:,2)
      !   print *, verts(:,1)
      !   print *, velx, vely
      !   print *, cutA
      !   print *, ''
      !   stop
      ! endif
    ! volA(1) = cutA/(poly_area(verts,3)+1.e-12)
    ! if (volA(1) > 1.e3) then
    !   print *, cutA, poly_area(verts,3)
    !   print *, PLIC(1,:)
    !   print *, PLIC(2,1)
    !   print *, verts(:,1)
    !   print *, verts(:,2)
    !   print *, verts(:,3)
    !   print *, ''
    !   stop
    ! endif
    ! if (cutB < 0.) then
    !   print *, 'neg volB'
    !   print *, verts(:,1)
    !   print *, verts(:,2)
    !   print *, verts(:,3)
    ! endif
    volA(1) = cutA
    volB(1) = cutB
    volA(2) = cutA/U(MFA_GAMC)
    volB(2) = cutB/U(MFB_GAMC)
    ! print *, velx, vely
    ! if (cutA > 0.01) then
    ! if (.true.) then
    !   print *, velx, vely
    !   print *, verts(:,1)
    !   print *, verts(:,2)
    !   print *, verts(:,3)
    ! endif

    ! volA(1) = volA(1) + pm*cutA
    ! volB(1) = volB(1) + pm*cutB

    ! volA(2) = volA(2) + pm*cutA/U(MFA_GAMC)
    ! volB(2) = volB(2) + pm*cutB/U(MFB_GAMC)
    ! print *, volA
    ! print *, volB
    ! print *, ''
    return
end subroutine hy_uhd_correctCornerVol2D
