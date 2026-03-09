!takes in the volume fractions of fluid A and returns the unit normal and line constant
!associated with the location and orientation of the material interface
subroutine hy_uhd_constructInterface(dataMultiD, PLIC, del)

#include "Flash.h"
#include "UHD.h"
#if NDIM == 2
    use hy_uhd_VOFgeometry2D
#endif
#if NDIM == 1
    real, dimension(3,1,1), intent(IN) :: dataMultiD
#elif NDIM == 2
    real, dimension(3,3,1), intent(IN) :: dataMultiD
#elif NDIM == 3

#endif 
    real, dimension(MDIM), intent(IN) :: del
    real, dimension(2,NDIM), intent(OUT) :: PLIC
    real, dimension(3**NDIM) :: data1D
    integer :: i, j, k, s

#if NDIM == 2
    real, dimension(2,4) :: verts
#endif
    real :: nx, ny, nz, n2, dydx, dzdx
    dydx = 1.
    dzdx = 1.
#if NDIM > 1
    dydx = del(DIR_Y)/del(DIR_X)
#endif

    !TODO: Implement subroutines to do the reconstructions in 2D & 3D
#if NDIM == 1
    PLIC(1,DIR_X) = dataMultiD(3,1,1) - dataMultiD(1,1,1)
    PLIC(1,DIR_X) = PLIC(1,DIR_X)/max(abs(PLIC(1,DIR_X)), 1.e-12)
    if (PLIC(1,DIR_X) < 0.) then
      PLIC(2,DIR_X) = dataMultiD(2,1,1)
    else
      PLIC(2,DIR_X) = 1. - dataMultiD(2,1,1)
    endif
#elif NDIM == 2 
    ! we compute the interface normal using finite differences from the color function
    call calc_normal(datamultiD(:,:,1), nx, ny)

    PLIC(1,DIR_X) = nx!/n2
    PLIC(1,DIR_Y) = ny!/n2
    !the line constant is computed iteratively using Brent's method to match the line constant with the volume fraction
    verts(:,1) = (/-.5,-.5/)
    verts(:,2) = (/-.5, .5/)
    verts(:,3) = (/ .5, .5/)
    verts(:,4) = (/ .5,-.5/)
    verts(DIR_X,:) = verts(DIR_X,:)*del(DIR_X)
    verts(DIR_Y,:) = verts(DIR_Y,:)*del(DIR_Y)
    ! verts(DIR_Y,:) = del(DIR_Y)*verts(DIR_Y,:)/del(DIR_X)
    call sort_verts(verts,4)
    ! PLIC(1,DIR_X) = dataMultiD(3,2,1) - dataMultiD(1,2,1)
    ! PLIC(1,DIR_X) = PLIC(1,DIR_X)/max(abs(PLIC(1,DIR_X)), 1.e-12)
    ! PLIC(1,DIR_Y) = 0.
    PLIC(2,DIR_X) = cut_cell(PLIC(1,:), dataMultiD(2,2,1), verts)
    ! if (PLIC(1,DIR_X) < 0.) then
    !   PLIC(2,DIR_X) = dataMultiD(2,2,1)
    ! else
    !   PLIC(2,DIR_X) = 1. - dataMultiD(2,2,1)
    ! endif
    ! verts(1,3) = PLIC(2,1)
    ! verts(1,4) = PLIC(2,1)
    ! call sort_verts(verts,4)

#elif NDIM == 3

#endif

endsubroutine hy_uhd_constructInterface
