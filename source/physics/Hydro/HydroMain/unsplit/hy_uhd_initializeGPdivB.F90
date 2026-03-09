subroutine hy_uhd_initializeGPdivB(Z)
  ! *************************************************************************
  ! * Main init for 2D GP local divergence filtering of magnetic fields
  ! * Here we will set up the one-time intializations of various
  ! * weights and vectors that are needed by GP
  ! *************************************************************************

  ! *************************************************************************
  ! * hy_gpDF_Z[NDIM, #stencil points]
  !      These are the GP weights that take in the cell-centered magnetic fields 
  !      and filter out the parts that are not divergence-free
  !      
  ! *************************************************************************

  use Hydro_data
  use Driver_interface, ONLY: Driver_abortFlash
  implicit none

#include "constants.h"
#include "UHD.h"
#include "Flash.h"

  
  !!---Arguments------------------------------------
  real, intent(INOUT), dimension(hy_gpDF_Npts*NDIM,NDIM) :: Z
  !!------------------------------------------------
#ifdef FLASH_GP_MHD
  !!--quad precision
  integer, parameter :: qp = max(selected_real_kind(p=30), selected_real_kind(p=15))
  
  real(KIND=qp), dimension(NDIM,hy_gpDF_Npts) :: stencil4
  real(KIND=qp), dimension(hy_gpDF_Npts*NDIM,NDIM) :: z4
  real(KIND=qp) :: elldel4, eps4

  integer :: i


  elldel4 = hy_gpDF_eldel
  eps4    = hy_gpDF_eps
  print *, 'GP-DF pars: ' , elldel4, eps4

  if (hy_meshMe .eq. MASTER_PE) then
     print *, "[hy_uhd_initializeGPdivB] QP for GP-divB is: ", precision(elldel4)
     if (precision(elldel4) < 30) then
        print *, "[hy_uhd_initializeGPdivB] WARNING: GP precision for Kernel&
             inversion is less than 30. This is not recommended for R>2."
     end if
  end if
  
   !currently only support 2D
    if (NDIM .ne. 2) then
       call Driver_abortFlash('GP-divB filtering only supported for 2D')
    end if

    

    
    !build stencil explicitly
    !really this should all be written for 3D w/ k-indices all 0
    !this would make the filtering step much more transparent
    !but I'll do this when I get there.
    !should only need to change the kernel things to take a 3-D stencil
    if (NDIM == 2) then
       if (hy_gpDF_Npts == 4) then
          !stencil4(:,1) = (/ 0., 0./)
          stencil4(:,1) = (/ 1., 0./)
          stencil4(:,2) = (/-1., 0./)
          stencil4(:,3) = (/ 0., 1./)
          stencil4(:,4) = (/ 0.,-1./)
       else
          stencil4(:,1) = (/ 0., 0./)
          stencil4(:,2) = (/ 1., 0./)
          stencil4(:,3) = (/-1., 0./)
          stencil4(:,4) = (/ 0., 1./)
          stencil4(:,5) = (/ 0.,-1./)
       end if

       

       !let's add some more points to the stencil
       if (hy_gpDF_Npts .ge. 9) then
          stencil4(:,6) = (/ 1., 1./)
          stencil4(:,7) = (/-1., 1./)
          stencil4(:,8) = (/ 1.,-1./)
          stencil4(:,9) = (/-1.,-1./)

          if (hy_gpDF_Npts .ge. 13) then
             stencil4(:,10) = (/ 2., 0./)
             stencil4(:,11) = (/-2., 0./)
             stencil4(:,12) = (/ 0., 2./)
             stencil4(:,13) = (/ 0.,-2./)
          end if
          if (hy_gpDF_Npts .ge. 21) then
             stencil4(:,14) = (/ 2., 1./)
             stencil4(:,15) = (/ 2.,-1./)
             stencil4(:,16) = (/ 1., 2./)
             stencil4(:,17) = (/-1., 2./)
             stencil4(:,18) = (/-2., 1./)
             stencil4(:,19) = (/-2., -1./)
             stencil4(:,20) = (/ 1.,-2./)
             stencil4(:,21) = (/-1.,-2./)
          end if
       end if
    end if

    !calculate weights using quad precision, but truncate result to dbl
    Z = weights_quad(stencil4, elldel4, eps4)
    hy_gpDF_stencil = INT(stencil4)
    
    
return
contains

  function weights_quad(stencil, elldel, DFeps) result(z4)

    real(KIND=qp), dimension(:,:), intent(IN) :: stencil
    real(KIND=qp)                , intent(IN) :: elldel, DFeps

    real(KIND=qp), dimension(size(stencil,2)*NDIM) :: x, r, rn, p
    real(KIND=qp), dimension(size(stencil,2)*NDIM,NDIM) :: z4, b
    real(KIND=qp), dimension(size(stencil,2)*NDIM,size(stencil,2)*NDIM) :: Amat

    
    integer :: N, LDA, INFO, count, maxCount, i, j, dim
    real(KIND=qp) :: alpha, beta, eps, resid, xs
    real(KIND=qp), dimension(NDIM) :: cntrpt

    
    N = size(stencil,2)
    cntrpt = (/ 0., 0./)

    do i = 1, N
       do j = 1, N
          Amat(i*NDIM-NDIM+1:i*NDIM,j*NDIM-NDIM+1:j*NDIM) = (1. - DFeps)*DF_SE(stencil(:,i), stencil(:,j), elldel) &
               +       DFeps *CF_SE(stencil(:,i), stencil(:,j), elldel)
       end do
    end do

    
    do i = 1, N
       b(i*NDIM-NDIM+1:i*NDIM,:) = (1.-DFeps)*DF_SE(cntrpt, stencil(:,i), elldel)
    end do

    z4 = 0.
    x = 0.
!***! need to do some adjustments here for the multiple vector spatial dimensions of mag. field
    !initialize conjugate gradient
    do dim = DIR_X, NDIM
       count = 0
       maxCount = 1000
       r = b(:,dim) - matmul(Amat, x)
       p = r
       eps   = 1.e-30
!!$       !begin iteration
       do while (.true.)
          count = count + 1
          alpha = dot_product(r,r)/dot_product(p,matmul(Amat,p))
          x = x + alpha*p
          rn = r - alpha*matmul(Amat,p)
          resid = sqrt(dot_product(rn,rn))
          if (resid < eps) then
             r = rn
             exit
          elseif (count > maxCount) then
             exit
          else
             beta = dot_product(rn,rn)/dot_product(r,r)
             r = rn
             p = rn + beta*p
          end if
       end do

       z4(:,dim) = x
    end do

!!$    z(:,2) = x
!!$    z(:,1) = x(N:1:-1)
    
    return
  end function weights_quad


!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!  covariance kernels!!!

  
  function SEMD(x,y,eldel) result(k)
    real(KIND=qp), intent(IN ), dimension(NDIM) :: x, y
    real(KIND=qp), intent(IN )                  :: eldel

    real(KIND=qp) :: k
    integer :: dim

    k = 1.
    do dim = DIR_X, NDIM
       k = k*EXP(0.5*((x(dim)-y(dim))/eldel)**2)
    end do

    return
  end function SEMD

  function df_SE(x,y,eldel) result(C)
    real(KIND=qp), dimension(NDIM), intent(IN) :: x, y
    real(KIND=qp),                  intent(IN) :: eldel
    real(KIND=qp), dimension(NDIM,NDIM) :: C
    real(KIND=qp), dimension(NDIM) :: delx

    integer :: i,j

    C = 0.
    delx = x - y
    
    do i = 1, NDIM
       do j = 1, NDIM
          C(i,j) = delx(i)*delx(j)/(eldel*eldel) 
       end do
       C(i,i) = C(i,i) + REAL(NDIM)-1. - dot_product(delx,delx)/eldel**2!dot_product(eldel,eldel)
    end do
    C = C*SEMD(x,y,eldel)
!!$    print *, x(:), y(:)
!!$    do i = 1, NDIM
!!$       print *, C(:,i)
!!$    end do
!!$    print *,
  end function df_SE

  function cf_SE(x,y,eldel) result(C)
    real(KIND=qp), dimension(NDIM), intent(IN) :: x, y
    real(KIND=qp),                  intent(IN) :: eldel
    real(KIND=qp), dimension(NDIM,NDIM) :: C
    real(KIND=qp), dimension(NDIM) :: delx

    integer :: i,j

    C = 0.
    delx = x - y
    
    do i = 1, NDIM
       do j = 1, NDIM
          C(i,j) = -delx(i)*delx(j)/(eldel*eldel) 
       end do
       C(i,i) = C(i,i) + 1.
    end do
    C = C*SEMD(x,y,eldel)
  end function cf_SE
#else
  return
#endif
end subroutine hy_uhd_initializeGPdivB
