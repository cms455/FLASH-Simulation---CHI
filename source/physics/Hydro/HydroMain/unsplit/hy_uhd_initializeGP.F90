subroutine hy_uhd_initializeGP(Zk, Wk, Pk)
  ! *************************************************************************
  ! * Main init for 1D dimension-by-dimension GP reconstructions
  ! * Here we will set up the one-time intializations of various
  ! * weights and vectors that are needed by GP
  ! *************************************************************************

  ! *************************************************************************
  ! * hy_gp_Zk[#stencil pts, #Riemann states, #ENO stencils]
  !      These are the reconstruction weights that
  !      that will give the GP-ENO reconstructions
  !      on each candidate stencil. Need to invert cov. kernel
  ! * hy_gp_Wk[#ENO stencils, #Riemann states]
  !      These are the optimal linear weights that give the
  !      (2R+1) order of accuracy in smooth regions. 
  ! * hy_gp_Pk[#ENO stencil pts, #eigenvectors]
  !      These are the eigenvectors of the covariance kernel
  !      weighted inversely by sqrt of eigenvalues. Are used
  !      for computing the -log(likelihood) as the smoothness indicators
  ! *************************************************************************

  use Hydro_data
  use Driver_interface, ONLY: Driver_abortFlash
  implicit none

#include "constants.h"
#include "UHD.h"
#include "Flash.h"

  !!---Arguments------------------------------------
  real, intent(INOUT), dimension(hy_gp_radius+1,2,hy_gp_radius+1) :: Zk
  real, intent(INOUT), dimension(hy_gp_radius+1,2  ) :: Wk
  real, intent(INOUT), dimension(hy_gp_radius+1,hy_gp_radius+1  ) :: Pk
  !!------------------------------------------------
#ifdef FLASH_HYDRO_GP
  !!--quad precision
  integer, parameter :: qp = max(selected_real_kind(p=30), selected_real_kind(p=15))
  
  !!---Global GP Stencil----------------------------
  real, dimension(2*hy_gp_radius+1,2*hy_gp_radius+1) :: C, Cinv
  real, dimension(2*hy_gp_radius+1,2               ) :: T, Z, Z1
  real, dimension(2*hy_gp_radius+1                 ) ::  tempp, Cvec, Kv, Ks
  real(KIND=qp), dimension(2*hy_gp_radius+1        ) :: Stencil4
  real(KIND=qp) :: elldel
  !!------------------------------------------------

  !!---ENO GP stencils------------------------------
  real, dimension(hy_gp_radius+1,hy_gp_radius+1) :: Ck, Ckinv
  real, dimension(hy_gp_radius+1,             2) :: Tk
  real(KIND=qp), dimension(hy_gp_radius+1      ) :: Stencilk4
  !!------------------------------------------------

  !!---Optimal Linear Weights----------------------
  real, dimension(2*hy_gp_radius+2,hy_gp_radius+1) :: Mmat
  !!------------------------------------------------

  !!---Eigen system of covariance-------------------
  real, dimension(hy_gp_radius+1,hy_gp_radius+1) :: Kmat, Zvec, Wvec 
  real, dimension(hy_gp_radius+1               ) :: Fstr
  !!------------------------------------------------

  integer :: i, j, k, R, N, LR, ROW, COL, m, NGC

  if (hy_meshMe .eq. MASTER_PE) then
     print *, "[hy_uhd_initializeGP] QP for GP is: ", precision(elldel)
     if (precision(elldel) < 30) then
        print *, "[hy_uhd_initializeGP] WARNING: GP precision for Kernel&
             inversion is less than 30. This is not recommended for R>2."
     end if
#ifdef FLASH_USM_MHD
     NGC = NGUARD - 1
#else
     NGC = NGUARD
#endif
     if (NGC - 1 < hy_gp_radius) then
        call Driver_abortFlash('More guard cells are required to work with this choice of GP stencil radius')
     end if
  end if
  
  R = hy_gp_radius
  N = 2*R+1
  elldel = hy_gp_elldel

!!$  !Let's begin with the global stencil
  do i = 1, N
     stencil4(i) = REAL(i-R-1)
  end do
  !get the weights using quadruple precision calculations
  !and then truncate to double precision
  Z = weights_quad(stencil4, elldel)
!!$  !now we work on the ENO stencils
  N = R+1
  do k = 1, N !loop over stencils
     !make the stencil
     do i = 1, N
        stencilk4(i) = REAL( i-1 - R + k-1 )
     end do
     Zk(:,:,k) = weights_quad(stencilk4, elldel)
     
  end do      !loop over stencils
!!$
!!$  !now we solve least squares problem for the optimal linear weights
!!$  !See Eq. 31 & 32 of Reyes et al. Here we are going to take a zero mean function
  ROW = 2*R+1
  COL =   R+1

 
  !loop over Riemann states to reconstruct
  do LR = 1, 2              
     Mmat = 0.
     do k = 1, COL
        Mmat(k:k+R, k) = Zk(:,LR,k)
        !this constraint allows to use a non-zero mean function
        Mmat(2*R+2, k) = sum(Zk(:,LR,k))
     end do
    
     Wk(:, LR) = LSTSQR(Mmat, (/Z(:,LR), sum(Z(:,LR))/))
  end do

  
!!$  !Next to take care of is the eigensystem
  N=R+1
  do i = 1, N
     do j = 1, N
        Kmat(i,j) =      SE(REAL(i), REAL(j), hy_gp_sigdel)
          Ck(i,j) = intg_SE(REAL(i), REAL(j), hy_gp_sigdel)
     end do
  end do

  Ckinv = INVERT(Ck)
  !need the GP-weights that will convert cell-centered cell-avg vars
  !                                   to cell-centered ptwise   vars
  do i = 1, N
     do j = 1, N
        Fstr(j) = intg_PredSE(REAL(i), REAL(j), hy_gp_sigdel)
     end do
     Zvec(:,i) = MATMUL(Ckinv, Fstr)
  end do

  Wvec = EIGSYS(Kmat)
  !now we construct the P-vectors as in Eq.43 of Reyes et al
  do i = 1, N
     do j = 1, N
        !i for stencil point
        !j for eigenvector
        !Doesn't seem to be any advantage to converting volume-avg to ptwise
        !for the smoothness indicators when \sigma != \ell
        Pk(i,j) = Wvec(i,j)!dot_product(Wvec(:,j), Zvec(:,i))
     end do
  end do
  
  

contains
  !Returns eigensystem of a matrix scaled by sqrt(eigvals)

  function weights(A,b) result(z)
    real, dimension(:,:), intent(IN) :: A
    real, dimension(:)  , intent(IN) :: b
    real, dimension(size(A,1)) :: z
    
    real(KIND=qp), dimension(size(A,1)) :: x, r, rn, p, xmin, b4
    real(KIND=qp), dimension(size(A,1),size(A,2)) :: Amat

    integer, dimension(size(A,1)) :: IPIV
    
    integer :: N, LDA, INFO, count, maxCount, i, j
    real(KIND=qp) :: alpha, beta, eps, mineps, resid
    
    N = size(A,1)
    LDA = N
    Amat = A
    x = 0.
    b4 = b

    !initialize conjugate gradient
    count = 0
    maxCount = 100
    r = b4 - matmul(Amat, x)
    p = r
    mineps = 1.e10
    eps   = 1.e-30
    !begin iteration
    do while (.true.)
       count = count + 1
       alpha = dot_product(r,r)/dot_product(p,matmul(Amat,p))
       x = x + alpha*p
       rn = r - alpha*matmul(Amat,p)
       resid = sqrt(dot_product(rn,rn))
       if (resid < eps) then
!       if (.false.) then
          r = rn
          exit
       elseif (count > maxCount) then
          !x = xmin
          exit
       else
          if (resid < mineps) then
             mineps = resid
             xmin = x
          end if
          beta = dot_product(rn,rn)/dot_product(r,r)
          r = rn
          p = rn + beta*p
       end if
    end do
    z = x
    
    return
  end function weights
  
  function EIGSYS(A) result(V)
    real, dimension(   :  , :), intent(IN) :: A

    real, dimension(size(A,1)          ) :: W
    real, dimension(size(A,1),size(A,2)) :: V
    real, dimension(size(A,1)*66) :: work
    
    integer :: N, INFO, LDA, LWORK, i

    !external procedure defined in LAPACK
    external DSYEV

    N = size(A,1)
    V = A
    LDA = N
    LWORK = 66*N

    call DSYEV('V', 'L', N, V, LDA, W, work, LWORK, INFO)

    if (INFO .ne. 0.) then
       stop "Eigendecomposition failed"
    end if

    do i = 1, N
       V(:,i) = V(:,i)/SQRT(W(i))
    end do
    
    return
  end function EIGSYS

  ! Returns the least squares solution to Ax=b
  function LSTSQR(A, b) result(xvec)
    real, dimension(      :,:), intent(IN) :: A
    real, dimension(size(A,1)), intent(IN) :: b

    real, dimension(size(A,1),size(A,2)) :: Amat
    real, dimension(size(A,2)          ) :: xvec
    real, dimension(size(A,1)          ) :: bvec

    real, dimension(40*size(A,2)) :: work

    integer :: M, N, NRHS, LDA, LDB, LWORK, INFO

    !externally defined in LAPACK
    external DGELS
    
    M = size(A,1)
    N = size(A,2)
   
    NRHS  = 1
    LDB   = M
    LWORK = 40*N
!!$
!!$    !make copies of A & b so that they aren't overwritten by LAPACK
    Amat = A
    bvec = b

    call DGELS('N', M, N, NRHS, Amat, M, bvec, LDB, work, LWORK, INFO)
    info = 0
    if (info .ne. 0) then
       stop 'something wrong in least squares'
    end if

    xvec = bvec(1:N)
    
    return
  end function LSTSQR

  ! Returns the inverse of a matrix calculated by LU decomposition.
  function INVERT(A) result(A_inv)
    real, dimension(:        ,:        ), intent(in) :: A
    real, dimension(size(A,1),size(A,2))             :: A_inv

    real   , dimension(size(A,1)) :: work   ! work array for LAPACK
    integer, dimension(size(A,1)) :: ipiv   ! pivot indices
    
    integer :: n, info

    ! External procedures defined in LAPACK
    external DGETRF  
    external DGETRI

    ! Store A in A_inv to prevent it from being overwritten by LAPACK
    A_inv = A
    n = size(A,1)

    ! DGETRF computes an LU decomposition of a general M-by-N matrix A
    ! using partial pivoting with row interchanges.
    call DGETRF(n, n, A_inv, n, ipiv, info)

    if (info .ne. 0) then
       stop 'Matrix is numerically singular!'
    end if

    ! DGETRI computes the inverse of a matrix using the LU decomp
    ! computed by DGETRF.
    call DGETRI(n, A_inv, n, ipiv, work, n, info)

    if (info .ne. 0) then
       stop 'Matrix inversion failed!'
    end if
  end function INVERT

  !calculates the integrated kernel for the two points xk & xh
  !see Eq. 22 of Reyes et. al.
  function intg_SE(xk, xh, elldel) result(Ckh)
    !note that this assumes xk = xk/dx
    real, intent(IN) :: xk, xh, elldel

    real :: dkhn, dkhp, dkhm, Ckh

    dkhp = (xk - xh + 1.)/(SQRT(2.)*elldel)
    dkhn = (xk - xh     )/(SQRT(2.)*elldel)
    dkhm = (xk - xh - 1.)/(SQRT(2.)*elldel)
    
    Ckh =   SQRT(PI)*elldel*elldel*( &
                     (dkhp*ERF( dkhp     ) +        dkhm*ERF( dkhm     ) ) + &
         1./SQRT(PI)*(     EXP(-dkhp*dkhp) +             EXP(-dkhm*dkhm) ) - &
                  2.*(dkhn*ERF( dkhn     ) + 1./SQRT(PI)*EXP(-dkhn*dkhn) ) )

    return
  end function intg_SE

  !calculates the cross correlation between the points x* and xk
  !see Eq. 23 of Reyes et. al.
  function intg_PredSE(xs, xk, elldel) result(Tsk)
    !note that this assumes xk = xk/dx
    real, intent(IN) :: xs, xk, elldel

    real :: dksp, dksm, Tsk

    dksp = (xs - xk + 0.5)/(SQRT(2.)*elldel)
    dksm = (xs - xk - 0.5)/(SQRT(2.)*elldel)

    Tsk = SQRT(.5*PI)*elldel*( ERF(dksp) - ERF(dksm) )
    
    return
  end function intg_PredSE

  !Squared Exponential kernel
  function SE(x1, x2, sigdel) result(K12)
    real, intent(IN) :: x1, x2, sigdel
    real :: K12

    K12 = EXP(-(x1-x2)**2/(2.*(sigdel)**2))
    
    return
  end function SE

  !quadruple precision routines

  function weights_quad(stencil, elldel) result(z)
!    integer, parameter :: qp = max(selected_real_kind(p=30), selected_real_kind(p=15))
!!$    real(KIND=8), dimension(:,:), intent(IN) :: A
!!$    real(KIND=8), dimension(:)  , intent(IN) :: b
    real(KIND=qp), dimension(:), intent(IN) :: stencil
    real(KIND=qp)              , intent(IN) :: elldel

    real(KIND=qp), dimension(size(stencil,1)) :: x, r, rn, p, b
    real(KIND=qp), dimension(size(stencil,1),2) :: z
    real(KIND=qp), dimension(size(stencil,1),size(stencil,1)) :: Amat

    
    integer :: N, LDA, INFO, count, maxCount, i, j
    real(KIND=qp) :: alpha, beta, eps, resid, xs
    
    N = size(stencil,1)
    xs = 0.5
    do i = 1, N
       do j = 1, N
          Amat(i,j) = intg_SE4(stencil(i), stencil(j), elldel)
       end do
       b(i) = intg_PredSE4(xs, stencil(i), elldel)
    end do
    
    x = 0.

    !initialize conjugate gradient
    count = 0
    maxCount = 1000
    r = b - matmul(Amat, x)
    p = r
    eps   = 1.e-30
    !begin iteration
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
!!$    print *, count, resid
    z(:,2) = x
    z(:,1) = x(N:1:-1)

    
    
    return
  end function weights_quad


  function intg_SE4(xk, xh, elldel) result(Ckh)
    !note that this assumes xk = xk/dx
!    integer, parameter :: qp = max(selected_real_kind(p=30), selected_real_kind(p=15))
    real(KIND=qp), intent(IN) :: xk, xh, elldel

    real(KIND=qp) :: dkhn, dkhp, dkhm, Ckh

    dkhp = (xk - xh + 1.)/(SQRT(2.)*elldel)
    dkhn = (xk - xh     )/(SQRT(2.)*elldel)
    dkhm = (xk - xh - 1.)/(SQRT(2.)*elldel)
    
    Ckh =   SQRT(PI)*elldel*elldel*( &
                     (dkhp*ERF( dkhp     ) +        dkhm*ERF( dkhm     ) ) + &
         1./SQRT(PI)*(     EXP(-dkhp*dkhp) +             EXP(-dkhm*dkhm) ) - &
                  2.*(dkhn*ERF( dkhn     ) + 1./SQRT(PI)*EXP(-dkhn*dkhn) ) )

    return
  end function intg_SE4

  !calculates the cross correlation between the points x* and xk
  !see Eq. 23 of Reyes et. al.
  function intg_PredSE4(xs, xk, elldel) result(Tsk)
    !note that this assumes xk = xk/dx
    real(KIND=qp), intent(IN) :: xs, xk, elldel

    real(KIND=qp) :: dksp, dksm, Tsk

    dksp = (xs - xk + 0.5)/(SQRT(2.)*elldel)
    dksm = (xs - xk - 0.5)/(SQRT(2.)*elldel)

    Tsk = SQRT(.5*PI)*elldel*( ERF(dksp) - ERF(dksm) )
    
    return
  end function intg_PredSE4



#else
  call Driver_abortFlash('GP is not supported. setup FLASH with +supportGP')
#endif
end subroutine hy_uhd_initializeGP
