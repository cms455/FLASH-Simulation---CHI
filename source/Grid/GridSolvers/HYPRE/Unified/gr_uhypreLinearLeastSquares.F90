!> This module has several helpful wrappers for 
module gr_uhypreLinearLeastSquares

  implicit none

  public linsqln, leastsquares
  private

contains



  !> This solves the constrained linear least squares problem
  !! Solve for x that satisfies Cx=d while minimizing (||Ax - b||)
  !! lapack has a function for this - but it assumes that A and B are full rank matrices
  !! An alternative approach can be done using a mix of QR decompositions and pseudo-inverses
  !! See bottom of page 5 of https://www.math.usm.edu/lambers/mat610/class0222.pdf
  subroutine linsqln(A, b, C, d, x, err)
    real, dimension(:,:), intent(in) :: A ! M things to minimize and N variables to solve for 
    real, dimension(:,:), intent(in) :: C ! P constraints on N variables
#define M size(A,1)
#define N size(A,2)
#define P size(C,1)
    real, dimension(M), intent(in) :: b   ! M things to minimize
    real, dimension(P), intent(in) :: d   ! constraints
    real, dimension(N), intent(out) :: x  ! Solution
    integer, intent(out) :: err          ! status
    real, dimension(N,N) :: Q ! Part of QR decomposition of C'
    real, dimension(N,P) :: R ! Part of QR decomposition of C'
    real, dimension(N,P) :: Q1 ! Part of Q
    real, dimension(N,N-P) :: Q2 ! Other part of Q
    real, dimension(P,P) :: R1   ! Non-zero part of R
    real, dimension(P) :: u     
    real, dimension(N) :: z
    real, dimension(M,N-P) :: A2
    real, dimension(N-P) :: v

#undef M
#undef N
#undef P
    integer :: P
    P=size(C,1)
    call getqr(transpose(C), Q, R, err)
    if (err /= 0) return
    Q1=Q(:,1:P)
    Q2=Q(:,P+1:)
    R1=R(1:P,:)

    call linsolve(transpose(R1),d,u, err)
    if (err /= 0) return
    z=matmul(Q1,u)
    A2=matmul(A,Q2)
    call lsq(A2,b-matmul(A,z), v, err)
    if (err /= 0) return
    x=z+matmul(Q2,v)        
  end subroutine linsqln


  !> Calculate QR decomposition of matrix A
  !! This destroys A in the process
  subroutine getqr(A, Q, R, err)
    real, dimension(:,:), intent(in) :: A
#define M size(A,1)    
#define N size(A,2)
    real, dimension(M,M), intent(out) :: Q
    real, dimension(M,N), intent(out) :: R
    integer, intent(out) :: err
    real, dimension(min(M,N)) :: tau
    real, dimension(20*M*N) :: work
#undef M
#undef N
    integer :: M, N
    integer :: i
    M=size(A,1)
    N=size(A,2)
    call dgeqrf(M,N,A,M,tau,work,size(work), err)
    if (err /= 0) return
    R=0
    do i=1,N
       R(1:i,i)=A(1:i,i)
    end do
    Q(1:M,1:N)=A
    call dorgqr(M,M,N,Q,M,tau,work,size(work),err)
  end subroutine getqr


  subroutine leastsquares(A,B,x,err)
    real, dimension(:,:), intent(in) :: A
#define M size(A,1)    
#define N size(A,2)
    real, dimension(M), intent(in) :: b
    real, dimension(N), intent(out) :: x
    integer, intent(out) :: err
    real, dimension(max(M,N)) :: bx
    integer, dimension(N) :: jpvt
    real, dimension(20*M*N) :: work
    real, dimension(M,N) :: Acopy
#undef M
#undef N
    integer :: M
    integer :: N
    integer :: rank
    Acopy=A
    call lsq(Acopy,B,x,err)
  end subroutine leastsquares


  !> Solves x that minimizes ||Ax-b||
  !! This destroys A in the process
  subroutine lsq(A,b,x,err)
    real, dimension(:,:), intent(inout) :: A
#define M size(A,1)    
#define N size(A,2)
    real, dimension(M), intent(in) :: b
    real, dimension(N), intent(out) :: x
    integer, intent(out) :: err
    real, dimension(max(M,N)) :: bx
    integer, dimension(N) :: jpvt
    real, dimension(20*M*N) :: work
#undef M
#undef N
    integer :: M
    integer :: N
    integer :: rank
    M=size(A,1)
    N=size(A,2)
    bx(1:M)=b
    jpvt=0
    call dgelsy(M,N,1,A,M,bx,size(bx,1),jpvt,1e-3,rank,work,size(work),err)
    if (err /= 0) return
    x=bx(1:N)
  end subroutine lsq


  !> Solve Ax = b
  !! This destroys A in the process
  subroutine linsolve(A,b,x, err)
    real, dimension(:,:), intent(in) :: A
    real, dimension(size(A,1)), intent(in) :: b
    real, dimension(size(A,1)), intent(out) :: x
    integer, intent(out) :: err
    integer, dimension(size(A,1)) :: ipiv
    integer :: N
    N=size(A,1)
    x=b
    call dgesv(N,1,A,N,ipiv,x,n,err)
  end subroutine linsolve


end module gr_uhypreLinearLeastSquares
