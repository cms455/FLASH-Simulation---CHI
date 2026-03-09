
!!****if* source/physics/Hydro/HydroMain/unsplit/multiFluid/hy_uhd_VOFgeometry2D
!!
!! NAME
!!
!!  hy_uhd_VOFgeometry2D
!!
!!
!! SYNOPSIS
!!
!!  USE hy_uhd_VOFgeometry2D
!!
!!
!! ARGUMENTS
!!
!!
!! DESCRIPTION
!!
!!  This module contains the geometric toolbox routines needed for 2D VOF PLIC interface reconstruction
!!  This is all described in Rider & Kuthe 1998
!!
!!***


Module hy_uhd_VOFgeometry2D

  implicit none
  !small number used as a tolerence in the following functions/routines
  real :: smEps = 1.e-13

contains

  function line_const(n, x) result (rho)
      !given normal, n, and a point, x, that lies on the line returns
      ! the line constant, rho, ST n.x + rho = 0
      real ,dimension(2), intent(IN) :: n, x
      real :: rho
      rho = -dot_product(n, x)
  end function line_const

  subroutine solv_intr(n1, rho1, v1, v2, valid, IntrPt)
      ! solves for the point of intersection between the line given by n1.x +rho =0 and 
      ! the edge drawn between the vertices v1 & v2
      ! valid returns False if the line & edge are parallel or the intersection lies outside
      ! the line drawn between v1 & v2
      real, dimension(2), intent(IN) :: n1, v1, v2
      real, intent(IN) :: rho1
      logical, intent(OUT) :: valid
      real, dimension(2), intent(OUT) :: IntrPt

      real, dimension(2) :: n2
      real :: PxA, PxB, det, rho2
      real :: DotProd1, DotProd2

      !get line equation for edge
      n2(2) = v2(1)-v1(1)
      n2(1) = v1(2)-v2(2)
      rho2 = line_const(n2, v1)
      det = n1(1)*n2(2)-n1(2)*n2(1)
      !check for parallel
      if (abs(det) < smEps) then
        valid = .false.
        IntrPt = v1
      else 
        Intrpt(1) = n1(2)*rho2 - n2(2)*rho1
        IntrPt(2) = n2(1)*rho1 - n1(1)*rho2
        IntrPt = IntrPt/det

        !AR: I'm not sure what I was trying to do here...
        !We check for validity using the sign of the 2D cross product of IntrPt 
        !w/ the two vertices
        ! PxA = (IntrPt(2)-v1(2))*(v2(1)-v1(1)) - (IntrPt(1)-v1(1))*(v2(2)-v1(2))
        ! if (abs(PxA) > smEps) then
        !   valid = .false.
        !   return
        ! endif
        ! PxA = IntrPt(1)*v1(2) - IntrPt(2)*v1(1)
        ! PxB = IntrPt(1)*v2(2) - IntrPt(2)*v2(1)
        ! if (PxA*PxB .le. smEps) then
        !   valid = .true.
        !   return
        ! else
        !   valid = .false.
        !   return
        ! endif
        !

        ! construction guarantees that v1, v2 & IntrPt are collinear
        ! point is only valid if v1-----IntrPt-----v2
        !we need to check if Intrpt is between v1 & v2
        !first we check the sign of (v2-v1)\dot(IntrPt-v1)
        !this eliminates the case IntrPt-----v1----v2
        DotProd1 = dot_product(v2-v1,IntrPt-v1)
        if (DotProd1 < 0.) then
          valid = .false.
        else
          !now we check if DotProd1 is less than the square length between v1 & v2
          !this eliminates v1----v2-----IntrPt
          DotProd2 = dot_product(v2-v1,v2-v1)
          if (DotProd1 > DotProd2) then
            valid = .false.
          else
            valid = .true.
          endif

        endif
      endif
  end subroutine solv_intr

  subroutine poly_intr(n_lin, rho_lin, verts, Nvrts, int_pts)
      !given an interface (n_lin, rho_lin) this routine finds the points of intersection with the 
      ! polygon given by the vertices in verts
      ! int_pts can possibly return Nvrts number of valid intersection points. 
      ! realistically there can only be two points of intersection, but this flexibility 
      ! allows for some numerical difficulty when the line intersects one of the vertices
      ! in this case the intersection can be attributed to both edges
      ! The consequence is just an additional vertex used in the calculation of the area
      implicit none
      integer,                    intent(INOUT) :: Nvrts
      real   , dimension(2),        intent(IN ) :: n_lin
      real   ,                      intent(IN ) :: rho_lin
      real   , dimension(2, Nvrts), intent(IN ) :: verts
      real   , dimension(2, Nvrts), intent(OUT) :: int_pts

      integer :: i, ip1, Npts
      logical :: valid
      real, dimension(2) :: pt

      Npts = 0
      do i = 1, Nvrts
        ip1 = mod(i,Nvrts)+1
        call solv_intr(n_lin, rho_lin, verts(:,i), verts(:,ip1), valid, pt)
        if (valid) then
          Npts = Npts + 1
          int_pts(:,Npts) = pt
        end if
      end do
      Nvrts = Npts
  end subroutine poly_intr

  subroutine sort_verts(verts, Nverts)
      implicit none
      integer, intent(IN) :: Nverts
      real, dimension(2, Nverts), intent(INOUT) :: verts

      logical, dimension(Nverts) :: mask
      real, dimension(2, Nverts) :: sorted_verts
      real, dimension(Nverts) :: angles
      real :: xcent, ycent

      integer :: i
      integer, dimension(1) :: low_in
      if (Nverts < 1) return
      xcent = sum(verts(1,:))/real(Nverts)
      ycent = sum(verts(2,:))/real(Nverts)

      do i = 1, Nverts
        angles(i) = atan2(verts(2,i)-ycent, verts(1,i)-xcent)
      end do
      !using the signed angle of each vertex we sort the vertices to be CCW
      ! the number of vertices is not very large so I'm not using a very sophisticated sorting algorithm.
      ! this is a possible place to optimize in the future
      mask = .true.
      do i = 1, Nverts
        low_in = minloc(angles, mask)
        mask(low_in(1)) = .false.
        sorted_verts(:,i) = verts(:,low_in(1))
      end do
      verts = sorted_verts
  end subroutine sort_verts

  function in_fluid(n, rho, pt) result(fluidA)
      implicit none
      real, dimension(2), intent(IN) :: n, pt
      real, intent(IN) :: rho
      integer :: fluidA
      if (dot_product(n,pt)+rho > -smEps) then
        fluidA = 1
      else
        fluidA = 0
      endif
  end function in_fluid
  function poly_area(verts, Nverts) result(area)
      implicit none
      integer, intent(IN) :: Nverts
      real, dimension(2,Nverts), intent(IN) :: verts
      real :: area
      integer :: i, j
      area = 0.
      do i = 1, Nverts
        j = mod(i,Nverts)+1
        area = area + (verts(1,i)*verts(2,j)-verts(1,j)*verts(2,i))
      end do
      area = 0.5*area
  end function poly_area

  function calc_area(n, rho, verts, Nverts) result(area)
      !returns the area of the fluid in the Nvert sided polygon defined by the vertices in vert
      ! that is cut by the line given by n.x + rho = 0. Where the line normal, n, points towards the fluid
      implicit none
      real, dimension(2), intent(IN) :: n
      real, intent(IN) :: rho
      integer, intent(IN) :: Nverts
      real, dimension(2, Nverts), intent(IN) :: verts

      real :: area
      real, dimension(2, Nverts) :: int_pts
      integer :: Npts, Na, i, j
      integer, dimension(Nverts) :: vert_in
      real, dimension(2,Nverts*2) :: Averts

      !get points of intersection between cell and interface
      Npts = Nverts
      call poly_intr(n, rho, verts, Npts, int_pts)
      !on output Npts gives the # of intersection pts the routine finds
      !we now form the set of vertices that enclose the fluid A
      ! and sort them to compute the area
      do i = 1, Nverts
        ! 1 if in fluid 
        ! 0 else
        vert_in(i) = in_fluid(n, rho, verts(:,i))
      end do
      Na = sum(vert_in) + Npts
      ! allocate(Averts(2,Na))
      j = 0
      do i = 1, Nverts
        !add vertices of the input polygon if they are part of fluid A
        if (vert_in(i) > 0) then
          j = j + 1
          Averts(:,j) = verts(:,i)
        end if
      end do
      do i = 1, Npts
        Averts(:,j+i) = int_pts(:,i)
      end do
      call sort_verts(Averts, Na)
      !we now compute the area using the ordered pairs of vertices
      area = poly_area(Averts, Na)
      ! print *, 'calc_arae'
      ! print *, Na, area
      ! print *, 'area', Na
      ! do i = 1, Nverts
      !   print *, i, dot_product(n,verts(:,i))+rho, verts(:,i)
      ! enddo
      ! do i = 1, Na
      !   print *, i,Averts(:,i)
      ! enddo
      ! area = 0.
      ! do i = 1, Na
      !   j = mod(i,Na)+1
      !   area = area + Averts(1,i)*Averts(2,j) - Averts(1,j)*Averts(2,i)
      ! end do
      ! area = 0.5*area
      ! deallocate(Averts)
  end function calc_area

  function cut_cell(n, frac, verts) result(rho)
      !This function solves for the line constant rho for the linear interface's line equation:
      ! n.x + rho = 0
      ! The interface normal, n, points along the gradient of the color function and must satisfy that the
      ! area of the cut is frac of the total area of the cell bounded by the vertices in verts
      real, dimension(2), intent(IN) :: n
      real, intent(IN) :: frac
      real, dimension(2,4), intent(IN) :: verts

      real :: rho
      integer :: Nverts, i, j, maxIter
      real :: a, b, c, d, e, xm, s
      real :: fa, fb, fc, q, r, p
      real :: rhomin, rhomax, fmin, fmax, fTarg
      real :: minA, minB, tol1

      logical  :: dbg

      dbg = .false.
      ! if ((abs(frac-0.99731439979880765) < 1.e-14) .and. (abs(n(2)+0.99714789859244557) < 1.e-14)) dbg = .true.
      !we assume rectangular cells.
      Nverts = 4
      fmin = 1.e30
      fmax = 1.e30
      !fTarg is the target volume for the cut cell
      fTarg = 0.
      do i = 1, Nverts
        j = mod(i,Nverts)+1
        fTarg = fTarg + verts(1,i)*verts(2,j) - verts(1,j)*verts(2,i)
        ! print *, verts(:,i)
      end do
      fTarg = 0.5*frac*fTarg
      !we will use Brent's method to solve for the line constant that solves area-fTarg=0
      ! initialize Brent's method with pos/neg bounds by drawing the interface through the vertices of the cell
      do i =  1, Nverts
        rho = line_const(n, verts(:,i))
        A = calc_area(n, rho, verts, Nverts)
        if (dbg) print *, i, A-fTarg, rho, A, fTarg
        if (A < fTarg) then
          !lower bound
          if (abs(A - fTarg) < abs(fmin)) then
            fmin = A - fTarg
            rhomin = rho
          end if
        elseif (A > fTarg) then
          !upper bound
          if (A - fTarg < fmax) then
            fmax = A - fTarg
            rhomax = rho
          end if
        else
          return
        end if
      end do
      if (dbg) then
        print *, ''
        print *, rhomin, fmin
        print *, rhomax, fmax
        print *, ''
        stop
      endif
      a = rhomin
      b = rhomax
      c = a
      fa = fmin
      fb = fmax
      fc = fa

      !here is Brent's method iterations
      maxIter = 100
      ! if (dbg) print *,  b, fb
      do i = 1, maxIter
        if ((fb >0. .and. fc > 0.) .or. (fc < 0. .and. fb < 0.)) then
          c = a
          fc = fa
          e = b-a
          d = e
        end if
        if (abs(fc) < abs(fb)) then
          a = b
          b = c
          c = a
          fa = fb
          fb = fc
          fc = fa
        end if
        tol1 = 2.*3.e-8*abs(b)+0.5*smEps
        xm = 0.5*(c-b)
        if (dbg) print *, i, abs(xm), abs(fb)
        if ((abs(xm) < tol1) .or. (abs(fb) < smEps)) then
          ! either function is close to zero or bounds are roughly equal
          exit
        end if
        if ((abs(e) .ge. tol1) .and. (abs(fa) > abs(fb))) then
        ! if (.false.) then
          ! need bounds to be changing and for estimate to be getting better
          !take inverse quadratic for interpolating the root
          s = fb/fa
          if (a == c) then
            p = 2.*xm*s
            q = 1.-s
          else
            q = fa/fc
            r = fb/fc
            p=s*(2.*xm*q*(q-r)-(b-a)*(r-1.))
            q=(q-1.)*(r-1.)*(s-1.)
          end if
          if (p>0.) q=-q !this checks that we stay inside the bounds
          p = abs(p)
          minA = 3.*xm*q-abs(q*smEps)
          minB = abs(e*q)
          if (2.*p < min(minA,minB)) then
            e = d
            d = p/q
          else
            d = xm
            e = d
          endif
        else
          !fall back on bisection
          d = xm
          e = d
        end if
        a = b
        fa = fb
        if (abs(d) > tol1) then
          b = b + d
        else
          b = b + sign(tol1, xm)
        end if
        fb = calc_area(n,b,verts,Nverts) - fTarg
      end do
      ! if (abs(b + 1.*0.025) <  1.e-8) then
      if (.false.) then
        print *, rhomin, rhomax, b, n, 1.-frac
        do i =  1, Nverts
          rho = line_const(n, verts(:,i))
          A = calc_area(n, rho, verts, Nverts)
          !if (A < fTarg) then
          !  !lower bound
          !  if (A - fTarg < fmin) then
          !    fmin = A - fTarg
          !    rhomin = rho
          !  end if
          !elseif (A > fTarg) then
          !  !upper bound
          !  if (A - fTarg > fmax) then
          !    fmax = A - fTarg
          !    rhomax = rho
          !  end if
          !end if
          print *, A-fTarg, verts(:,i), A, rho
        end do
        ! print *, calc_area(n,5.0000000000000010E-002,verts,Nverts)-fTarg, n, fTarg
        print *, ''
      endif
      rho = b
      ! if (dbg) print *, b, n, dbg



  end function cut_cell
  subroutine calc_normal(stencil, nx, ny)
      !calculates 2D gradient of color function on stencil using the modified Young's method from 
      ! Rider & Kothe 1998
      real, dimension(3,3), intent(IN) :: stencil
      real,                 intent(OUT)  :: nx, ny
      
      real :: x, y, nmag
      real :: dxp, dxm, dxc
      real :: dyp, dym, dyc

      dxp = stencil(3,3) - stencil(1,3)
      dxc = stencil(3,2) - stencil(1,2)
      dxm = stencil(3,1) - stencil(1,1)
      nx = 1./3. * dxc + 1./12. *(dxp + dxm)

      dyp = stencil(3,3) - stencil(3,1)
      dyc = stencil(2,3) - stencil(2,1)
      dym = stencil(1,3) - stencil(1,1)
      ny = 1./3. * dyc + 1./12. *(dyp + dym)

  end subroutine calc_normal

  ! Returns the least squares solution to Ax=b
#ifdef FLASH_GP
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
#endif




end module hy_uhd_VOFgeometry2D
