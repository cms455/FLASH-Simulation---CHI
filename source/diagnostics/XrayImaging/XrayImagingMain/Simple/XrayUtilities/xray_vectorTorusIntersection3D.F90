!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_vectorTorusIntersection3D
!!
!! NAME
!!
!!  xray_vectorTorusIntersection3D
!!
!! SYNOPSIS
!!
!!  call xray_vectorTorusIntersection3D (real    (in)  :: Dx, Dy, Dz,
!!                                       real    (in)  :: Ox, Oy, Oz,
!!                                       real    (in)  :: rmin, zmin,
!!                                       real    (in)  :: rmax, zmax,
!!                                       real    (in)  :: torusWallThickness,
!!                                       real    (out) :: Ir, Ix, Iy, Iz,
!!                                       logical (out) :: noIntersection)
!!
!! DESCRIPTION
!!
!!  This routine handles a problem of the following nature: given a torus in 3D space with rectangular
!!  cross section (characterized by its radial and z-axis min and max 2D cylindrical coordinates),
!!  and a 3D vector with direction vector (Dx,Dy,Dz) and origin at (Ox,Oy,Oz), find the 3D cylindrical
!!  intersection point (Ix,Iy,Iz) of the torus with the vector closest to the origin:
!!
!!
!!                       
!!                        \
!!                         \     +-----------+        Box = Section of the torus, with 2 cylindrical
!!                          \   /|          /|              mantle faces (left,right) and 2 axial
!!                           \ / |         / |              faces (fore and background). Top and
!!                            /  |        /  |              bottom faces are torus internal.
!!                           +---|-------+   |     
!!                           |  \+-------|---+ zmax     I = first torus intersection point starting
!!                           |  /\       |  /               from origin O moving along direction D.
!!                           | /  I      | /                I can only be on the mantle or axial faces.
!!                           |/    \     |/
!!                           +-----------+ zmin         D = 3D direction vector
!!                          rmin     \  rmax
!!                                    \__
!!                            D ----> |\
!!                                      \
!!                                       O
!!
!!
!!  If no such intersection point is found, the routine sets the no intersection indicator
!!  equal to true.
!!
!!  Computational procedure:
!!
!!  The 3D line L containing the vector can be written following parametric equation:
!!
!!                                      L = O + w * D
!!
!!  'w' is a real parameter that can attain all possible values. Any intersection point 'I' must
!!  have w >= 0. We must now see, if and where the 2D torus boundaries are crossed. For each torus
!!  boundary we have the equations:
!!
!!           torus axial faces  -->  plane equations:  z = zmin and z = zmax
!!           torus mantles      -->  curved equations: x^2 + y^2 = rmin^2 and x^2 + y^2 = rmax^2
!!
!!  We have thus two kind of surface equations to deal with:
!!
!!  1) Plane equation z = a. We find the 'w' value, such that Lz = a is on the plane. We obtain
!!     from the 3D line equation:
!!
!!                                 w = (a - Oz) / Dz
!!
!!  2) Curved equation x^2 + y^2 = a. We find the 'w' value, such that Lx^2 + Ly^2 = a is on the
!!     circle. From the 3D line equation we get the following quadratic equation in w:
!!
!!           [(Dx)^2 + (Dy)^2] w^2 + 2[(Ox)(Dx) + (Oy)(Dy)] w + [(Ox)^2 + (Oy)^2 - a] = 0
!!
!!     with two possible solutions. Note the extra possibility of complex 'w', indicating a miss
!!     of the torus mantle.
!!
!!  Any w >= 0 values are acceptable for a specific surface crossing. If the 'w' value is ok, we
!!  have to check, if the crossing point is actually contained on the torus. Again we have here the
!!  two cases:
!!
!!  1) Planar case: We check if the point (Lx,Ly) is contained on the axial faces of the torus.
!!     The axial faces range is: rmin^2 <=(Lx)^2 + (Ly)^2 <= rmax^2.
!!
!!  2) Curved case: We check, if the point (Lz) is contained in the mantle range defining the
!!     curved torus surfaces. The mantle range is: zmin <= Lz <= zmax.
!!
!!  If the 'w' passes these checks, add this 'w' to the allowed w-list. To find the relevant 'w'
!!  we need to pick the smallest 'w' from the allowed w-list. If the list turns out to be empty,
!!  then we know that the vector will not intersect the torus.
!!
!!  Together with the bounding values for the torus section we also supply the torus wall thickness,
!!  such that the true torus limitations for searching the intersection point are given by the torus
!!  bounding values plus the torus wall thickness in each direction. This is necessary to assure
!!  a proper intersection point, which otherwise might be missed due to computational rounding errors.
!!  The torus wall thickness guards against such loss and needs to be only a minute fraction of the
!!  overall torus section dimensions. On exit from this routine however, the intersection point is
!!  given in terms of the original torus bounding values.
!!
!!
!! ARGUMENTS
!!
!!  Dx                 : x-coordinate of the direction vector
!!  Dy                 : y-coordinate of the direction vector
!!  Dz                 : z-coordinate of the direction vector
!!  Ox                 : x-coordinate of the origin point
!!  Oy                 : y-coordinate of the origin point
!!  Oz                 : z-coordinate of the origin point
!!  rmin               : minimum r-coordinate of the torus mantle
!!  zmin               : minimum z-coordinate of the torus axis
!!  rmax               : maximum r-coordinate of the torus mantle
!!  zmax               : maximum z-coordinate of the torus axis
!!  torusWallThickness : computational margin to allow for proper intersection point search
!!  Ir                 : radial coordinate of the vector/torus intersection point
!!  Ix                 : x-coordinate of the vector/torus intersection point
!!  Iy                 : y-coordinate of the vector/torus intersection point
!!  Iz                 : z-coordinate of the vector/torus intersection point
!!  noIntersection     : logical indicator for no intersection point found
!!
!! NOTES
!!
!!***

subroutine xray_vectorTorusIntersection3D (Dx, Dy, Dz,                         &
                                           Ox, Oy, Oz,                         &
                                           rmin, zmin,                         &
                                           rmax, zmax,                         &
                                           torusWallThickness,                 &
                                                               Ir, Ix, Iy, Iz, &
                                                               noIntersection  )

  use Driver_interface,  ONLY : Driver_abortFlash
  use Roots_interface,   ONLY : Roots_x2Polynomial
  use XrayImaging_data,  ONLY : xray_largestPositiveReal

  implicit none

  real,    intent (in)  :: Dx, Dy, Dz
  real,    intent (in)  :: Ox, Oy, Oz
  real,    intent (in)  :: rmin, zmin
  real,    intent (in)  :: rmax, zmax
  real,    intent (in)  :: torusWallThickness
  real,    intent (out) :: Ir, Ix, Iy, Iz
  logical, intent (out) :: noIntersection

  logical :: onTorusFace
  logical :: parallel2Zaxis, parallel2XYplane
  logical :: proceed

  integer :: n, nReal

  integer, parameter :: Re = 1

  real    :: a,b,c
  real    :: Dx2y2, DzInv
  real    :: Lx, Ly, Lz
  real    :: q0, q1
  real    :: rSquare, rRatio
  real    :: rminSearch, rmaxSearch, rminSearchSquare, rmaxSearchSquare
  real    :: rminSquare, rmaxSquare
  real    :: w, wtest
  real    :: zminSearch, zmaxSearch

  real    :: root (1:2,1:2)
!
!
!     ...Safety check first.
!
!
  Dx2y2 = Dx * Dx + Dy * Dy

  parallel2Zaxis   = (Dx2y2 == 0.0)
  parallel2XYplane = (Dz    == 0.0)

  if (parallel2Zaxis .and. parallel2XYplane) then
      call Driver_abortFlash ("xray_vectorTorusIntersection2D: No vector specified!")
  end if

  if ((rmin >= rmax) .or. (zmin >= zmax)) then
      call Driver_abortFlash ("xray_vectorTorusIntersection2D: No torus section specified!")
  end if
!
!
!     ...Set the search boundaries to be used for the intersection point search.
!        Define also some radial square constants.
!
!
  rminSearch = max (0.0, rmin - torusWallThickness)
  rmaxSearch = rmax + torusWallThickness
  zminSearch = zmin - torusWallThickness
  zmaxSearch = zmax + torusWallThickness

  rminSquare       = rmin * rmin
  rmaxSquare       = rmax * rmax
  rminSearchSquare = rminSearch * rminSearch
  rmaxSearchSquare = rmaxSearch * rmaxSearch
!
!
!     ...Start the search for the smallest 'w' such that w > 0. Check first, if the vector intersects
!        any of the two circular faces of the torus.
!
!
  noIntersection = .true.

  w = xray_largestPositiveReal

  if (.not. parallel2XYplane) then

       DzInv   = 1.0 / Dz
       wtest   = (zmin - Oz) * DzInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Lx = Ox + wtest * Dx
           Ly = Oy + wtest * Dy
           rSquare = Lx * Lx + Ly * Ly
           onTorusFace =  (rSquare >= rminSearchSquare) .and. (rSquare <= rmaxSearchSquare)

           if (onTorusFace) then
               w = wtest
               Ir = sqrt (rSquare)
               Ir = min (Ir, rmax)        ! force intersection point to be
               Ir = max (Ir, rmin)        ! within the torus radial bounds
               Iz = zmin
               noIntersection = .false.
           end if
       end if

       wtest   = (zmax - Oz) * DzInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Lx = Ox + wtest * Dx
           Ly = Oy + wtest * Dy
           rSquare = Lx * Lx + Ly * Ly
           onTorusFace =  (rSquare >= rminSearchSquare) .and. (rSquare <= rmaxSearchSquare)

           if (onTorusFace) then
               w = wtest
               Ir = sqrt (rSquare)
               Ir = min (Ir, rmax)        ! force intersection point to be
               Ir = max (Ir, rmin)        ! within the torus radial bounds
               Iz = zmax
               noIntersection = .false.
           end if
       end if

  end if
!
!
!     ...Next check, if the vector intersects the torus mantles.
!
!
  if (.not. parallel2Zaxis) then

       a = 1.0 / Dx2y2
       b = Ox * Dx + Oy * Dy
       c = Ox * Ox + Oy * Oy

       q1 = (b + b) * a
       q0 = (c - rminSquare) * a

       call Roots_x2Polynomial (q1,q0,  nReal,root)

       do n = 1,nReal
          wtest   = root (n,Re)
          proceed = (wtest > 0.0) .and. (wtest <= w)

          if (proceed) then
              Lz = Oz + wtest * Dz
              onTorusFace = (Lz >= zminSearch) .and. (Lz <= zmaxSearch)

              if (onTorusFace) then
                  w = wtest
                  Ir = rmin
                  Iz = min (Lz, zmax)
                  Iz = max (Iz, zmin)
                  noIntersection = .false.
              end if
          end if
       end do

       q0 = (c - rmaxSquare) * a

       call Roots_x2Polynomial (q1,q0,  nReal,root)

       do n = 1,nReal
          wtest   = root (n,Re)
          proceed = (wtest > 0.0) .and. (wtest <= w)

          if (proceed) then
              Lz = Oz + wtest * Dz
              onTorusFace = (Lz >= zminSearch) .and. (Lz <= zmaxSearch)

              if (onTorusFace) then
                  w = wtest
                  Ir = rmax
                  Iz = min (Lz, zmax)
                  Iz = max (Iz, zmin)
                  noIntersection = .false.
              end if
          end if
       end do

  end if
!
!
!     ...The final w value has been found. Calculate the remaining 3D cylindrical
!        coordinates and make sure they are within the radial bounds of the torus.
!
!
  if (noIntersection) return

  Ix = Ox + w * Dx
  Iy = Oy + w * Dy
  
  rSquare = Ix * Ix + Iy * Iy

  if (rSquare > rmaxSquare) then
      rRatio = rmax / sqrt (rSquare)
      Ix = rRatio * Ix
      Iy = rRatio * Iy
  else if (rSquare < rminSquare .and. rSquare > 0.0) then
      rRatio = rmin / sqrt (rSquare)
      Ix = rRatio * Ix
      Iy = rRatio * Iy
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine xray_vectorTorusIntersection3D
