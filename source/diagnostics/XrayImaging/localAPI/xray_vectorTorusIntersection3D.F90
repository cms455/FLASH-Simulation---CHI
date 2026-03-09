!!****if* source/diagnostics/XrayImaging/localAPI/xray_vectorTorusIntersection3D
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

  implicit none

  real,    intent (in)  :: Dx, Dy, Dz
  real,    intent (in)  :: Ox, Oy, Oz
  real,    intent (in)  :: rmin, zmin
  real,    intent (in)  :: rmax, zmax
  real,    intent (in)  :: torusWallThickness
  real,    intent (out) :: Ir, Ix, Iy, Iz
  logical, intent (out) :: noIntersection

  Ir = 0.0
  Ix = 0.0
  Iy = 0.0
  Iz = 0.0

  noIntersection = .false.

  return
end subroutine xray_vectorTorusIntersection3D
