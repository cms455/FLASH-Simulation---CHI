!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_vectorTorusIntersection3D
!!
!! NAME
!!
!!  xray_vectorTorusIntersection3D
!!
!! SYNOPSIS
!!
!!  call xray_vectorTorusIntersection3D (real    (in)  :: Dx, Dy, Dz,
!!                                       real    (in)  :: Ox, Oy, Oz,
!!                                       real    (in)  :: rmin, rmax,
!!                                       real    (in)  :: zmin, zmax,
!!                                       real    (in)  :: torusWallThickness,
!!                                       logical (in)  :: excludeRminFace, excludeRmaxFace,
!!                                       logical (in)  :: excludeZminFace, excludeZmaxFace,
!!                                       integer (out) :: numberOfIntersections,
!!                                       real    (out) :: Ir (1:2),
!!                                       real    (out) :: Ix (1:2),
!!                                       real    (out) :: Iy (1:2),
!!                                       real    (out) :: Iz (1:2))
!!
!! DESCRIPTION
!!
!!  This routine handles a problem of the following nature: given a torus in 3D space with rectangular
!!  cross section (characterized by its radial and z-axis min and max 2D cylindrical coordinates),
!!  and a 3D vector with direction vector (Dx,Dy,Dz) and origin at (Ox,Oy,Oz), find the 3D cylindrical
!!  entry intersection point(s) (Ix,Iy,Iz) of the torus with the vector closest to the origin:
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
!!  If no such intersection point(s) is(are) found, the routine sets the number of intersections
!!  variable to 0. Up to two intersecion points are possible on the curved mantle, due to the curved
!!  nature of the torus, i.e. the 3D vector can have common overlap with two possible sections of
!!  the torus. The axial faces only lead to one intersection point at most.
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
!!  If the 'w' passes these checks, add this 'w' to the allowed w-list. There is a fundamental
!!  difference between the planar case and the curved case. For the planar case we can have the
!!  following situations:
!!
!!          Planer case: 1) both 'w' > 0 -> both planar surfaces are hit -> take smallest 'w'.
!!                       2)  one 'w' > 0 -> only one planar surface hit  -> take that 'w'
!!                       3)   no 'w' > 0 -> no planar surface is hit
!!
!!  For the curved case, there are many possible 'w' situations, but the simple rule is to
!!  take the smallest 'w' > 0 for rmax (because the vector always enters the closest rmax) and the
!!  largest 'w' > 0 for rmin (because the vector always enters the farthest rmin). This can give up
!!  to 2 intersection points, one for each rmax and rmin. If no 'w' > 0 are found, the curved surface
!!  (mantle) is not hit.
!!
!!  Together with the bounding values for the torus section we also supply the torus wall thickness,
!!  such that the true torus limitations for searching the intersection point(s) are given by the torus
!!  bounding values plus the torus wall thickness in each direction. This is necessary to assure
!!  proper intersection point(s), which otherwise might be missed due to computational rounding errors.
!!  The torus wall thickness guards against such loss and needs to be only a minute fraction of the
!!  overall torus section dimensions. On exit from this routine however, the intersection point(s) are
!!  given in terms of the original torus bounding values.
!!
!!  The routine also allows for ignoring intersection points that would lead to an entire torus vector
!!  overlap within one of the torus faces. This happens when the vector is parallel to these faces
!!  and the intersection point is right at that face. Each face can be addressed individually for
!!  such an exclusion.
!!
!! ARGUMENTS
!!
!!  Dx                    : x-coordinate of the direction vector
!!  Dy                    : y-coordinate of the direction vector
!!  Dz                    : z-coordinate of the direction vector
!!  Ox                    : x-coordinate of the origin point
!!  Oy                    : y-coordinate of the origin point
!!  Oz                    : z-coordinate of the origin point
!!  rmin                  : minimum r-coordinate of the torus mantle
!!  rmax                  : maximum r-coordinate of the torus mantle
!!  zmin                  : minimum z-coordinate of the torus axis
!!  zmax                  : maximum z-coordinate of the torus axis
!!  torusWallThickness    : computational margin to allow for proper intersection point search
!!  excludeRminFace       : exclude the torus rmin face for parallel torus face vector overlap?
!!  excludeRmaxFace       : exclude the torus rmax face for parallel torus face vector overlap?
!!  excludeZminFace       : exclude the torus zmin face for parallel torus face vector overlap?
!!  excludeZmaxFace       : exclude the torus zmax face for parallel torus face vector overlap?
!!  numberOfIntersections : number of intersection points found
!!  Ir                    : radial coordinate of the vector/torus intersection point(s)
!!  Ix                    : x-coordinate of the vector/torus intersection point(s)
!!  Iy                    : y-coordinate of the vector/torus intersection point(s)
!!  Iz                    : z-coordinate of the vector/torus intersection point(s)
!!
!! NOTES
!!
!!***

subroutine xray_vectorTorusIntersection3D (Dx, Dy, Dz,                                &
                                           Ox, Oy, Oz,                                &
                                           rmin, rmax,                                &
                                           zmin, zmax,                                &
                                           torusWallThickness,                        &
                                           excludeRminFace,                           &
                                           excludeRmaxFace,                           &
                                           excludeZminFace,                           &
                                           excludeZmaxFace,                           &
                                                               numberOfIntersections, &
                                                               Ir, Ix, Iy, Iz         )

  implicit none

  real,    intent (in)  :: Dx, Dy, Dz
  real,    intent (in)  :: Ox, Oy, Oz
  real,    intent (in)  :: rmin, rmax
  real,    intent (in)  :: zmin, zmax
  real,    intent (in)  :: torusWallThickness
  logical, intent (in)  :: excludeRminFace, excludeRmaxFace
  logical, intent (in)  :: excludeZminFace, excludeZmaxFace
  integer, intent (out) :: numberOfIntersections
  real,    intent (out) :: Ir (1:2)
  real,    intent (out) :: Ix (1:2)
  real,    intent (out) :: Iy (1:2)
  real,    intent (out) :: Iz (1:2)

  numberOfIntersections = 0

  Ir (1) = 0.0
  Ix (1) = 0.0
  Iy (1) = 0.0
  Iz (1) = 0.0
  Ir (2) = 0.0
  Ix (2) = 0.0
  Iy (2) = 0.0
  Iz (2) = 0.0

  return
end subroutine xray_vectorTorusIntersection3D
