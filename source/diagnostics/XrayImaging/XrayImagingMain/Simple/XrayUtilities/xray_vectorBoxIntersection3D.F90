!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_vectorBoxIntersection3D
!!
!! NAME
!!
!!  xray_vectorBoxIntersection3D
!!
!! SYNOPSIS
!!
!!  call xray_vectorBoxIntersection3D (real    (in)  :: Dx, Dy, Dz,
!!                                     real    (in)  :: Ox, Oy, Oz,
!!                                     real    (in)  :: xmin, ymin, zmin,
!!                                     real    (in)  :: xmax, ymax, zmax,
!!                                     real    (in)  :: boxWallThickness,
!!                                     real    (out) :: Ix, Iy, Iz,
!!                                     logical (out) :: noIntersection)
!!
!! DESCRIPTION
!!
!!  This routine handles a problem of the following nature: given a box in 3D space, characterized
!!  by its min and max 3D coordinates, and a vector with direction vector (Dx,Dy,Dz) and origin at
!!  (Ox,Oy,Oz), find the intersection point (if any) of the box with the vector closest to the origin:
!!
!!
!!                       
!!                        \
!!                         \     +-----------+
!!                          \   /|          /|
!!                           \ / |         / |
!!                            /  |        /  |
!!                           +---|-------+   |     I = first box intersection point starting
!!                           |  \+-------|---+         from origin O moving along direction D 
!!                           |  /\       |  /
!!                           | /  \      | /       D = direction vector
!!                           |/    I     |/
!!                           +-----------+
!!                                   \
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
!!  'w' is a real parameter that can attain all possible values. Any intersection point I must
!!  have w >= 0. We must now see, if and where the box boundaries are crossed. For each box
!!  boundary we have very simple plane equations:
!!
!!                 box yz-faces  -->  plane equations: x = xmin and x = xmax
!!                 box xz-faces  -->  plane equations: y = ymin and y = ymax
!!                 box xy-faces  -->  plane equations: z = zmin and z = zmax
!!
!!  Lets assume we have a plane equation x = a. Then we find the 'w' value, such that Lx = a
!!  is on the plane. We obtain from the 3D line equation:
!!
!!                                 w = (a - Ox) / Dx
!!
!!  From this we get the corresponding Ly and Lz coordinates:
!!
!!                                 Ly = Oy + w * Dy
!!                                 Lz = Oz + w * Dz
!!
!!  Any w >= 0 values are acceptable for a specific plane crossing. If the 'w' value is ok, we
!!  have to check, if the point (Ly,Lz) is actually contained within the box yz-face. If yes,
!!  add this 'w' to the allowed w-list. To find the relevant 'w' we need to pick the smallest 'w'
!!  from the allowed w-list. If the list turns out to be empty, then we know that the vector will
!!  not intersect the box.
!!
!!  Together with the bounding box of the 3D box we also supply the box wall thickness, such
!!  that the true 3D box limitations for searching the intersection point are given by the bounding
!!  box by adding in each direction the box wall thickness. This is necessary to assure a proper
!!  intersection point, which otherwise might be missed due to computational rounding errors. The
!!  box wall thickness guards against such loss and needs to be only a minute fraction of the overall
!!  box dimensions. On exit from this routine however, the intersection point is given in terms
!!  of the original bounding box values.
!!
!!
!! ARGUMENTS
!!
!!  Dx               : x-coordinate of the direction vector
!!  Dy               : y-coordinate of the direction vector
!!  Dz               : z-coordinate of the direction vector
!!  Ox               : x-coordinate of the origin point
!!  Oy               : y-coordinate of the origin point
!!  Oz               : z-coordinate of the origin point
!!  xmin             : minimum x-coordinate of the box
!!  ymin             : minimum y-coordinate of the box
!!  zmin             : minimum z-coordinate of the box
!!  xmax             : maximum x-coordinate of the box
!!  ymax             : maximum y-coordinate of the box
!!  zmax             : maximum z-coordinate of the box
!!  boxWallThickness : computational margin to allow for proper intersection point search
!!  Ix               : x-coordinate of the vector/box intersection point
!!  Iy               : y-coordinate of the vector/box intersection point
!!  Iz               : z-coordinate of the vector/box intersection point
!!  noIntersection   : logical indicator for no intersection point found
!!
!! NOTES
!!
!!***

subroutine xray_vectorBoxIntersection3D (Dx, Dy, Dz,                     &
                                         Ox, Oy, Oz,                     &
                                         xmin, ymin, zmin,               &
                                         xmax, ymax, zmax,               &
                                         boxWallThickness,               &
                                                           Ix, Iy, Iz,   &
                                                           noIntersection)

  use Driver_interface,  ONLY : Driver_abortFlash
  use XrayImaging_data,  ONLY : xray_largestPositiveReal

  implicit none

  real,    intent (in)  :: Dx, Dy, Dz
  real,    intent (in)  :: Ox, Oy, Oz
  real,    intent (in)  :: xmin, ymin, zmin
  real,    intent (in)  :: xmax, ymax, zmax
  real,    intent (in)  :: boxWallThickness
  real,    intent (out) :: Ix, Iy, Iz
  logical, intent (out) :: noIntersection

  logical :: onBoxFace
  logical :: parallel2XYplane, parallel2XZplane, parallel2YZplane
  logical :: proceed

  real    :: DxInv, DyInv, DzInv
  real    :: Lx, Ly, Lz
  real    :: w, wtest
  real    :: xmaxSearch, ymaxSearch, zmaxSearch
  real    :: xminSearch, yminSearch, zminSearch
!
!
!     ...Safety check first.
!
!
  parallel2YZplane = (Dx == 0.0)
  parallel2XZplane = (Dy == 0.0)
  parallel2XYplane = (Dz == 0.0)

  if (parallel2YZplane .and. parallel2XZplane .and. parallel2XYplane) then
      call Driver_abortFlash ("xray_vectorBoxIntersection3D: No vector specified!")
  end if

  if ((xmin >= xmax) .or. (ymin >= ymax) .or. (zmin >= zmax)) then
      call Driver_abortFlash ("xray_vectorBoxIntersection3D: No box specified!")
  end if
!
!
!     ...Set the box dimensions to be used for the intersection point search.
!
!
  xmaxSearch = xmax + boxWallThickness
  xminSearch = xmin - boxWallThickness
  ymaxSearch = ymax + boxWallThickness
  yminSearch = ymin - boxWallThickness
  zmaxSearch = zmax + boxWallThickness
  zminSearch = zmin - boxWallThickness
!
!
!     ...Start the search for the smallest 'w' such that w > 0. Check first, if the vector intersects
!        any of the two boundary yz-faces of the box.
!
!
  noIntersection = .true.

  w = xray_largestPositiveReal

  if (.not. parallel2YZplane) then

       DxInv   = 1.0 / Dx
       wtest   = (xmin - Ox) * DxInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Ly = Oy + wtest * Dy
           Lz = Oz + wtest * Dz
           onBoxFace =      (Ly >= yminSearch) .and. (Ly <= ymaxSearch) &
                      .and. (Lz >= zminSearch) .and. (Lz <= zmaxSearch)
           if (onBoxFace) then
               w  = wtest
               Ix = xmin
               Iy = min (Ly, ymax)   !
               Iy = max (Iy, ymin)   !  force intersection point to
               Iz = min (Lz, zmax)   !  be within the bounding box
               Iz = max (Iz, zmin)   !
               noIntersection = .false.
           end if
       end if

       wtest   = (xmax - Ox) * DxInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Ly = Oy + wtest * Dy
           Lz = Oz + wtest * Dz
           onBoxFace =      (Ly >= yminSearch) .and. (Ly <= ymaxSearch) &
                      .and. (Lz >= zminSearch) .and. (Lz <= zmaxSearch)
           if (onBoxFace) then
               w = wtest
               Ix = xmax
               Iy = min (Ly, ymax)
               Iy = max (Iy, ymin)
               Iz = min (Lz, zmax)
               Iz = max (Iz, zmin)
               noIntersection = .false.
           end if
       end if

  end if
!
!
!     ...Next check, if the vector intersects any of the two boundary xz-faces of the box.
!
!
  if (.not. parallel2XZplane) then

       DyInv   = 1.0 / Dy
       wtest   = (ymin - Oy) * DyInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Lx = Ox + wtest * Dx
           Lz = Oz + wtest * Dz
           onBoxFace =      (Lx >= xminSearch) .and. (Lx <= xmaxSearch) &
                      .and. (Lz >= zminSearch) .and. (Lz <= zmaxSearch)
           if (onBoxFace) then
               w = wtest
               Iy = ymin
               Ix = min (Lx, xmax)
               Ix = max (Ix, xmin)
               Iz = min (Lz, zmax)
               Iz = max (Iz, zmin)
               noIntersection = .false.
           end if
       end if

       wtest   = (ymax - Oy) * DyInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Lx = Ox + wtest * Dx
           Lz = Oz + wtest * Dz
           onBoxFace =      (Lx >= xminSearch) .and. (Lx <= xmaxSearch) &
                      .and. (Lz >= zminSearch) .and. (Lz <= zmaxSearch)
           if (onBoxFace) then
               w = wtest
               Iy = ymax
               Ix = min (Lx, xmax)
               Ix = max (Ix, xmin)
               Iz = min (Lz, zmax)
               Iz = max (Iz, zmin)
               noIntersection = .false.
           end if
       end if

  end if
!
!
!     ...Finally, check, if the vector intersects any of the two boundary xy-faces of the box.
!
!
  if (.not. parallel2XYplane) then

       DzInv   = 1.0 / Dz
       wtest   = (zmin - Oz) * DzInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Lx = Ox + wtest * Dx
           Ly = Oy + wtest * Dy
           onBoxFace =      (Lx >= xminSearch) .and. (Lx <= xmaxSearch) &
                      .and. (Ly >= yminSearch) .and. (Ly <= ymaxSearch)
           if (onBoxFace) then
               w = wtest
               Iz = zmin
               Ix = min (Lx, xmax)
               Ix = max (Ix, xmin)
               Iy = min (Ly, ymax)
               Iy = max (Iy, ymin)
               noIntersection = .false.
           end if
       end if

       wtest   = (zmax - Oz) * DzInv
       proceed = (wtest > 0.0) .and. (wtest <= w)

       if (proceed) then
           Lx = Ox + wtest * Dx
           Ly = Oy + wtest * Dy
           onBoxFace =      (Lx >= xminSearch) .and. (Lx <= xmaxSearch) &
                      .and. (Ly >= yminSearch) .and. (Ly <= ymaxSearch)
           if (onBoxFace) then
               w = wtest
               Iz = zmax
               Ix = min (Lx, xmax)
               Ix = max (Ix, xmin)
               Iy = min (Ly, ymax)
               Iy = max (Iy, ymin)
               noIntersection = .false.
           end if
       end if

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine xray_vectorBoxIntersection3D
