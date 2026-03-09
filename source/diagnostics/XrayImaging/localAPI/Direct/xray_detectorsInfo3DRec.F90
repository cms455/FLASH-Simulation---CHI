!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_detectorsInfo3DRec
!!
!! NAME
!!
!!  xray_detectorsInfo3DRec
!!
!! SYNOPSIS
!!
!!  call xray_detectorsInfo3DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the X-ray detectors placed in 3D rectangular (cartesian)
!!  space. In here all detector information is generated that can be generated at initialization.
!!  Currently it contains the following:
!!
!!         1) Calculate 1/2 and inverse of side length (for efficiency purposes) and
!!            the pixel width. Set the initial number of unprocessed X-rays.
!!
!!         2) Calculate the normal vector (if detector is aligned wrt to the X-ray origin).
!!
!!         3) Calculate the unit normal vector.
!!
!!         4) Calculate two orthogonal (x,y) axis unit vectors within the square screen
!!            plane of each detector, which will serve as a 2D cartesian local basis for
!!            the screen, located at the screen center.
!!
!!         5) Calculate the global coordinates of the four corners of each detector. The
!!            corners are labeled according to the direction they are located within the
!!            axis unit vectors when looking along the unit normal vector:
!!
!!                 right / left  label -> [+1,-1] direction of x-axis unit vectors
!!                 upper / lower label -> [+1,-1] direction of y-axis unit vectors
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!***

subroutine xray_detectorsInfo3DRec ()

  implicit none

  return
end subroutine xray_detectorsInfo3DRec
