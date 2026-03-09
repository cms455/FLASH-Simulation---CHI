      program sphereDetectors

      implicit none

      logical excludePoles

      integer i,j,n,m
      integer ibeg, iend
      integer nPascal, nTheta, nDet

      real*16 :: cx, cy, cz
      real*16 :: deltaPhi, deltaTheta
      real*16 :: phi, theta
      real*16 :: pi
      real*16 :: r, rDet
      real*16 :: sinTheta, cosTheta, sinPhi, cosPhi

      real*16, allocatable :: x(:),y(:),z(:)
      integer, allocatable :: nPhi(:)

      write (*,*) ' center x,y,z-coordinates ? '
      read  (*,*) cx,cy,cz
      write (*,*) ' radius of sphere ? '
      read  (*,*) r
      write (*,*) ' Pascal depth (must be > 1) ? '
      read  (*,*) nPascal
      write (*,*) ' Exclude poles (t or f)? '
      read  (*,*) excludePoles

      nTheta = 2 * (nPascal - 1)

      allocate (nPhi (0:nTheta))

      nPhi (0) = 1
      do i = 1, nPascal - 1
         nPhi (i)          = 4 * i
         nPhi (nTheta - i) = 4 * i
      end do
      nPhi (nTheta) = 1

      if (excludePoles) then
          ibeg = 1
          iend = nTheta - 1
      else
          ibeg = 0
          iend = nTheta
      end if

      nDet = 0
      do i = ibeg, iend
         nDet = nDet + nPhi (i)    ! nDet should be = [2(nPascal-1)]^2 if no poles are wanted and +2 for poles
      end do

      rDet = 2 * r / sqrt (real (nDet,16))

      allocate (x (1:nDet))
      allocate (y (1:nDet))
      allocate (z (1:nDet))

      pi  = acos (-1.0q0)

      deltaTheta = pi / real (nTheta,16)

      write (*,*) ' ----------------------------------------------------- '
      write (*,*) ' deltaTheta (degrees) = ',deltaTheta * (180.q0 / pi)
      write (*,*) ' deltaTheta (circleR) = ',deltaTheta * r
      write (*,*) ' ----------------------------------------------------- '

      n = 0

      do i = ibeg, iend
         theta = i * deltaTheta
         sinTheta = sin (theta)
         cosTheta = cos (theta)
         deltaPhi = 2 * pi / real (nPhi (i),16)

         write (*,*) ' deltaPhi (circleR) = ',deltaPhi * sinTheta * r

         do j = 0, nPhi (i) - 1
            phi = j * deltaPhi
            sinPhi = sin (phi)
            cosPhi = cos (phi)

            n = n + 1
         
            z (n) = r * sinTheta * cosPhi + cz
            x (n) = r * sinTheta * sinPhi + cx
            y (n) = r * cosTheta          + cy

         end do
      end do

      if (n /= nDet) then
          write (*,*) ' ----------------------------------------------------- '
          write (*,*) ' Number of detectors / sphere points mismatch !'
      end if

      write (*,*) ' ----------------------------------------------------- '
      write (*,'(a,i4)') 'thsc_numberOfDetectors = ',nDet
      write (*,*) ' ----------------------------------------------------- '

      do n = 1,nDet

         if (n < 10) then

             write (*,'(a,i1,a,i1)'     ) 'thsc_detectorLaserBeamNumber_',n,'    = ',1
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorLensSAMajor_',n,'        = ',rDet
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorLensX_',n,'              = ',x(n)
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorLensY_',n,'              = ',y(n)
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorLensZ_',n,'              = ',z(n)
             write (*,'(a,i1,a)'        ) 'thsc_detectorNoRayPowerLoss_',n,'     = .true.'
             write (*,'(a,i1,a,i1)'     ) 'thsc_detectorNumberOfRays_',n,'       = ',1
             write (*,'(a,i1,a,i8)'     ) 'thsc_detectorNumberOfSpecPoints_',n,' = ',100001
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorSAMajorTorsAngle_',n,'   = ',0.0d0
             write (*,'(a,i1,a)'        ) 'thsc_detectorSAMajorTorsAxis_',n,'    = "y"'
             write (*,'(a,i1,a)'        ) 'thsc_detectorScreenSpectralFlux_',n,' = .false.'
             write (*,'(a,i1,a)'        ) 'thsc_detectorScreenWavelengths_',n,'  = .true.'
             write (*,'(a,i1,a)'        ) 'thsc_detectorSkipTimeResolve_',n,'    = .true.'
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorTargetSAMajor_',n,'      = ',0.01d0
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorTargetSAMinor_',n,'      = ',0.01d0
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorTargetX_',n,'            = ',cx
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorTargetY_',n,'            = ',cy
             write (*,'(a,i1,a,es26.16)') 'thsc_detectorTargetZ_',n,'            = ',cz
             write (*,'(a,i1,a,i3)'     ) 'thsc_detectorWavelengthMax_',n,'      = ',600
             write (*,'(a,i1,a,i3)'     ) 'thsc_detectorWavelengthMin_',n,'      = ',400
             write (*,*) ' '

         else if (n < 100) then

             write (*,'(a,i2,a,i1)'     ) 'thsc_detectorLaserBeamNumber_',n,'    = ',1
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorLensSAMajor_',n,'        = ',rDet
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorLensX_',n,'              = ',x(n)
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorLensY_',n,'              = ',y(n)
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorLensZ_',n,'              = ',z(n)
             write (*,'(a,i2,a)'        ) 'thsc_detectorNoRayPowerLoss_',n,'     = .true.'
             write (*,'(a,i2,a,i1)'     ) 'thsc_detectorNumberOfRays_',n,'       = ',1
             write (*,'(a,i2,a,i8)'     ) 'thsc_detectorNumberOfSpecPoints_',n,' = ',100001
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorSAMajorTorsAngle_',n,'   = ',0.0d0
             write (*,'(a,i2,a)'        ) 'thsc_detectorSAMajorTorsAxis_',n,'    = "y"'
             write (*,'(a,i2,a)'        ) 'thsc_detectorScreenSpectralFlux_',n,' = .false.'
             write (*,'(a,i2,a)'        ) 'thsc_detectorScreenWavelengths_',n,'  = .true.'
             write (*,'(a,i2,a)'        ) 'thsc_detectorSkipTimeResolve_',n,'    = .true.'
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorTargetSAMajor_',n,'      = ',0.01d0
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorTargetSAMinor_',n,'      = ',0.01d0
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorTargetX_',n,'            = ',cx
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorTargetY_',n,'            = ',cy
             write (*,'(a,i2,a,es26.16)') 'thsc_detectorTargetZ_',n,'            = ',cz
             write (*,'(a,i2,a,i3)'     ) 'thsc_detectorWavelengthMax_',n,'      = ',600
             write (*,'(a,i2,a,i3)'     ) 'thsc_detectorWavelengthMin_',n,'      = ',400
             write (*,*) ' '

         else if (n < 1000) then

             write (*,'(a,i3,a,i1)'     ) 'thsc_detectorLaserBeamNumber_',n,'    = ',1
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorLensSAMajor_',n,'        = ',rDet
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorLensX_',n,'              = ',x(n)
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorLensY_',n,'              = ',y(n)
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorLensZ_',n,'              = ',z(n)
             write (*,'(a,i3,a)'        ) 'thsc_detectorNoRayPowerLoss_',n,'     = .true.'
             write (*,'(a,i3,a,i1)'     ) 'thsc_detectorNumberOfRays_',n,'       = ',1
             write (*,'(a,i3,a,i8)'     ) 'thsc_detectorNumberOfSpecPoints_',n,' = ',100001
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorSAMajorTorsAngle_',n,'   = ',0.0d0
             write (*,'(a,i3,a)'        ) 'thsc_detectorSAMajorTorsAxis_',n,'    = "y"'
             write (*,'(a,i3,a)'        ) 'thsc_detectorScreenSpectralFlux_',n,' = .false.'
             write (*,'(a,i3,a)'        ) 'thsc_detectorScreenWavelengths_',n,'  = .true.'
             write (*,'(a,i3,a)'        ) 'thsc_detectorSkipTimeResolve_',n,'    = .true.'
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorTargetSAMajor_',n,'      = ',0.01d0
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorTargetSAMinor_',n,'      = ',0.01d0
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorTargetX_',n,'            = ',cx
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorTargetY_',n,'            = ',cy
             write (*,'(a,i3,a,es26.16)') 'thsc_detectorTargetZ_',n,'            = ',cz
             write (*,'(a,i3,a,i3)'     ) 'thsc_detectorWavelengthMax_',n,'      = ',600
             write (*,'(a,i3,a,i3)'     ) 'thsc_detectorWavelengthMin_',n,'      = ',400
             write (*,*) ' '

         else if (n < 10000) then

             write (*,'(a,i4,a,i1)'     ) 'thsc_detectorLaserBeamNumber_',n,'    = ',1
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorLensSAMajor_',n,'        = ',rDet
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorLensX_',n,'              = ',x(n)
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorLensY_',n,'              = ',y(n)
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorLensZ_',n,'              = ',z(n)
             write (*,'(a,i4,a)'        ) 'thsc_detectorNoRayPowerLoss_',n,'     = .true.'
             write (*,'(a,i4,a,i1)'     ) 'thsc_detectorNumberOfRays_',n,'       = ',1
             write (*,'(a,i4,a,i8)'     ) 'thsc_detectorNumberOfSpecPoints_',n,' = ',100001
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorSAMajorTorsAngle_',n,'   = ',0.0d0
             write (*,'(a,i4,a)'        ) 'thsc_detectorSAMajorTorsAxis_',n,'    = "y"'
             write (*,'(a,i4,a)'        ) 'thsc_detectorScreenSpectralFlux_',n,' = .false.'
             write (*,'(a,i4,a)'        ) 'thsc_detectorScreenWavelengths_',n,'  = .true.'
             write (*,'(a,i4,a)'        ) 'thsc_detectorSkipTimeResolve_',n,'    = .true.'
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorTargetSAMajor_',n,'      = ',0.01d0
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorTargetSAMinor_',n,'      = ',0.01d0
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorTargetX_',n,'            = ',cx
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorTargetY_',n,'            = ',cy
             write (*,'(a,i4,a,es26.16)') 'thsc_detectorTargetZ_',n,'            = ',cz
             write (*,'(a,i4,a,i3)'     ) 'thsc_detectorWavelengthMax_',n,'      = ',600
             write (*,'(a,i4,a,i3)'     ) 'thsc_detectorWavelengthMin_',n,'      = ',400
             write (*,*) ' '

         end if

!         write (*,'(3es20.12)') x(n), y(n), z(n)

      end do

      deallocate (x)
      deallocate (y)
      deallocate (z)
      deallocate (nPhi)

      end
