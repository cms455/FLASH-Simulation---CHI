!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/RayTrace/thsc_integrate
!!
!! NAME
!!
!!  thsc_integrate
!!
!! SYNOPSIS
!!
!!  call thsc_integrate(integer(in) :: blockCount,
!!                      integer(in) :: blockList(1:blockCount),
!!                      integer(in) :: leg)
!!
!! DESCRIPTION
!!
!!  Integrate along a part of the ray paths, for all detected
!!  rays stored in the thsc_detectedRays array on any MPI rank.
!!
!!  This subroutine has to be called collectively by all ranks
!!  in the MPI mesh communicator.
!!
!!  A simple Riemann sum is done the predetemined path. That means
!!  path elements (for a given ray) have sll the same length and
!!  weight. The length os such a path element is lenght(ray) /
!!  thsc_Ninte; the constant thsc_Ninte is currently hardwired in
!!  ThomsonScattering_data.
!!
!!  All ranks participate in the summation. Each rank adds to the sum of
!!  each path contributions from exactly those path elements whose
!!  midpoints are in block that the rank owns.
!!
!!  When everything is over, detected rays (in the form of slices of the
!!  thsc_detectedRays array) will be distributed across ranks as before.
!!  (This probably means they will be in concentrated ownership by one
!!  or a few ranks that hold the scattering locations where probe laser
!!  beams and dector cones intersect.)
!!
!! ARGUMENTS
!!
!!   blockCount : number of blocks
!!
!!   blockList :  list of blocks, presumably leaf blocks
!!
!!   leg : 1 for 1st leg of path (lens to scattering location), 
!!         2 for 2nd leg (scattering location to detector)
!!
!! NOTES
!!
!!  This implementation includes several auxiliary routines:
!!    * subroutine auxini
!!    * subroutine getBlkIDFromPosForListOfBlocks
!!***

subroutine thsc_integrate (blockCount, blockList, leg)

  use Grid_interface, ONLY:       Grid_getBlkIDFromPos,         &
                                  Grid_getBlkPtr,               &
                                  Grid_releaseBlkPtr,           &
                                  Grid_coordTransfm,            &
                                  Grid_getBlkBoundBox,          &
                                  Grid_getDeltas,               &
                                  Grid_getMaxRefinement

  use Eos_interface, ONLY :       Eos_getAbarZbar

  use ThomsonScattering_data,  ONLY : thsc_meshComm,               &
                                  thsc_meshMe,                 &
                                  thsc_meshNumProcs,           &
                                  thsc_globalMe,                 &
                                  thsc_maxRayCount,           &
                                  thsc_boltzmann,               &
                                  thsc_speedOfLight,            &
                                  thsc_speedOfLightInv,         &
                                  thsc_speedOfLightSquared,     &
                                  thsc_detectors,               &
                                  thsc_mpiDetectedRayType,      &
                                  thsc_mpiRayReduceType,        &
                                  thsc_mpiRayReduceOp,          &
                                  thsc_numberOfDetectors,        &
                                  thsc_threadThomsonScBlockList, thsc_threadThomsonScWithinBlock,    &
                                  thsc_numberOfDiagnostics,     &
                                  thsc_detectedRayBuckets,      &
                                  thsc_detectedRayBucketCount,  &
                                  thsc_detectedRayBucketSize,   &
                                  thsc_detectedRayCount,        &
                                  thsc_detectedRayCountOffsets, &
                                  thsc_detectedRayCountProcs,   &
                                  thsc_logLevel,                &
                                  thsc_numCritWarnings,         &
                                  thsc_numCritSumWarnings,      &
                                  thsc_numHighAttenWarnings,    &
                                  thsc_numRayLenWarnings,       &
                                  thsc_Ninte,                   &
                                  thsc_computeSpectra,          &
                                  thsc_kelvin2keV,              &
                                  thsc_detectedRays,            &
                                  thsc_beams,                   &
                                  thsc_beamAccuPower,           &
                                  thsc_beamMeasuredPower,       &
                                  thsc_beamPowerRescale
  use ThomsonScattering_data, ONLY : thsc_attenuate1,           &
                                     thsc_attenuate2,           &
                                     thsc_attenuateSlowdown1,   &
                                     thsc_attenuateSlowdown2,   &
                                     thsc_doFaradayRotation,   &
                                     thsc_faradayJustUseBphi
  
  use ThomsonScattering_data, ONLY : thsc_electronCharge,       &
                                     thsc_electronMass,         &
                                     thsc_electronRadius
  use ThomsonScattering_data, ONLY : thsc_avogadro

  use Driver_interface,    ONLY : Driver_abortFlash, &
                                  Driver_getNStep

  ! for integration results: (optical depth, Faraday rotation angle, etc.)
  use thsc_constInterface, ONLY : RAYSUM_SIZE   , &
                                  RAYSUM_CRITIND, &
                                  RAYSUM_DEPTH  , &
                                  RAYSUM_FARRO  , &
                                  RAYSUM_TIME   , &
                                  RAYSUM_ATIME  , &
                                  RAYSUM_ALEN   , &
                                  RAYSUM_LEN

  !! DEV : HACKHACKHACK
  use ed_interface,               ONLY : ed_CoulombFactor,             &
                                         ed_inverseBremsstrahlungRate


#include "Flash.h"
#include "constants.h"
#include "ThomsonScattering.h"

#include "Flash_mpi_implicitNone.fh"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  integer, intent (in) :: leg

  integer :: detector, ibeam
  integer :: error
  integer :: offset
  integer :: rank

  real, POINTER      :: solnData(:,:,:,:)
  integer            :: totalDetectedRayCount
  integer            :: aBlock, aProc
  integer            :: ir,irl,ii,iinte
  real               :: rlen
  real               :: lnLambda, nu
  integer            :: i,  j,  k
  real               :: xi, yi, zi
  real               :: xxi,yyi,zzi
  real               :: xl, yl, zl ! coords at lens  - thsc_detectedRays(DETECTOR_LENSX,:) etc           (if leg==1)
                                   ! coords at scattering location - thsc_detectedRays(DETECTOR_LENSX,:) etc (leg=2)
  real               :: xc, yc, zc ! coords at scattering location - thsc_detectedRays(DETECTOR_CELLX,:) etc (leg=1)
                                   ! coords of detector                                                      (leg=2)
  real,allocatable,dimension(:,:) :: rayEndp,rayEndpGlob
  real,allocatable,dimension(:,:) :: aSum   ,aSumLoc
  real,dimension(thsc_Ninte)      :: xi01   ,we   
  real               :: rayCritDens, cellZbar, ye, nele, tele, powerFactor
  real               :: rescaleFactor
  real,dimension(MDIM) :: delta,delInv
  real,dimension(LOW:HIGH,MDIM) :: bndBox
  real               :: integLen, ray1len, relLenChange
  real               :: raySpeedInv
  real               :: etotRay, epotRay, ekinRay
  logical            :: forbidden ! whether a "ray position" is  classically forbidden
  logical            :: anyForbidden ! whether any location encountered during integration along a ray was classically forbidden
  logical, save      :: firstMsg1 = .TRUE.
  integer            :: firstCritInd
  real               :: rlenX, rlenY, rlenZ, magx, magy, magz
  real               :: rotationMeasurePre, rotationMeasure
  real               :: rotationIntegral, rotAng
  logical            :: doAttenuate, attenuateDoSlowdown

  type gr_blockPos_t
     integer :: iblk, jblk, kblk
  end type gr_blockPos_t
  type(gr_blockPos_t) :: resultCache
!!$  real,dimension(MDIM) :: finestBlkSize
  integer,dimension(MDIM) :: blkNums

  ! for integration endpoints:
  integer,parameter :: RAYENDS_SIZE = 8, &
                       RAYENDS_X0   = 1, &
                       RAYENDS_Y0   = 2, &
                       RAYENDS_Z0   = 3, &
                       RAYENDS_X1   = 4, &
                       RAYENDS_Y1   = 5, &
                       RAYENDS_Z1   = 6, &
                       RAYENDS_LEN  = 7, &
                       RAYENDS_DENC = 8

  integer :: flevel

  call Grid_getMaxRefinement(flevel,4)
  call auxini(blkNums, flevel)

  if (leg == 1) then
     attenuateDoSlowdown = thsc_attenuateSlowdown1
  else
     attenuateDoSlowdown = thsc_attenuateSlowdown2
  end if
!
!     ...Gather the number of detected rays from all processors at the master processor.
!
!
  !SIDE EFFECT: sets thsc_detectedRayCountProcs.

  call MPI_AllGather (thsc_detectedRayCount,         &       ! this is being sent from rank i process
                   1,                            &       ! how many elements ?
                   MPI_INTEGER,                  &       ! type of elements sent
                   thsc_detectedRayCountProcs,    &       ! stored into i-th array element on master only
                   1,                            &       ! number of elements stored (master)
                   MPI_INTEGER,                  &       ! type of elements stored (master)
                   thsc_meshComm,                &       ! communicator handle
                   error                         )       ! error handle

  totalDetectedRayCount = sum(thsc_detectedRayCountProcs(0:thsc_meshNumProcs-1))

!!$  construct normalized integration points in interval [0,1] : xi_0, ..., xi_{Ninte-1}
!!$  construct integration weights we[] (optional?)

  do ii=1, thsc_Ninte
     ! integration points in the interval (0,1)
     xi01(ii) = (real(ii) - 0.5) / real(thsc_Ninte)
     we  (ii) =  1.0             / real(thsc_Ninte)
  end do

  offset = 0
  do rank = 0,thsc_meshNumProcs-1
     thsc_detectedRayCountOffsets (rank) = offset
     offset = offset + thsc_detectedRayCountProcs (rank)
  end do


!!$  for each detected ray:
!!$    construct vector containing
!!$    * integration endpoints: [xl,yl,zl, xs,ys,cs]
!!$    * ??
!!$    ("ray summary")

  allocate(rayEndp(RAYENDS_SIZE,thsc_detectedRayCount))
  allocate(rayEndpGlob(RAYENDS_SIZE,totalDetectedRayCount))
  do ir=1,thsc_detectedRayCount  ! or thsc_detectedRayCountProcs(thsc_meshMe)
     if (leg == 1) then
        xl = thsc_detectedRays (DETECTOR_LENSX,ir)
        yl = thsc_detectedRays (DETECTOR_LENSY,ir)
        zl = thsc_detectedRays (DETECTOR_LENSZ,ir)
        xc = thsc_detectedRays (DETECTOR_CELLX,ir)
        yc = thsc_detectedRays (DETECTOR_CELLY,ir)
        zc = thsc_detectedRays (DETECTOR_CELLZ,ir)
     else
        xl = thsc_detectedRays (DETECTOR_CELLX,ir)
        yl = thsc_detectedRays (DETECTOR_CELLY,ir)
        zl = thsc_detectedRays (DETECTOR_CELLZ,ir)
        detector = thsc_detectedRays (DETECTOR_DETC,ir)
        xc = thsc_detectors (detector) % centerX
        yc = thsc_detectors (detector) % centerY
        zc = thsc_detectors (detector) % centerZ
     end if
     rayEndp(RAYENDS_X0,  ir) = xl
     rayEndp(RAYENDS_Y0,  ir) = yl
     rayEndp(RAYENDS_Z0,  ir) = zl
     rayEndp(RAYENDS_X1,  ir) = xc
     rayEndp(RAYENDS_Y1,  ir) = yc
     rayEndp(RAYENDS_Z1,  ir) = zc
     rayEndp(RAYENDS_LEN, ir) = sqrt((xc-xl)**2+(yc-yl)**2+(zc-zl)**2)
     rayEndp(RAYENDS_DENC,ir) = thsc_beams(int(thsc_detectedRays (DETECTOR_BEAM,ir))) % criticalDensity
  end do
  
  ! allgatherv  (ray summary)
  call MPI_AllGatherV(rayEndp,    RAYENDS_SIZE*thsc_detectedRayCount,&
                                                                     FLASH_REAL,&
                      rayEndpGlob,RAYENDS_SIZE*thsc_detectedRayCountProcs(:),&
                                  RAYENDS_SIZE*thsc_detectedRayCountOffsets(:),&
                                                                     FLASH_REAL,&
                      thsc_meshComm,error)

!!$  deallocate(rayEndp)

  ! Now each proc has ray summary for all rays in rayEndpGlob

  !(on each proc:)

  !allocate(aSum1[1..totalDetectedRayCount],aSum2[1..totalDetectedRayCount],..)
  allocate(aSum(RAYSUM_SIZE,totalDetectedRayCount))

  ir = 0
  do rank = 0,thsc_meshNumProcs-1
#ifdef DEBUG_THOMSONSCATTERING
   print*,'Rank',thsc_meshMe,' about to handle data from rank',rank
#endif
   do irl = 1,thsc_detectedRayCountProcs(rank)
!!$  do ir=1,totalDetectedRayCount
     ir = ir+1

     rayCritDens = rayEndpGlob(RAYENDS_DENC,ir)

!!$        !initialize accumulator(s):
!!$        aSum1[ir] = 0.0
!!$        aSum2[ir] = 0.0
!!$        aMinloc[ir] = 0
!!$        !...
     aSum(:,ir) = 0.0
     aSum(RAYSUM_CRITIND,ir) = real(thsc_Ninte+1)

     resultCache % iblk = HUGE(resultCache % iblk)
     resultCache % jblk = HUGE(resultCache % jblk)
     resultCache % kblk = HUGE(resultCache % kblk)
     aProc = -1

     if (thsc_doFaradayRotation) then
        rlenX = rayEndpGlob(RAYENDS_X1,ir) - rayEndpGlob(RAYENDS_X0,ir)
        rlenY = rayEndpGlob(RAYENDS_Y1,ir) - rayEndpGlob(RAYENDS_Y0,ir)
        rlenZ = rayEndpGlob(RAYENDS_Z1,ir) - rayEndpGlob(RAYENDS_Z0,ir)
     end if

     do iinte = 1,thsc_Ninte

        !compute location Li=(xi,yi,zi)
        xi = (1.0-xi01(iinte))*rayEndpGlob(RAYENDS_X0,ir) + xi01(iinte)*rayEndpGlob(RAYENDS_X1,ir)
        yi = (1.0-xi01(iinte))*rayEndpGlob(RAYENDS_Y0,ir) + xi01(iinte)*rayEndpGlob(RAYENDS_Y1,ir)
        zi = (1.0-xi01(iinte))*rayEndpGlob(RAYENDS_Z0,ir) + xi01(iinte)*rayEndpGlob(RAYENDS_Z1,ir)
        rlen = rayEndpGlob(RAYENDS_LEN,ir)

        call Grid_coordTransfm(xi,yi,zi, xxi,yyi,zzi, CARTESIAN, -1, NDIM)


!!$        call Grid_getBlkIDFromPos((/xxi,yyi,zzi/),blockList,blockCount,&
!!$             aBlock,aProc)
        call getBlkIDFromPosForListOfBlocks((/xxi,yyi,zzi/),blockList,blockCount,&
             aBlock,aProc,&
             resultCache,collective=.FALSE.)

        if (aProc == thsc_meshMe) then

!!$           aSum1 += local contrib at Li !  may use weights array we
!!$           aSum2 += local contrib at Li
!!$           !...


           ! Find cell indices i,j,k for xi,yi,zi in aBlock


           call Grid_getBlkBoundBox(aBlock,bndBox)
           call Grid_getDeltas(aBlock,delta)
           delInv = 1.0
           delInv(1:NDIM)=1.0/delta(1:NDIM) !! take the division out of the loop
           i = NGUARD + 1 + int( (xxi-bndBox(LOW,IAXIS)) / delta(IAXIS) )
#if NDIM > 1
           j = NGUARD + 1 + int( (yyi-bndBox(LOW,JAXIS)) / delta(JAXIS) )
#else
           j = 1
#endif
#if NDIM == 3
           k = NGUARD + 1 + int( (zzi-bndBox(LOW,KAXIS)) / delta(KAXIS) )
#else
           k = 1
#endif


!!$           print,'i,j,k:',i,j,k,pos(1:2)
           call Grid_getBlkPtr(aBlock,solnData,CENTER)
           ! get the following from the block cell(s):
           Tele     = solnData(TELE_VAR,  i,j,k)
           call Eos_getAbarZbar(solnData(:,i,j,k),Ye=ye,Zbar=cellZbar)
           Nele     = ye*solnData(DENS_VAR,i,j,k) * thsc_avogadro
           if (Nele .GE. rayCritDens) then
              if (thsc_numCritWarnings .LE. 0) then
                 print*,'WARNING [thsc_integrate] Nele >= rayCritDens:',Nele,rayCritDens,' ray#,ii=',ir,iinte,'@',thsc_meshMe
              end if
              thsc_numCritWarnings = thsc_numCritWarnings + 1
           end if

           ! ... and later, for Faraday rotation, we will also need:
!!$           MAGX, MAGY, MAGZ_VAR
!!$           * converted from the grid geometry to 3D cartesian components
!!$           * projected onto the direction of path integration (xc,yc,zc) - (xl,yl,zl)

           forbidden = (Nele .GE. rayCritDens)

           !! DEV : HACKHACKHACK!

           lnLambda = ed_CoulombFactor (cellZbar,          &
                                        thsc_electronCharge, &
                                        thsc_Boltzmann,      &
                                        Tele,              &
                                        Nele           )

           nu = ed_inverseBremsstrahlungRate (cellZbar,          &
                                              thsc_electronCharge, &
                                              thsc_electronMass,   &
                                              thsc_Boltzmann,      &
                                              Tele,              &
                                              Nele,          &
                                              rayCritDens,       &
                                              lnLambda           )

           raySpeedInv = thsc_speedOfLightInv
           if (attenuateDoSlowdown) then
           ! "Rays move as unit-mass particles in the potential V=(c^2/2)n_e/n_c."
           ! See Kaiser 2000, Eq. 5.
              etotRay = 0.5 * thsc_speedOfLightSquared
              epotRay = 0.5 * thsc_speedOfLightSquared * Nele/rayCritDens
              ekinRay = etotRay - ePotRay
              if (.NOT. forbidden) then
                 raySpeedInv = 1.0 / sqrt(max(TINY(raySpeedInv),(2.0*ekinRay)))
              else                 !not really needed...
                 raySpeedInv = sqrt(HUGE(raySpeedInv))
              end if
           end if

           if (.NOT. forbidden) then
              aSum(RAYSUM_DEPTH,ir) = aSum(RAYSUM_DEPTH,ir) &
                   - we(iinte)*rlen * nu * raySpeedInv !"optical depth"
              !! Multiplying with raySpeedInv to convert rate from sec^-1 to cm^-1
           else
              aSum(RAYSUM_DEPTH,ir) = aSum(RAYSUM_DEPTH,ir) &
                   - 700.0
           end if

           if (forbidden) &
                aSum(RAYSUM_CRITIND,ir) = min(aSum(RAYSUM_CRITIND,ir),real(iinte))

           aSum(RAYSUM_LEN  ,ir) = aSum(RAYSUM_LEN  ,ir) &
                + we(iinte)*rlen
           !! check - this should add up to the original ray length in the end.

           if (.NOT. forbidden) then
              aSum(RAYSUM_ALEN  ,ir) = aSum(RAYSUM_ALEN  ,ir) &
                   + we(iinte)*rlen
           end if
           
           aSum(RAYSUM_TIME ,ir) = aSum(RAYSUM_TIME ,ir) &
                + we(iinte)*rlen * raySpeedInv

           if (.NOT. forbidden) then
              aSum(RAYSUM_ATIME ,ir) = aSum(RAYSUM_ATIME ,ir) &
                   + we(iinte)*rlen * raySpeedInv
           end if

           if (thsc_doFaradayRotation) then
              if (.NOT. forbidden) then
                 if (thsc_faradayJustUseBphi) then
#ifdef MAGZ_VAR
                    magz = solnData(MAGZ_VAR,i,j,k)
                    rotationIntegral = Nele * we(iinte)*rlen * magz 
#else
                    rotationIntegral = 0.0
#endif
                 else
#if defined(MAGX_VAR) &&  defined(MAGY_VAR) &&  defined(MAGZ_VAR)
                    call Grid_coordTransfm(xxi,yyi,zzi, xi,yi,zi, -1, CARTESIAN, 3, &
                         solnData(MAGX_VAR,i,j,k),solnData(MAGY_VAR,i,j,k),solnData(MAGZ_VAR,i,j,k), &
                         magx,             magy,             magz               )

                    rotationIntegral = Nele * (magx*rlenX + magy*rlenY + magz*rlenZ) * we(iinte)
#else
                    rotationIntegral = 0.0
#endif
                 end if
                 aSum(RAYSUM_FARRO ,ir) = aSum(RAYSUM_FARRO ,ir) + rotationIntegral
              end if
           end if




           call Grid_releaseBlkPtr(aBlock,solnData,CENTER)

        endif

     end do                     !iinte


    end do                      !irl

     ! We could reduce aSum1,aSum2,.. -> original ray owners here???
!!$    call MPI_Reduce(aSum,aSumLoc,RAYSUM_SIZE*thsc_detectedRayCountProcs(rank),FLASH_REAL,MPI_SUM,&
!!$                    rank, &
!!$                    thsc_meshComm,error)
          
     ! Should we ??

  end do                        !rank

#ifdef DEBUG_THOMSONSCATTERING
  print*,'End of thsc_integrate:',thsc_meshMe,' nearly done...'
#endif

  deallocate(rayEndpGlob)

  ! reduce aSum1,aSum2,.. -> MASTER_PE
  ! scatterv array(s) aSum1[1..totalDetectedRayCount] from MASTER_PE back to original ray owners (using same displs from thsc_detectedRayCountProcs) 
  ! NO, use MPI_Reduce_Scatter instead!

  allocate(aSumLoc(RAYSUM_SIZE,thsc_detectedRayCount))
  
  call MPI_Reduce_Scatter(aSum,aSumLoc,thsc_detectedRayCountProcs,thsc_mpiRayReduceType,thsc_mpiRayReduceOp,&
                          thsc_meshComm,error)

  deallocate(aSum)

!!$  for each ray:
!!$    * asociate with the appropriate integration result
!!$    * multiply power with attenuation factor
!!$    * (Later: Store Faraday rotation angle)
!!$    * dcheck ray if attenuation factor is 0 (ray is extinguished)

! #define attLowBound (1.e-08)
#define attLowBoundWarn (1.e-20)
  do ir=1,thsc_detectedRayCount  ! or thsc_detectedRayCountProcs(thsc_meshMe)
     integlen   =      aSumLoc(RAYSUM_LEN  ,  ir)
     ray1len =         rayEndp(RAYENDS_LEN, ir)
     if (integlen .NE. ray1len) then
        relLenChange = (integlen - ray1len) / max(ray1len,1.e-200)
        if (abs(relLenChange) > 1.01 / real(thsc_Ninte)) then
           if (thsc_numRayLenWarnings .LE. 0) then
3999          format('integrated length less than leg#',I1,' ray length by relative',1P,G18.8,'!',-1P,G18.8,G18.8,&
                   ' ray#',I6,'@',I7)
              print 3999,leg,relLenChange,integlen,ray1len,ir,thsc_meshMe
           end if
           thsc_numRayLenWarnings = thsc_numRayLenWarnings + 1
        end if
     end if
     firstCritInd = int(aSumLoc(RAYSUM_CRITIND, ir))
     anyForbidden = (firstCritInd .LE. thsc_Ninte)
     if (anyForbidden) then
        if (thsc_numCritSumWarnings .LE. 0) then
           print*,'Ray hit critical density! First in step',firstCritInd,' ray#',ir,'@',thsc_meshMe
        end if
        thsc_numCritSumWarnings = thsc_numCritSumWarnings + 1
     end if
     powerFactor = exp(aSumLoc(RAYSUM_DEPTH,  ir))
     if (powerFactor .LT. attLowBoundWarn) then
        if (thsc_numHighAttenWarnings .LE. 0) then
           print*,'Attenuation less than low bound!',powerFactor,attLowBoundWarn,' ray#',ir,'@',thsc_meshMe
        end if
        thsc_numHighAttenWarnings = thsc_numHighAttenWarnings + 1
     end if

     ibeam = int(thsc_detectedRays (DETECTOR_BEAM,ir))
     if (thsc_doFaradayRotation) then
        rotationMeasurePre = thsc_electronRadius*thsc_electronRadius &
                          / (thsc_electronCharge * &
                     2.0*PI)
        rotationMeasure = rotationMeasurePre * &
                          sqrt (4*PI)
        rotationMeasure = thsc_electronCharge**3 &
                          / (thsc_electronmass**2 * thsc_speedOfLightSquared**2 * &
                     2.0*PI)
        rotationMeasure = rotationMeasure * sqrt(4.0*PI)
        if (thsc_logLevel .GE. 900 .AND. firstMsg1) then
#ifdef PREVIOUS_CODE
           print*,'RM prefactor is', 1.0   &
                 / (thsc_electronCharge * &
                     2.0*PI) * &
                 (thsc_electronRadius * thsc_beams(ibeam) % wavelength) **2
#else
           print*,'RM prefactor is', rotationMeasurePre * &
                 (thsc_beams(ibeam) % wavelength) **2
           print*,'Rotation measure RM is', rotationMeasure
#endif
           firstMsg1 = .FALSE.
        end if
#ifdef PREVIOUS_CODE
        rotAng = aSumLoc (RAYSUM_FARRO,ir)   &
                 / (thsc_electronCharge * &
                     sqrt(PI)) * &
                 (thsc_electronRadius * thsc_beams(ibeam) % wavelength) **2
#else
        rotAng = aSumLoc (RAYSUM_FARRO,ir)   &
                 * rotationMeasure * &
                 (thsc_beams(ibeam) % wavelength) **2
#endif
        if (leg == 1) then
           thsc_detectedRays (DETECTOR_DPHI ,ir) = thsc_detectedRays (DETECTOR_DPHI ,ir) + rotAng
           thsc_detectedRays (DETECTOR_FARRO1,ir) = thsc_detectedRays (DETECTOR_FARRO1,ir) + rotAng
        else
           thsc_detectedRays (DETECTOR_FARRO2,ir) = thsc_detectedRays (DETECTOR_FARRO2,ir) + rotAng
        end if
     end if

     if (leg == 1) then
        thsc_detectedRays (DETECTOR_ATTEN,ir) = powerFactor
        rescaleFactor = thsc_beamPowerRescale(ibeam)
        doAttenuate = thsc_attenuate1
     else
        thsc_detectedRays (DETECTOR_ATTEN2,ir) = powerFactor
        thsc_detectedRays (DETECTOR_ATTEN ,ir) = thsc_detectedRays (DETECTOR_ATTEN,ir) * powerFactor
        rescaleFactor = 1
        doAttenuate = thsc_attenuate2
     end if
     if (doAttenuate) then
        thsc_detectedRays (DETECTOR_POWER,ir) = powerFactor * &
             rescaleFactor * thsc_detectedRays (DETECTOR_POWER,ir)
     else
        thsc_detectedRays (DETECTOR_POWER,ir) = &
             rescaleFactor * thsc_detectedRays (DETECTOR_POWER,ir)
     end if
  end do

  deallocate(aSumLoc)

  deallocate(rayEndp)

#ifdef DEBUG_THOMSONSCATTERING
  print*,'End of thsc_integrate:',thsc_meshMe,' done.'
#endif
!!$  call MPI_BARRIER(thsc_meshComm,error)








contains
  subroutine auxini(blkNums, level)
    !! DEV : Replace this routine with calls to gr_xyzToBlockLevel ?
    use Grid_data, ONLY : gr_nblockX, gr_nblockY, gr_nblockZ
    use tree, ONLY :  bsize
    integer, dimension(MDIM), intent(OUT) :: blkNums
    integer,                  intent(IN)  :: level

    integer, dimension(MDIM) :: maxBlocksAlongDimension

!!$    finestBlkSize(:) = bsize(:,flevel)

    maxBlocksAlongDimension(1:MDIM) = 1   !Required when MDIM > NDIM.
    maxBlocksAlongDimension(1:NDIM) = 2 ** (level-1)

    blkNums(IAXIS) = gr_nblockX * maxBlocksAlongDimension(IAXIS)
    blkNums(JAXIS) = gr_nblockY * maxBlocksAlongDimension(JAXIS)
    blkNums(KAXIS) = gr_nblockZ * maxBlocksAlongDimension(KAXIS)
#ifdef DEBUG_THOMSONSCATTERING
    print*,'auxini: level,blkNums=',level,blkNums
#endif
  end subroutine auxini








  subroutine getBlkIDFromPosForListOfBlocks(pos,blkList, blkCount,ansBlockID, ansProcID,&
       resultCache, collective)

    use Grid_interface, ONLY:       Grid_getBlkIDFromPos, &
                                    Grid_getBlkNeighBlkIDFromPos, &
                                    Grid_getMaxRefinement, &
                                    Grid_getBlkBoundBox,   &
                                    Grid_outsideBoundBox,  &
                                    Grid_getBlkCornerID
    use Grid_data, ONLY : gr_globalDomain !HACKHACKHACK
    use Grid_data, ONLY : gr_boxContainingLeafNodes !HACKHACKHACK
    use Grid_data, ONLY : gr_minCellSizes !HACKHACKHACK
    use tree, ONLY : lrefine, lrefine_max !HACKHACKHACK

    implicit none

    real, dimension(1:MDIM), intent(IN) :: pos
    integer,intent(IN)  :: blkCount
    integer,dimension(blkCount),intent(IN) :: blkList
    integer, intent(INOUT) :: ansBlockID, ansProcID
    type(gr_blockPos_t),intent(INOUT) :: resultCache
    logical, intent(IN), OPTIONAL     :: collective

    integer                :: prevBlockID, prevProcID
    integer                :: iblk, jblk, kblk
    logical                :: sameBlk, doCollective
    integer                :: it
    integer                :: maxiter
    integer                :: lrefMaxLoc

    real    :: xxi,yyi,zzi

    integer, dimension(MDIM) :: cornerID, stride, cornerIDHigh, posInd
    logical,dimension(MDIM) :: inBlk
    logical :: onUpperBoundary(NDIM), found, outside
    real,dimension(MDIM) :: temp
    integer,dimension(MDIM) :: neghDir


    prevProcID = ansProcID
    prevBlockID = ansBlockID
    xxi = pos(1)
    yyi = pos(2)
    zzi = pos(3)

    if (present(collective)) then
       doCollective = collective
    else
       doCollective = .TRUE.
    end if

!!$  iblk = int( (xxi - gr_globalDomain(LOW, IAXIS)) / finestBlkSize(IAXIS) )

       !! DEV : Replace iblk,jblk,kblk computation  with calls to gr_xyzToBlockLevel ?
    iblk = floor( (xxi - gr_globalDomain(LOW, IAXIS)) &
                / (gr_globalDomain(HIGH, IAXIS) - gr_globalDomain(LOW, IAXIS))  *  blkNums(IAXIS) )
    if (iblk-blkNums(IAXIS) == 0) then
       if     ( ( (xxi - gr_globalDomain(LOW, IAXIS)) &
                / (gr_globalDomain(HIGH, IAXIS) - gr_globalDomain(LOW, IAXIS))  *  blkNums(IAXIS) ) &
                == Real(iblk)   ) then
          iblk = iblk - 1
       end if
    end if
    sameBlk = (iblk == resultCache % iblk)
    resultCache % iblk = iblk

#if NDIM > 1
    jblk = floor( (yyi - gr_globalDomain(LOW, JAXIS)) &
                / (gr_globalDomain(HIGH, JAXIS) - gr_globalDomain(LOW, JAXIS))  *  blkNums(JAXIS) )
    if (jblk-blkNums(JAXIS) == 0) then
       if     ( ( (yyi - gr_globalDomain(LOW, JAXIS)) &
                / (gr_globalDomain(HIGH, JAXIS) - gr_globalDomain(LOW, JAXIS))  *  blkNums(JAXIS) ) &
                == Real(jblk)   ) then
          jblk = jblk - 1
       end if
    end if
    sameBlk = sameBlk .AND. (jblk == resultCache % jblk)
    resultCache % jblk = jblk
#endif
#if NDIM > 2
    kblk = floor( (zzi - gr_globalDomain(LOW, KAXIS)) &
                / (gr_globalDomain(HIGH, KAXIS) - gr_globalDomain(LOW, KAXIS))  *  blkNums(KAXIS) )
    if (kblk-blkNums(KAXIS) == 0) then
       if     ( ( (zzi - gr_globalDomain(LOW, KAXIS)) &
                / (gr_globalDomain(HIGH, KAXIS) - gr_globalDomain(LOW, KAXIS))  *  blkNums(KAXIS) ) &
                == Real(kblk)   ) then
          kblk = kblk - 1
       end if
    end if
    sameBlk = sameBlk .AND. (kblk == resultCache % kblk)
    resultCache % kblk = kblk
#endif

#ifdef DEBUG_THOMSONSCATTERING
    print*,'On',thsc_meshMe,', iblk,jblk=',iblk,jblk,' same? - ',sameBlk,' at',pos(1:2)
#endif
    if (sameBlk) RETURN

    if (doCollective) then

       call Grid_getBlkIDFromPos((/xxi,yyi,zzi/),blkList,blkCount,&
            ansBlockID,ansProcID,blockType=LEAF)

    else                            ! doCollective


       if (ANY((pos(1:NDIM)<gr_boxContainingLeafNodes(LOW ,1:NDIM)) .OR. &
               (pos(1:NDIM)>gr_boxContainingLeafNodes(HIGH,1:NDIM)))) then
          ansProcID = NONEXISTENT
          return
       
       else if (blkCount == 0) then
          ansProcID = NONEXISTENT
          return

#ifdef BITTREE
       else
          call Grid_getBlkNeighBlkIDFromPos(prevBlockID, &
                                               pos, neghDir, ansBlockID,ansProcID)

#else
       else if (prevProcID == thsc_meshMe) then
          call Grid_getMaxRefinement(lrefMaxLoc,mode=4,scope=1)
          maxiter = int( &
               maxval( &
               1.0+abs(pos(1:NDIM)-maxval(gr_boxContainingLeafNodes(:,1:NDIM),dim=1))  &
                   / ( gr_minCellSizes(1:NDIM)*reshape((/NXB,NYB,NZB/),(/NDIM/))*&
                       2**(lrefine_max-lrefMaxLoc) ) &
                       ) &
          )
          if (blkCount/3 < maxiter) maxiter = 0
          do it = 0,maxiter
             call Grid_getBlkBoundBox(prevBlockID,bndBox)
             call Grid_outsideBoundBox(pos,bndBox,outside,neghDir)
             if (.NOT. outside) then
#ifdef PARAMESH4
                if (prevBlockID > MAXBLOCKS) then
                   ansBlockID = laddress(1,prevBlockID)
                   ansProcID  = laddress(2,prevBlockID)
                end if
#endif
                return
             else if (it==maxiter) then
                EXIT
             end if
             call Grid_getBlkNeighBlkIDFromPos(prevBlockID, &
                                               pos, neghDir, ansBlockID,ansProcID)
             if (ansBlockID.LE.0) ansProcID=NONEXISTENT
             if (ansProcID==NONEXISTENT) EXIT
             if (ansProcID .NE. thsc_meshMe) EXIT
             if (ansProcID==prevProcID .AND. ansBlockID==prevBlockID) EXIT
             prevProcID = ansProcID
             prevBlockID = ansBlockID
          end do
          
       end if
       ansBlockID=NONEXISTENT
       ansProcID=NONEXISTENT
       temp(1:NDIM)=(gr_globalDomain(HIGH,1:NDIM) - pos(1:NDIM))
       onUpperBoundary(:) = (temp(1:NDIM)==0.0)
       if(minval(temp).ge.0.0) then
          temp(1:NDIM)=(pos(1:NDIM)-gr_globalDomain(LOW,1:NDIM))/gr_minCellSizes(1:NDIM)
          if(minval(temp).ge.0.0) then
             posInd(1:NDIM)=int(temp(1:NDIM))+1
             where (onUpperBoundary(:)) posInd(1:NDIM)=posInd(1:NDIM)-1
             do i = 1,blkCount
                ansBlockID=blkList(i)
                call Grid_getBlkCornerID(ansBlockID,cornerID,stride,cornerIDHigh)
                inBlk=.true.
                inBlk(1:NDIM)=(posInd(1:NDIM).ge.cornerID(1:NDIM)).and.&
                     (posInd(1:NDIM).le.cornerIDHigh(1:NDIM))
                found=inBlk(IAXIS).and.inBlk(JAXIS).and.inBlk(KAXIS)
                if(found) then
                   EXIT
                end if
             end do
             if (found) then
                ansProcID = thsc_meshMe
             else
                ansBlockID = NONEXISTENT
             end if
          end if
       end if
#endif

    end if

#ifdef DEBUG_THOMSONSCATTERING
    print*,'On',thsc_meshMe,', ansBlockID,ansProcID=',ansBlockID,ansProcID
#endif

  end subroutine getBlkIDFromPosForListOfBlocks
end subroutine thsc_integrate
