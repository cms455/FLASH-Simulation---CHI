!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/MHD/diff_advanceMag
!!
!!  NAME 
!!
!!  diff_advanceMag
!!
!!  SYNOPSIS
!!
!!  call diff_advanceMag(integer(IN)                  :: blockCount,
!!                         integer(IN)                  :: blockList(blockCount),
!!                         real(IN)                     :: dt,
!!                         integer, OPTIONAL, intent(IN):: pass)
!!
!!  DESCRIPTION 
!!      This routine advances the magnetic diffusion equation (i.e., resistivity).
!!      An implicit scheme is used. 
!!
!!      Supported boundary conditions are: 
!!                PERIODIC, OUTFLOW (tested).
!!                DIRICHLET (untested).
!!
!!
!! ARGUMENTS
!!
!!  blockCount   - The number of blocks in the list
!!  blockList(:) - The list of blocks on which the solution must be updated
!!   dt           : The time step
!!   pass         : pass=1 directional order of solution sweep X-Y-Z, 
!!                  pass=2 directional order of solution sweep Z-Y-X.
!!  dt           - The time step
!!
!! SIDE EFFECTS
!!
!!  Updates certain variables in permanent UNK storage to contain the
!!  updated B-field and some auxiliaries.  Invokes a solver (of the magnetic
!!  diffusion equation). On return,
!!     MAG(X,Y,Z)_VAR:  contains updated B-fields for the current simulation time.
!!
!!  May modify certain variables used for intermediate results by the solvers
!!  invoked. The list of variables depends on the Diffuse implementation.
!!  The following information is subject to change.
!!     RES1_VAR:  contains parallel resistivity that was passed to Grid_advanceMagDiffusion
!!     RES2_VAR:  contains perpendicular resistivity that was passed to Grid_advanceMagDiffusion
!!  
!! NOTES
!!
!!  The interface of this subroutine must be explicitly known to code that
!!  calls it.  The simplest way to make it so is to have something like
!!    use diff_interface,ONLY: diff_advanceMag
!!  in the calling routine.
!!***

!!REORDER(4): solnVec

#define DEBUG_GRID_GCMASK
#define DONT_DO_FACES

subroutine diff_advanceMag(blockCount,blockList,dt,pass)

#include "Flash.h"

  use Diffuse_data, ONLY : diffusion_cutoff_density
  use Diffuse_data, ONLY : useDiffuse, useDiffuseMagneticResistivity, diff_meshMe, diff_meshcomm, &
       diff_resistivitySolver, diff_resistivityForm, diff_useAnisoMagRes, &
       diff_mele, diff_boltz, &
       diff_singleSpeciesA, diff_singleSpeciesZ, diff_avo, diff_mele, &
       diff_magFlMode, diff_magFlCoef, diff_speedlt, &
       diff_geometry, diff_resistivitySolver
  use Diffuse_interface, ONLY: Diffuse_getQOhm
  use diff_interface, only : diff_getEdgeEfields, diff_getFaceFields

  use diff_magData, ONLY : diff_mag, diff_magZ, diff_magzOnly, diff_magzVar, diff_magUseAngularField, &
                           diff_magHarmonicAvg, diff_staggeredUpdate, diff_splitMagZ
  use Eos_interface, ONLY : Eos_wrapped, Eos, Eos_getAbarZbar
  use Driver_interface, ONLY : Driver_abortFlash
  use Timers_interface, ONLY : Timers_start, Timers_stop
  use MagneticResistivity_interface, ONLY : MagneticResistivity

#ifdef MAGNETIC_RESISTIVITY
  use MagneticResistivity_data, ONLY : res_vacSpecVar, res_vacDens, res_vacFrac
#endif
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, Grid_getBlkBC, Grid_getBlkRefineLevel, &
                             Grid_advanceDiffusion, Grid_getBlkIndexLimits, Grid_fillGuardCells, &
                             Grid_getDeltas, GRID_PDE_BND_PERIODIC, GRID_PDE_BND_NEUMANN, &
                             GRID_PDE_BND_DIRICHLET, Grid_getCellCoords, Grid_getBlkData, Grid_conserveField, &
                             Grid_getDomainBC
  use Grid_data, ONLY: gr_imax, gr_imin

#ifdef DEBUG_GRID_GCMASK
  use Logfile_interface, ONLY : Logfile_stampVarMask
#endif
  use Diffuse_interface, ONLY: Diffuse_fluxLimiter, &
                               Diffuse_solve, &
                               Diffuse_setContextInfo

  use Driver_data, ONLY      : dr_simTime
  use Circuit_interface, ONLY: Circuit_getCurrent

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Eos.h"
#include "Eos_components.h"


  integer,intent(IN)                       :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  real,intent(in)                          :: dt
  integer, OPTIONAL, intent(IN)            :: pass
  
  integer :: i,j,k, ierr
  integer :: lb, blockID
  integer :: bcTypes(6,3)
  
  real    :: bcValues(2,6,3)
  real    :: res_zone(2), diff_coeff, xdens, xtemp
  
  integer ::EosMode
  logical :: gcmask(NUNK_VARS)  
  
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec

  real :: mion
  real :: abar

  logical,save :: gcMaskLogged =.FALSE.

  integer,parameter :: cvarPARRES   = RES1_VAR
  integer,parameter :: cvarPERPRES  = RES2_VAR

  integer :: cvarsRes(2)
  real :: theta, maxBvel, oldMAGP, newMAGP1, newMAGP2, oldENER, newENER, Qohm
  integer :: level



  ! type :: blockdata
  !     real, allocatable, dimension(:,:,:) :: oldQ   !! cell-centered j . E
  ! end type blockdata
  ! type(blockdata), allocatable, dimension(:) :: blkdat
  real, POINTER, DIMENSION(:,:,:,:) :: facexData, faceyData, facezData 
  integer :: ilo, ihi, jlo, jhi, klo, khi, datasize(MDIM)
  integer :: iloGC, ihiGC, jloGC, jhiGC, kloGC, khiGC, datasizeGC(MDIM)
  real :: dx, dy, dz 
  real, dimension(MDIM) :: del
  real :: bbx2, bby2, bbz2, b2, sndspd2, cfx2, cfy2, cfz2
  real :: leftFac, rghtFac
  logical :: calcOhmicHeating, calcOhmicHeatingBlk
  real :: vacDens, vacFrac
  integer :: vacSpecVar

  !! for areas
  real,  allocatable,  dimension(:):: xCenter
  real  ::  rc, rp, rm, Ap,  Am, dV

  !! for circuit BC
  integer, dimension(2,MDIM) :: domainBC
  integer :: dim, edge
  real :: ILoadOld, ILoadNew
  real :: told, tnew, currold, currnew, bphiold, bphinew

  !! Needed for refinement jump conservatino of E-fields 
  real, pointer, dimension(:,:,:,:) :: scrchPtr, newE

  real :: eta1, eta2, eta3, eta4, res1, res2, res3, res4, resTot, edgeIz
  real :: maxEta, gmaxEta
  real,  dimension(2) :: xDomain
  !=========================================================================  

  if (.not. useDiffuse) return  
  if (.not. useDiffuseMagneticResistivity ) return  
  if ( diff_resistivitySolver /= IMPLCT) return

  xDomain = (/ gr_imin, gr_imax /)

#ifdef MAGNETIC_RESISTIVITY
  vacSpecVar = res_vacSpecVar
  vacDens = res_vacDens
  vacFrac = res_vacFrac
#else
   vacSpecVar = NONEXISTENT
   vacDens = -1.
   vacFrac = 0.5
#endif

  call Circuit_getCurrent(IloadOld, IloadNew)

  theta = diff_mag%theta

  cvarsRes = (/cvarPARRES, cvarPERPRES/)

  call Timers_start("diff_advanceMag")

  if (diff_resistivitySolver == IMPLCT .or. diff_resistivitySolver == RES_HYBRID) then


     !! used in CIRCUIT BC
     told = dr_simTime
     tnew = dr_simTime + dt
     currold = IloadOld
     currnew = IloadNew
     !! Calculate bphi from Ampere's Law [r in cm, curr_now in A, bphi in G normalized]
     bphiold = 0.2*currold/sqrt(4.*PI)/gr_imax  !! value on domain boundary
     bphinew = 0.2*currnew/sqrt(4.*PI)/gr_imax  !! value on domain boundary
     call Grid_getDomainBC(domainBC)

     do dim = 1, NDIM
         do edge = 1,2
             if (domainBC(edge,dim) == CIRCUIT)then
                 if (diff_geometry == CYLINDRICAL) then
                    if (diff_splitMagZ) then
                       diff_magZ%bcValues(dim,diff_magzVar,edge) = diff_magZ%theta*bphinew + (1.-diff_magZ%theta)*bphiold   !! B-field value
                    else
                       diff_mag%bcValues(dim,diff_magzVar,edge) = diff_mag%theta*bphinew + (1.-diff_mag%theta)*bphiold   !! B-field value
                    endif
                 endif
             endif
         enddo
      enddo

#ifdef DEBUG_GRID_GCMASK
     if (.NOT.gcMaskLogged) then
        call Logfile_stampVarMask(gcmask, .FALSE., '[diff_advanceMag]', 'gcNeed')
     end if
#endif

     !! Make sure guard cells are filled before we do anything
     ! gcmask(:) = .FALSE.
     ! gcmask(MAGX_VAR:MAGZ_VAR) = .TRUE.
     ! call Grid_fillGuardCells(CENTER,ALLDIR,masksize=NUNK_VARS, &
     !      mask=gcmask,selectBlockType=LEAF,doLogMask=.NOT.gcMaskLogged)   


!! ********************************************************* !!
!!                                                           !!
!!   1. Get resistivity coefficients                         !!
!!                                                           !!
!! ********************************************************* !!
     maxEta = 0.
     do lb = 1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID, solnVec)

        do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)

                 if (diff_resistivityForm == PARALLEL) then
                    call MagneticResistivity(solnVec(:,i,j,k),res_zone(1))
                    res_zone(2) = res_zone(1)
                 else
                    call MagneticResistivity(solnVec(:,i,j,k),res_zone(1),res_zone(2))
                 endif
                 solnVec(cvarPARRES,i,j,k) = res_zone(1)
                 solnVec(cvarPERPRES,i,j,k) = res_zone(2)
                 maxEta = max(maxEta, solnVec(RES2_VAR,i,j,k))

                 !! Set the flux limiter (use fast Alven speed):
                 bbx2 = solnVec(MAGX_VAR,i,j,k)**2/solnVec(DENS_VAR,i,j,k)
                 bby2 = solnVec(MAGY_VAR,i,j,k)**2/solnVec(DENS_VAR,i,j,k)
                 bbz2 = solnVec(MAGZ_VAR,i,j,k)**2/solnVec(DENS_VAR,i,j,k)
                 b2   = bbx2 + bby2 + bbz2
                 sndspd2 = solnVec(GAMC_VAR,i,j,k)*solnVec(PRES_VAR,i,j,k)/solnVec(DENS_VAR,i,j,k)
                 cfx2 = .5*((sndspd2+b2)+sqrt((sndspd2-b2)*(sndspd2-b2)+4.*sndspd2*(bby2+bbz2)))
                 cfy2 = .5*((sndspd2+b2)+sqrt((sndspd2-b2)*(sndspd2-b2)+4.*sndspd2*(bbx2+bbz2)))
                 cfz2 = .5*((sndspd2+b2)+sqrt((sndspd2-b2)*(sndspd2-b2)+4.*sndspd2*(bbx2+bby2)))

                 ! maxEta = max(maxeta, cfx2, cfy2, cfz2)
                 cfx2 = sqrt(cfx2) + abs(solnVec(VELX_VAR,i,j,k))
                 cfy2 = sqrt(cfy2) + abs(solnVec(VELY_VAR,i,j,k))
                 cfz2 = sqrt(cfz2) + abs(solnVec(VELZ_VAR,i,j,k))
                 maxBvel = max(abs(solnVec(MAGY_VAR,i,j,k)),abs(solnVec(MAGZ_VAR,i,j,k)))*cfx2
                 if (NDIM >= 2) then
                    maxBvel = max(maxBvel,max(abs(solnVec(MAGX_VAR,i,j,k)),abs(solnVec(MAGZ_VAR,i,j,k)))*cfy2)
                 endif
                 if (NDIM == 3) then
                    maxBvel = max(maxBvel,max(abs(solnVec(MAGX_VAR,i,j,k)),abs(solnVec(MAGY_VAR,i,j,k)))*cfz2)
                 endif

                 !!maxBvel = maxval(abs(solnVec(MAGX_VAR:MAGZ_VAR,i,j,k)))*diff_speedlt
                 solnVec(FLLM_VAR,i,j,k) = diff_magFlCoef * maxBvel

              enddo
           enddo
        enddo

     end do  !! block loop

     !! need to communicate global max of eta for divergence cleaning
     call MPI_Allreduce(maxEta, gmaxEta, 1, FLASH_REAL, MPI_MAX, diff_meshComm, ierr)
     !! TODO: remove above
     do lb = 1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID, solnVec)
        call Grid_getBlkRefineLevel(blockID, level)
        solnVec(COND_VAR,:,:,:) = 1.*gmaxEta!*2.**(-level)
        call Grid_releaseBlkPtr(blockID, solnVec)
     end do  !! block loop

     !! Fill guard cells with resistivity coefficients
     gcmask(:) = .FALSE.
     gcmask(RES1_VAR) = .TRUE.
     gcmask(RES2_VAR) = .TRUE.
     gcmask(MAGX_VAR:MAGZ_VAR) = .TRUE.
     ! call Grid_fillGuardCells(CENTER,ALLDIR)
     call Grid_fillGuardCells(CENTER,ALLDIR,masksize=NUNK_VARS, &
          mask=gcmask,selectBlockType=LEAF,doLogMask=.NOT.gcMaskLogged)   


!! ********************************************************* !!
!!                                                           !!
!!   2. Time step n calculations:                            !!
!!      - calculate and store edge-centered E-fields         !!
!!      - calculate and store cell-centered heating          !!
!!                                                           !!
!! ********************************************************* !!
#if NFACE_VARS > 0
    if (diff_staggeredUpdate) then
       call diff_staggeredDivB(blockCount, blockList, dt, 1.-theta, .false.)
    endif
#endif

     ! allocate(blkdat(1:blockCount))
     do lb = 1, blockCount
         blockID = blockList(lb)
         call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
         datasize(1:MDIM)=blkLimitsGC(HIGH,1:MDIM)-blkLimitsGC(LOW,1:MDIM)+1
         ilo = blkLimits(LOW,IAXIS)
         ihi = blkLimits(HIGH,IAXIS) 
         jlo = blkLimits(LOW,JAXIS)
         jhi = blkLimits(HIGH,JAXIS) 
         klo = blkLimits(LOW,KAXIS)
         khi = blkLimits(HIGH,KAXIS)
        call Grid_getBlkPtr(blockID, solnVec)
        call Grid_getBlkPtr(blockID, scrchPtr, SCRATCH_CTR)

        call Diffuse_getQOhm(blockID, solnVec, scrchPtr(QOHM_SCRATCH_CENTER_VAR,:,:,:))

        do k = klo, khi+K3D
           do j = jlo, jhi+K2D
              do i = ilo, ihi+1
                 xdens = solnVec(DENS_VAR,i,j,k)
                 Qohm = dt/xdens * (1.-theta)*scrchPtr(QOHM_SCRATCH_CENTER_VAR,i,j,k)

                 solnVec(ENER_VAR,i,j,k) = solnVec(ENER_VAR,i,j,k) + Qohm

#ifdef FLASH_3T
                 solnVec(EELE_VAR,i,j,k) = solnVec(EELE_VAR,i,j,k) + Qohm
#else
                 solnVec(EINT_VAR,i,j,k) = solnVec(EINT_VAR,i,j,k) + Qohm
#endif
              end do
           end do
        end do
        call Grid_releaseBlkPtr(blockID, solnVec)
        call Grid_releaseBlkPtr(blockID, scrchPtr, SCRATCH_CTR)
     end do  !! block loop


!! ********************************************************* !!
!!                                                           !!
!!   3. Diffuse zone-centered B-fields (HYPRE does an        !!
!!      implicit solve of magnetic diffusion equation)       !!
!!                                                           !!
!! ********************************************************* !!
     call Diffuse_setContextInfo(group=0, component=MAGX_VAR)

     if (diff_resistivityForm == PARALLEL) then
        ! We're only using parallel component, so limit this component.
        call Diffuse_fluxLimiter(cvarPARRES, MAGX_VAR, FLLM_VAR, &
             diff_magFlMode, blockCount, blockList)
     else
        ! Perpendicular resistivity is larger, so we limit the flux
        ! by limiting this component. Parallel resistivity is
        ! then scaled by the same factor to maintain anisotropy.
        call Diffuse_fluxLimiter(cvarPERPRES, MAGX_VAR, FLLM_VAR, &
             diff_magFlMode, blockCount, blockList)
        do lb = 1, blockCount
           blockID = blockList(lb)
           call Grid_getBlkPtr(blockID, solnVec)
           solnVec(cvarPARRES,:,:,:) = solnVec(cvarPARRES,:,:,:)*solnVec(FLLM_VAR,:,:,:)
           call Grid_releaseBlkPtr(blockID, solnVec)
        enddo
     end if

     if (diff_geometry == CYLINDRICAL) then
        do lb = 1, blockCount
           blockID = blockList(lb)
           call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)
           call Grid_getBlkPtr(blockID, solnVec)

           if (diff_geometry == CYLINDRICAL) then
              ! diffuse B_phi/r
              allocate (xCenter(blkLimitsGC(HIGH, IAXIS)))
              call Grid_getCellCoords(IAXIS, blockID, CENTER, .true., xCenter, blkLimitsGC(HIGH, IAXIS))
              do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)
                 do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
                    if ( diff_magUseAngularField ) then
                       solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k) = &
                             solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k)/ &
                             xCenter(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS))
                    else  
                       solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k) = &
                             solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k)* &
                             xCenter(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS))
                    endif
                 end do
              end do
              deallocate (xCenter)
           end if
           call Grid_releaseBlkPtr(blockID, solnVec)
        end do  !! block loop
        if (diff_splitMagZ) then
           call adjustMagZBC(diff_magZ%bcTypes, diff_magZ%bcValues, xDomain, before=.true.)
        else
           call adjustMagZBC(diff_mag%bcTypes, diff_mag%bcValues, xDomain, before=.true.)
        endif
     endif

     !! All B-field components will be solved with this call
     if (diff_splitMagZ) then
        if (.not. diff_magzOnly) call Diffuse_solve(diff_mag, dt)
        call Diffuse_solve(diff_magZ, dt)
     else
        call Diffuse_solve(diff_mag, dt)
     endif

     if (diff_geometry == CYLINDRICAL) then
        do lb = 1, blockCount
           blockID = blockList(lb)
           call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)
           call Grid_getBlkPtr(blockID, solnVec)

         if (diff_geometry == CYLINDRICAL) then
            ! diffuse B_phi/r
            allocate (xCenter(blkLimitsGC(HIGH, IAXIS)))
            call Grid_getCellCoords(IAXIS, blockID, CENTER, .true., xCenter, blkLimitsGC(HIGH, IAXIS))
            do k = blkLimits(LOW, KAXIS), blkLimits(HIGH, KAXIS)
               do j = blkLimits(LOW, JAXIS), blkLimits(HIGH, JAXIS)
                  if (diff_magUseAngularField) then
                     solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k) = &
                           solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k)* &
                           xCenter(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS))
                  else
                     solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k) = &
                           solnVec(MAGZ_VAR, blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS), j, k)/ &
                           xCenter(blkLimits(LOW, IAXIS):blkLimits(HIGH, IAXIS))
                  endif
               end do
            end do
            deallocate (xCenter)
         end if
         call Grid_releaseBlkPtr(blockID, solnVec)
      end do  !! block loop


        if (diff_splitMagZ) then
           call adjustMagZBC(diff_magZ%bcTypes, diff_magZ%bcValues, xDomain, before=.false.)
        else
           call adjustMagZBC(diff_mag%bcTypes, diff_mag%bcValues, xDomain, before=.false.)
        endif
   end if

     !! Make sure guard cells are filled with the new B-fields
     gcmask(:) = .FALSE.
     gcmask(MAGX_VAR) = .TRUE.
     gcmask(MAGY_VAR) = .TRUE.
     gcmask(MAGZ_VAR) = .TRUE.
     ! call Grid_fillGuardCells(CENTER,ALLDIR)
     call Grid_fillGuardCells(CENTER,ALLDIR,masksize=NUNK_VARS, &
          mask=gcmask,selectBlockType=LEAF,doLogMask=.NOT.gcMaskLogged)   



#if NFACE_VARS > 0

    if (diff_staggeredUpdate) then
       call diff_staggeredDivB(blockCount, blockList, dt, theta, .true.)
    else
       ! reconstruct face-fields from cell-centered ones
       call diff_getFaceFields(blockCount, blockList)
    endif

#endif // NFACE_VARS > 0

!! ********************************************************* !!
!!                                                           !!
!!   6. Update zone-centered B-fields and energies           !!
!!      - zone-centered B-fields are averages of the new     !!
!!        face-centered values                               !!
!!        (only done when doing a face-field update of B)    !!
!!      - the total energy is updated from old and new       !!
!!        cell-centered Ohmic heating making it implicit     !!
!!        like the diffusion solve                           !!
!!                                                           !!
!! ********************************************************* !!

     do lb = 1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        ilo = blkLimits(LOW,IAXIS)
        ihi = blkLimits(HIGH,IAXIS) 
        jlo = blkLimits(LOW,JAXIS)
        jhi = blkLimits(HIGH,JAXIS) 
        klo = blkLimits(LOW,KAXIS)
        khi = blkLimits(HIGH,KAXIS)
 

        call Grid_getDeltas(blockID, del)
        dx = del(IAXIS)
        dy = del(JAXIS)
        dz = del(KAXIS)


        call Grid_getBlkPtr(blockID, solnVec)
        call Grid_getBlkPtr(blockID, scrchPtr, SCRATCH_CTR)
        call Grid_getBlkPtr(blockID,facexData,FACEX)
        call Grid_getBlkPtr(blockID,faceyData,FACEY)
        if (NDIM == 3) call Grid_getBlkPtr(blockID,facezData,FACEZ)

        call Diffuse_getQOhm(blockID, solnVec, scrchPtr(QOHM_SCRATCH_CENTER_VAR,:,:,:))
        calcOhmicHeatingBlk = .false.
        if (diff_geometry /= CARTESIAN) then
          allocate(xCenter(blkLimitsGC(HIGH,IAXIS)))
          call Grid_getCellCoords(IAXIS,blockID, CENTER,.true.,xCenter, blkLimitsGC(HIGH,IAXIS))
          call Grid_getDeltas(blockID, del)
          dx = del(IAXIS)

        else
          rc = 1.
          rm = 1.
          rp = 1.
        endif

        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 if (diff_geometry == CYLINDRICAL) then
                   rc = abs(xCenter(i))
                   rc = 1./rc
                   rp = abs(xCenter(i) + 0.5*dx)
                   rm = abs(xCenter(i) - 0.5*dx)
                 endif
#if NFACE_VARS > 0
                 solnVec(MAGX_VAR,i,j,k) = 0.5*(facexData(MAG_FACE_VAR,i,j,k)*rm + facexData(MAG_FACE_VAR,i+1,j,k)*rp)*rc
                 solnVec(MAGY_VAR,i,j,k) = 0.5*(faceyData(MAG_FACE_VAR,i,j,k) + faceyData(MAG_FACE_VAR,i,j+1,k))
                 if (NDIM == 3) &
                    solnVec(MAGZ_VAR,i,j,k) = 0.5*(facezData(MAG_FACE_VAR,i,j,k) + facezData(MAG_FACE_VAR,i,j,k+1))
#endif
                 xdens = solnVec(DENS_VAR,i,j,k)
                 solnVec(MAGP_VAR,i,j,k) = 0.5*dot_product(solnVec(MAGX_VAR:MAGZ_VAR,i,j,k),&
                                                           solnVec(MAGX_VAR:MAGZ_VAR,i,j,k)) 


#if NFACE_VARS > 0
#ifdef DIVB_VAR
                 solnVec(DIVB_VAR,i,j,k)= &
                      (facexData(MAG_FACE_VAR,i+1,j,  k  )*rp - facexData(MAG_FACE_VAR,i,j,k)*rm)/dx*rc &
                    + (faceyData(MAG_FACE_VAR,i,  j+1,k  ) - faceyData(MAG_FACE_VAR,i,j,k))/dy
#endif
#if NDIM == 3
                 solnVec(DIVB_VAR,i,j,k)= solnVec(DIVB_VAR,i,j,k) &
                    + (facezData(MAG_FACE_VAR,i,  j,  k+1) - facezData(MAG_FACE_VAR,i,j,k))/dz
#endif
#endif // NFACE_VARS > 0

                 !! Force Ohmic heating to be zero for vacuum regions
                 !! (we can skip all of the energy calculation below)
                 !! DEV: we should really introduce a switch for this
                 calcOhmicHeating = .true.
                 if (xdens <= vacDens) then
                    if (vacSpecVar /= NONEXISTENT) then
                       if (solnVec(vacSpecVar,i,j,k) > vacFrac) then
                          calcOhmicHeating = .false.
                       endif
                    else
                       calcOhmicHeating = .false.
                    endif
                 endif

                 if (calcOhmicHeating) then
                    calcOhmicHeatingBlk = .true.

                    !! Energy variables in solnVec are mass weighted
                    !! Qohm = (j . E)*dt/xdens to be added to total and internal energies
                    Qohm = dt/xdens * theta*scrchPtr(QOHM_SCRATCH_CENTER_VAR,i,j,k)

#ifdef QOHM_VAR
                    solnVec(QOHM_VAR, i,j,k) = Qohm
#endif
                    
                    solnVec(ENER_VAR,i,j,k) = solnVec(ENER_VAR,i,j,k) + Qohm

#ifdef FLASH_3T
                    solnVec(EELE_VAR,i,j,k) = solnVec(EELE_VAR,i,j,k) + Qohm
#else
                    solnVec(EINT_VAR,i,j,k) = solnVec(EINT_VAR,i,j,k) + Qohm
#endif

                    !! Abort if energy has become negative
                    !if (solnVec(ENER_VAR,i,j,k) < 0.) then
                    !   call Driver_abortFlash("ERROR: diff_advanceMag has calculated a negative &
                    !      energy! This may be avoidable by lowering the time step.")
                    !endif
                 endif  !! if calcOhmicHeating
     
              end do
           end do
        end do

        call Grid_releaseBlkPtr(blockID, solnVec)
        if (allocated(xCenter)) deallocate(xCenter)

#if NFACE_VARS > 0
        call Grid_releaseBlkPtr(blockID, facexData, FACEX)
        call Grid_releaseBlkPtr(blockID, faceyData, FACEY)
        if (NDIM == 3) call Grid_releaseBlkPtr(blockID, facezData, FACEZ)
#endif


        !! With the new electron internal energy, a call to Eos will
        !! update the temperatures, pressures, and total internal energy
        !! We can skip this step if Ohmic heating was never calculated
        !! anywhere within the current block.
        if (calcOhmicHeatingBlk) then
#ifdef FLASH_3T
           EosMode = MODE_DENS_EI_GATHER
#else
           EosMode = MODE_DENS_EI
#endif
           call Eos_wrapped(EosMode, blkLimits, blockList(lb))         
        endif

    end do  !! block loop
     ! deallocate(blkdat)

     !! Re-update the guard cells
     ! call Grid_fillGuardCells(CENTER,ALLDIR)

  end if  !! if resistivitySolver == IMPLCT or RES_HYBRID


  if (.NOT.gcMaskLogged) then
     gcMaskLogged = .TRUE.
  end if
  
  call Timers_stop ("diff_advanceMag")
  
  return
 
  contains

     subroutine adjustMagZBC(bcTypes, bcValues, xDomain, before)
           implicit none
           integer, dimension(:,:,:), intent(IN) :: bcTypes
           real, dimension(:,:,:), intent(INOUT) :: bcValues
           real, dimension(2), intent(IN) :: xDomain
           logical, intent(IN) :: before

           integer :: dim, edge

           dim = 1
           edge = 2

           if (before) then
              if (bcTypes(dim, diff_magzVar, edge) == GRID_PDE_BND_DIRICHLET) then
                 if (diff_magUseAngularField) then
                    bcValues(dim, diff_magzVar, edge) = bcValues(dim, diff_magzVar, edge)/(max(xDomain(edge), 1.e-36))
                 else
                    bcValues(dim, diff_magzVar, edge) = bcValues(dim, diff_magzVar, edge)*xDomain(edge)
                 endif
              endif
              return
           endif

           if (bcTypes(dim, diff_magzVar, edge) == GRID_PDE_BND_DIRICHLET) then
              if (diff_magUseAngularField) then
                 bcValues(dim, diff_magzVar, edge) = bcValues(dim, diff_magzVar, edge)*xDomain(edge)
              else
                 bcValues(dim, diff_magzVar, edge) = bcValues(dim, diff_magzVar, edge)/(max(xDomain(edge), 1.e-36))
              endif
           endif

     end subroutine adjustMagZBC

  
end subroutine diff_advanceMag
  
