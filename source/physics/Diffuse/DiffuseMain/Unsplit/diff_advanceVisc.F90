!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/diff_advanceVisc
!!
!!  NAME 
!!
!!  diff_advanceVisc
!!
!!  SYNOPSIS
!!
!!  call diff_advanceVisc(integer(IN)              :: blockCount,
!!                         integer(IN)                  :: blockList(blockCount),
!!                         real(IN)                     :: dt,
!!                         integer, OPTIONAL, intent(IN):: pass)
!!
!!  DESCRIPTION 
!!      This routine advances the viscous diffusion equation (i.e., viscosity).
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
!   dt           : The time step
!!  pass         : pass=1 directional order of solution sweep X-Y-Z, 
!!                 pass=2 directional order of solution sweep Z-Y-X.
!!  dt           - The time step
!!
!! SIDE EFFECTS
!!
!!  Updates certain variables in permanent UNK storage to contain the
!!  updated temperature and some auxiliaries.  Invokes a solver (of the Heat
!!  diffusion equation). On return,
!!     TEMP_VAR:  contains updated temperature for the current simulation time.
!!     EINT_VAR, ENER_VAR, PRES_VAR, etc.: updated accordingly by EOS call
!!
!!  May modify certain variables used for intermediate results by the solvers
!!  invoked. The list of variables depends on the Diffuse implementation.
!!  The following information is subject to change.
!!     COND_VAR:  contains conductivity that was passed to Grid_advanceDiffusion
!!  
!!  NOTES:
!!  
!!  The current implementation of Radiation diffusion is a Gray Approximation.
!!  Types: P1, Simple Diffusion, Flux limited Diffusion, P1/3 and Variable Eddington Factor (VEF)
!!  We have implemented Simple Diffusion.
!!
!!
!! NOTES
!!
!!  The interface of this subroutine must be explicitly known to code that
!!  calls it.  The simplest way to make it so is to have something like
!!    use diff_interface,ONLY: diff_advanceVisc
!!  in the calling routine.
!!***

!!REORDER(4): solnVec

#define DEBUG_GRID_GCMASK

subroutine diff_advanceVisc(blockCount,blockList,dt,pass)
  use Diffuse_data, ONLY: useDiffuse, useDiffuseVisc, diff_geometry
  use diff_saData, ONLY: diff_visc, diff_viscUseAngularMomentum

  use Eos_interface, ONLY : Eos_wrapped, Eos, Eos_getAbarZbar, Eos_getTempData
  use Driver_interface, ONLY : Driver_abortFlash
  use Timers_interface, ONLY : Timers_start, Timers_stop
  use Grid_interface, ONLY : Grid_getBlkPtr, Grid_releaseBlkPtr, &
      Grid_advanceDiffusion, Grid_getBlkIndexLimits, Grid_fillGuardCells, &
      Grid_getDeltas, GRID_PDE_BND_PERIODIC, GRID_PDE_BND_NEUMANN, &
      GRID_PDE_BND_DIRICHLET, &
      GRID_PDE_DIFFCOEF_NCOMP, &
      Grid_getCellCoords

  use Grid_data, ONLY : gr_imax
  use Viscosity_interface

#include "Flash.h"

#ifdef DEBUG_GRID_GCMASK
  use Logfile_interface, ONLY : Logfile_stampVarMask
#endif
  use Diffuse_interface, ONLY: Diffuse_solve, Diffuse_getQVisc

  implicit none

#include "constants.h"
#include "Flash_mpi.h"
#include "Eos.h"
#include "Eos_components.h"


  integer,intent(IN)                       :: blockCount
  integer,dimension(blockCount),intent(IN) :: blockList
  real,intent(in)                          :: dt
  integer, OPTIONAL, intent(IN)            :: pass
  
  integer :: Temptodiffuse, TempForEos, cvToUse
  integer :: firstComponent
  integer :: i,j,k,n
  integer :: lb, blockID
  integer :: bcTypes(6)
  integer :: mode, vecLen
  
  real    :: bcValues(3,3,2)
  real    :: viscDynamic, viscKinematic
  
  logical :: gcmask(NUNK_VARS)  
  logical :: mask(EOS_VARS+1:EOS_NUM)
  
  integer, dimension(2,MDIM):: blkLimitsGC, blkLimits
  real, POINTER, DIMENSION(:,:,:,:) :: solnVec  

  real :: mion
  real :: abar
  real :: QVisc
  real :: eVisc
  integer ::EosMode
  logical,save :: gcMaskLogged =.FALSE.
  integer, parameter :: viscvar=COND_VAR  
  integer :: nvars
  real :: hdt
  real, dimension(MDIM) :: del, idel
  integer :: sizeX
  real, allocatable :: xCoord(:)

  !=========================================================================  

  if (.not. useDiffuse) return  
  if (.not. useDiffuseVisc) return  

#ifdef FLASH_3T
           EosMode = MODE_DENS_EI_GATHER
#else
           EosMode = MODE_DENS_EI
#endif
  
  call Timers_start("diff_advanceVisc")

!     bcTypes(:) = diff_viscDomainBC(:,:,:)
!     bcValues = 0.

!     where (bcTypes == PERIODIC)
!        bcTypes = GRID_PDE_BND_PERIODIC
!     elsewhere (bcTypes == DIRICHLET)
!        bcTypes = GRID_PDE_BND_DIRICHLET
!        bcValues(2,:) = -1.0
!     elsewhere (bcTypes == OUTFLOW)
!        bcTypes = GRID_PDE_BND_NEUMANN
!     end where

     
     do lb = 1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID, solnVec)

        do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)                 
                 call Viscosity(solnVec(:,i,j,k), viscDynamic, viscKinematic, component=1)
                 solnVec(viscvar,i,j,k) = viscDynamic
                 solnVec(FLLM_VAR,i,j,k) = solnvec(PRES_VAR,i,j,k)                                  
#ifdef VISC_VAR
                 solnVec(VISC_VAR,i,j,k) = viscDynamic
#endif
              enddo
           enddo
        enddo
!        if (lb == 9) then
!           write(*,*) 'viscvar = ', lb, viscvar
!           write(*,'(8E25.15)') solnvec(viscvar,blkLimits(1,1):blkLimits(2,1),blkLimits(1,2):blkLimits(2,2),blkLimits(1,3):blkLimits(2,3))
 !       end if
           
        call Grid_releaseBlkPtr(blockID, solnVec)
     end do     

     call Grid_fillGuardCells(CENTER,ALLDIR) ! Do we only need to set guard cells for viscosity here?  or velocities as well?
         

     ! Do flux limiting
!     call Diffuse_applyGenericFluxLimiter(blockCount, blockList, diff_visc%iVar, diff_visc%FactorB, diff_visc%iFactorB, diff_visc%iFactorBMap, diff_visc%Flux, diff_visc%iFlux, diff_visc%mode)


!     call Grid_fillGuardCells(CENTER,ALLDIR) ! Do we only need to set guard cells for viscosity here?  or velocities as well?

     !Do half of the energy update
!     call Diffuse_doEnergyFluxes(blockCount, blockList, diff_visc%iVar, diff_visc%FactorB, diff_visc%iFactorB, diff_visc%iFactorBMap, .5*(/(1d0,i=1,size(diff_visc%iVar))/), diff_visc%iVar, dt)
     


     hdt=0.5*dt

     nvars=size(diff_visc%iVar)
     !! Get deltas
     do lb = 1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID, solnVec)
        
        call Grid_getDeltas(blockID,del)
        idel(1:NDIM)=1.0/del(1:NDIM)

        if (diff_geometry == CYLINDRICAL) then
           sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
           allocate(xCoord(sizeX))
           call Grid_getCellCoords(IAXIS,blockID,CENTER,.true.,xCoord,sizeX)
        end if
        
        do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)                 
#ifdef BDRY_VAR
                 if (solnvec(BDRY_VAR,i,j,k) > 0) then
!                     solnVec(diff_visc%iVar,i,j,k) = 0.
                     cycle
                 endif
#endif
                     if (diff_geometry == CYLINDRICAL) then
                        call Diffuse_getQVisc(nvars,solnVec,i,j,k,idel,QVisc,xCoord(i))
                     else
                        call Diffuse_getQVisc(nvars,solnVec,i,j,k,idel,QVisc)
                     end if
                     eVisc=QVisc*hdt/solnvec(DENS_VAR,i,j,k)                 
                     solnvec(EINT_VAR,i,j,k)=solnvec(EINT_VAR,i,j,k)+eVisc
                     solnvec(ENER_VAR,i,j,k)=solnvec(EINT_VAR,i,j,k) + &
                                             0.5*sum(solnvec(diff_visc%iVar,i,j,k)**2)
#ifdef EION_VAR
                     solnvec(EION_VAR,i,j,k)=solnvec(EION_VAR,i,j,k)+eVisc
#endif
#ifdef VELZ_VAR
                     if (diff_geometry==CYLINDRICAL .and. diff_viscUseAngularMomentum) solnvec(VELZ_VAR,i,j,k)=solnvec(VELZ_VAR,i,j,k)*xcoord(i)
#endif

             enddo
           enddo
        enddo
        call Grid_releaseBlkPtr(blockID, solnVec)
        if (diff_geometry == CYLINDRICAL) deallocate(xCoord)
     end do



! When using angular momentum in axisymmetry, we have to rescale dirichlet boundary conditions by 'r'
#ifdef VELZ_VAR
     if (diff_geometry == CYLINDRICAL .and. diff_viscUseAngularMomentum) then
        if (diff_visc%bctypes(1,3,2) == GRID_PDE_BND_DIRICHLET) then
           diff_visc%bcvalues(1,3,2)=diff_visc%bcvalues(1,3,2)*gr_imax
        else
!           call Driver_abortFlash("Axisymmetric simulations with diff_viscUseAngularMomentum cannot currently handle neumann boundary conditions")
        end if
     end if
#endif
        
     call Diffuse_solve(diff_visc, dt)

#ifdef VELZ_VAR
     if (diff_geometry == CYLINDRICAL .and. diff_viscUseAngularMomentum) then
        if (diff_visc%bctypes(1,3,2) == GRID_PDE_BND_DIRICHLET) then
           diff_visc%bcvalues(1,3,2)=diff_visc%bcvalues(1,3,2)/gr_imax
        else
!           call Driver_abortFlash("Axisymmetric simulations with diff_viscUseAngularMomentum cannot currently handle neumann boundary conditions")
        end if
     end if
#endif


     call Grid_fillGuardCells(CENTER,ALLDIR) ! Do we only need to set guard cells for viscosity here?  or velocities as well?


     !! Get deltas
     do lb = 1, blockCount
        blockID = blockList(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID, solnVec)
        
        call Grid_getDeltas(blockID,del)
        idel(1:NDIM)=1.0/del(1:NDIM)

        if (diff_geometry == CYLINDRICAL) then
           sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
           allocate(xCoord(sizeX))
           call Grid_getCellCoords(IAXIS,blockID,CENTER,.true.,xCoord,sizeX)
        end if
        
        do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)                 

#ifdef VELZ_VAR
                 if (diff_geometry==CYLINDRICAL .and. diff_viscUseAngularMomentum) solnvec(VELZ_VAR,i,j,k)=solnvec(VELZ_VAR,i,j,k)/xcoord(i)
#endif


#ifdef BDRY_VAR
                 if (solnvec(BDRY_VAR,i,j,k) > 0) then
!                     solnVec(diff_visc%iVar,i,j,k) = 0.
                     cycle
                 endif
#endif
                     if (diff_geometry == CYLINDRICAL) then
                        call Diffuse_getQVisc(nvars,solnVec,i,j,k,idel,QVisc,xCoord(i))
                     else
                        call Diffuse_getQVisc(nvars,solnVec,i,j,k,idel,QVisc)
                     end if
                     eVisc=QVisc*hdt/solnvec(DENS_VAR,i,j,k)
                     solnvec(EINT_VAR,i,j,k)=solnvec(EINT_VAR,i,j,k)+eVisc
                     solnvec(ENER_VAR,i,j,k)=solnvec(EINT_VAR,i,j,k) + &
                                             0.5*sum(solnvec(diff_visc%iVar,i,j,k)**2)
#ifdef EION_VAR
                     solnvec(EION_VAR,i,j,k)=solnvec(EION_VAR,i,j,k)+eVisc
#endif
              enddo
           enddo
        enddo
        call Grid_releaseBlkPtr(blockID, solnVec)
        if (diff_geometry == CYLINDRICAL) deallocate(xCoord)
     end do


     !Do the other half of the energy update
!     call Diffuse_doEnergyFluxes(blockCount, blockList, diff_visc%iVar, diff_visc%FactorB, diff_visc%iFactorB, diff_visc%iFactorBMap, .5*(/(1d0,i=1,size(diff_visc%iVar))/),  diff_visc%iVar, dt)


  call Timers_stop("diff_advanceVisc")

  ! ********************
  ! *                  *  
  ! *     CALL EOS     *
  ! *                  *
  ! ********************
  call Timers_start("Eos_wrapped")  
  do lb =1, blockCount
     blockID = blockList(lb)     
     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)                   
     call Eos_wrapped(EosMode, blkLimits, blockList(lb))         
  enddo  
  call Timers_stop("Eos_wrapped")
  
!  if (.NOT.gcMaskLogged) then
!     gcMaskLogged = .TRUE.
!  end if
  
  call Timers_stop ("diff_advanceVisc")
  
  return
  

end subroutine diff_advanceVisc
