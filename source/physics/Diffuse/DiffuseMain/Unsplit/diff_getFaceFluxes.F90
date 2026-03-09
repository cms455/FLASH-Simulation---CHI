!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/diff_getFaceFluxes
!!
!!  NAME 
!!
!!  diff_computeAX
!!
!!  SYNOPSIS
!!
!!  diff_computeAX (integer, intent(IN)           :: blkLimits
!!                  integer, intent(IN)           :: blkLimitsGC
!!                  real,    intent(IN)           :: X    
!!                  real,    intent(OUT)          :: AX 
!!                  real,    intent(IN)           :: iFactorB  
!!                  real,    intent(IN)           :: iFactorA    
!!                  real,    intent(IN), OPTIONAL :: iFactorC 
!!                  real,    intent(IN)           :: del
!!                  real,    intent(IN)           :: dt
!!                  real,    intent(IN)           :: theta)
!!
!!
!!  DESCRIPTION 
!!      This routine computes AX, Jacobian free, as we do not have to store AX.
!!      The elements of A are built from FD of general diffusion/conduction equation      
!!
!!      A * dV/dt = d/dx(B*dV/dx) + d/dy(B*dV/dy) + d/dx(B*dV/dz) + C*V + D
!!
!!
!! ARGUMENTS
!!      
!!  blkLimits - integer index limits for the interior of the block
!!  blkLimitsGC -integer index limits for the whole block
!!  X - input vector
!!  AX - computed value to return
!!  iFactorA -    
!!  iFactorB -    
!!  iFactorC -    
!!  del -
!!  dt - 
!!  theta - 
!!      
!!
!! SIDE EFFECTS
!!      
!!  
!! NOTES
!!  This routine could be eliminated. It is ony used if diff_updEint is set to TRUE,
!!  which is not properly supported or tested and may not work at all.
!!
!!***

!!REORDER(4): solnData
subroutine diff_getFaceFluxes (blockCount, blockList, iVar, iFactorsB, mode, scalefactor) 
  
  
  use Grid_interface,   ONLY : Grid_getBlkPtr,     &
                               Grid_releaseBlkPtr, &                                
                               Grid_getDeltas,     &
                               Grid_getBlkData,    &
                               Grid_getBlkIndexLimits, &
                               Grid_putFluxData, &
                               Grid_getFluxData, &
                               GRID_PDE_DIFFCOEF_NCOMP
  use Timers_interface, ONLY : Timers_start, &
                               Timers_stop

  use Diffuse_data, ONLY     : diff_anisoCondForEle, diff_useCrossCond
  
  implicit none 
  
#include "Flash.h"
#include "constants.h"

  real, PARAMETER :: TINY = 1.e-30

  integer,intent(IN) :: blockCount
  integer,intent(IN) :: blockList(blockCount)
  integer,intent(IN) :: iVar 
  integer,intent(IN) :: iFactorsB(GRID_PDE_DIFFCOEF_NCOMP)
  integer,intent(IN) :: mode
  real,   intent(IN) :: scalefactor
  
  integer :: i,j,k  
  real, POINTER, DIMENSION(:,:,:,:) :: solnData, facexData, faceyData, facezData
  real, dimension(MDIM) :: del
  real, allocatable :: areaLeft(:,:,:)
  real :: avgFacB
  integer :: blkLimits  (2,MDIM)
  integer :: blkLimitsGC(2,MDIM)
  real :: dx,dy,dz
#ifdef FLASH_DIFFU_SUPPORTANISO
  real :: bx,by,bz,gradTdotb
  integer :: iv, iMyFactorB
  integer, parameter :: ivPARCOND=1, ivPERPCOND=2, ivCROSSCOND=3
#endif
  integer :: iFactorB, lastBComp
  integer :: blockID, lb
  logical :: doAnisoCond

  real, allocatable :: xflux(:,:,:,:)
  real, allocatable :: yflux(:,:,:,:)
  real, allocatable :: zflux(:,:,:,:)
  
  real, pointer, dimension(:,:,:,:) :: scrch_Ctr
  
  call Timers_start("diff_computeFluxes")

  doAnisoCond = (diff_anisoCondForEle .AND. size(iFactorsB,1) > 1 .AND. iFactorsB(2) > 0)
  if (doAnisoCond) then
     lastBComp = min(3,GRID_PDE_DIFFCOEF_NCOMP)
     if (diff_useCrossCond) lastBComp = min(2,GRID_PDE_DIFFCOEF_NCOMP)
  else
     iFactorB = iFactorsB(1)
  end if

  if (scalefactor .NE. 0.0) then

     do lb = 1, blockCount     
     
        blockID = blockList(lb)      
     
        call Grid_getBlkPtr(blockID,solnData)   

       ! Need B-field for anisotropic conduction
#if NFACE_VARS > 0
       if (doAnisoCond) then
          call Grid_getBlkPtr(blockID,facexData,FACEX)
          call Grid_getBlkPtr(blockID,faceyData,FACEY)
          if (NDIM == 3) call Grid_getBlkPtr(blockID,facezData,FACEZ)
       endif
#endif

        call Grid_getBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)          

        call Grid_getDeltas(blockID,del)     

        call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)     

        dx = del(IAXIS)
        dy = del(JAXIS)
        dz = del(KAXIS)

        !!-----------------------------------------------------------------------
        !!     1. COMPUTE THERMAL FLUXES.
        !!-----------------------------------------------------------------------

        allocate(areaLeft(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
             blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)))

        call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
             blkLimitsGC(LOW,:), areaLeft(:,:,:), blkLimitsGC(HIGH,:))

        !! Zero the fluxes.
        if (mode == 0) then
           scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,:,:,:) = 0.0
#if NDIM >= 2
           scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,:,:,:) = 0.0
#if NDIM == 3
           scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,:,:,:) = 0.0
#endif
#endif
        end if


        do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)+1

                 ! For anisotropic conduction, heat flux equation becomes:
                 ! q = (kappa_perp - kappa_par)*b*(gradT dot b) - kappa_perp*gradT - kappa_cross*(b cross gradT)
                 ! where b is unit vector in direction of B-field
                 if (doAnisoCond) then
#ifdef FLASH_DIFFU_SUPPORTANISO
                    ! calculate (gradT dot b)
                    bx = facexData(MAG_FACE_VAR,i,j,k)
                    by = 0.25*(faceyData(MAG_FACE_VAR,i,j,k) + faceyData(MAG_FACE_VAR,i,j+1,k) + &
                         faceyData(MAG_FACE_VAR,i-1,j,k) + faceyData(MAG_FACE_VAR,i-1,j+1,k))
                    bz = 0.5*(solnData(MAGZ_VAR,i,j,k)+solnData(MAGZ_VAR,i-1,j,k))
#if NDIM == 3
                    bz = 0.25*(facezData(MAG_FACE_VAR,i,j,k) + facezData(MAG_FACE_VAR,i,j,k+1) + &
                         facezData(MAG_FACE_VAR,i-1,j,k) + facezData(MAG_FACE_VAR,i-1,j,k+1))
#endif
                    bx = bx/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    by = by/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    bz = bz/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    gradTdotb = bx*(solnData(iVar,i,j,k)-solnData(iVar,i-1,j,k))*areaLeft(i,j,k)/dx + &
                                by*0.25*(solnData(iVar,i-1,j+1,k)+solnData(iVar,i,j+1,k) - &
                                    solnData(iVar,i-1,j-1,k)-solnData(iVar,i,j-1,k))*areaLeft(i,j,k)/dy + &
                                bz*0.25*(solnData(iVar,i-1,j,k+1)+solnData(iVar,i,j,k+1) - &
                                    solnData(iVar,i-1,j,k-1)-solnData(iVar,i,j,k-1))*areaLeft(i,j,k)/dz 

                    do iv = 1, lastBComp
                       iMyFactorB = iFactorsB(iv)
                       if (iMyFactorB < 1) CYCLE
                       avgFacB = 0.5*(solnData(iMyFactorB,i,j,k)+solnData(iMyFactorB,i-1,j,k))*scalefactor
                       select case (iv)
                       case(ivPARCOND)
                          scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*bx*gradTdotb
                       case(ivPERPCOND)
                          scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) + &
                               avgFacB*bx*gradTdotb
                          scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*(solnData(iVar,i,j,k)-solnData(iVar,i-1,j,k))*areaLeft(i,j,k)/dx
                       case(ivCROSSCOND)
                          scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*0.25*areaLeft(i,j,k)*(by*(solnData(iVar,i-1,j,k+1)+solnData(iVar,i,j,k+1) - &
                                                                 solnData(iVar,i-1,j,k-1)-solnData(iVar,i,j,k-1))/dz - &
                                                             bz*(solnData(iVar,i-1,j+1,k)+solnData(iVar,i,j+1,k) - &
                                                                 solnData(iVar,i-1,j-1,k)-solnData(iVar,i,j-1,k))/dy)
                       end select
                    end do
#endif
                 else
                    avgFacB = 0.5*(solnData(iFactorB,i,j,k)+solnData(iFactorB,i-1,j,k))*scalefactor
                    scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,i,j,k) - &
                         avgFacB*(solnData(iVar,i,j,k)-solnData(iVar,i-1,j,k))*areaLeft(i,j,k)/dx
                 end if

              enddo
           end do
        end do


#if NDIM >= 2
        call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
             blkLimitsGC(LOW,:), areaLeft(:,:,:), blkLimitsGC(HIGH,:))

        do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)+1
              do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

                 if (doAnisoCond) then
#ifdef FLASH_DIFFU_SUPPORTANISO
                    ! calculate (gradT dot b)
                    by = faceyData(MAG_FACE_VAR,i,j,k)
                    bx = 0.25*(facexData(MAG_FACE_VAR,i,j,k) + facexData(MAG_FACE_VAR,i+1,j,k) + &
                         facexData(MAG_FACE_VAR,i,j-1,k) + facexData(MAG_FACE_VAR,i+1,j-1,k))
                    bz = 0.5*(solnData(MAGZ_VAR,i,j,k)+solnData(MAGZ_VAR,i,j-1,k))
#if NDIM == 3
                    bz = 0.25*(facezData(MAG_FACE_VAR,i,j,k) + facezData(MAG_FACE_VAR,i,j,k+1) + &
                         facezData(MAG_FACE_VAR,i,j-1,k) + facezData(MAG_FACE_VAR,i,j-1,k+1))
#endif
                    bx = bx/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    by = by/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    bz = bz/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    gradTdotb = by*(solnData(iVar,i,j,k)-solnData(iVar,i,j-1,k))*areaLeft(i,j,k)/dy + &
                                bx*0.25*(solnData(iVar,i+1,j-1,k)+solnData(iVar,i+1,j,k) - &
                                    solnData(iVar,i-1,j-1,k)-solnData(iVar,i-1,j,k))*areaLeft(i,j,k)/dx + &
                                bz*0.25*(solnData(iVar,i,j-1,k+1)+solnData(iVar,i,j,k+1) - &
                                    solnData(iVar,i,j-1,k-1)-solnData(iVar,i,j,k-1))*areaLeft(i,j,k)/dz 

                    do iv = 1, lastBComp
                       iMyFactorB = iFactorsB(iv)
                       if (iMyFactorB < 1) CYCLE
                       avgFacB = 0.5*(solnData(iMyFactorB,i,j,k)+solnData(iMyFactorB,i,j-1,k))*scalefactor              
                       select case (iv)
                       case(ivPARCOND)
                          scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*by*gradTdotb
                       case(ivPERPCOND)
                          scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) + &
                               avgFacB*by*gradTdotb
                          scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*(solnData(iVar,i,j,k)-solnData(iVar,i,j-1,k))*areaLeft(i,j,k)/dy
                       case(ivCROSSCOND)
                          scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*0.25*areaLeft(i,j,k)*(bz*(solnData(iVar,i+1,j-1,k)+solnData(iVar,i+1,j,k) - &
                                                                 solnData(iVar,i-1,j-1,k)-solnData(iVar,i-1,j,k))/dx - &
                                                             bx*(solnData(iVar,i,j-1,k+1)+solnData(iVar,i,j,k+1) - &
                                                                 solnData(iVar,i,j-1,k-1)-solnData(iVar,i,j,k-1))/dz)
                       end select
                    end do
#endif
                 else
                    avgFacB = 0.5*(solnData(iFactorB,i,j,k)+solnData(iFactorB,i,j-1,k))*scalefactor
                    scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,i,j,k) - &
                         avgFacB*(solnData(iVar,i,j,k)-solnData(iVar,i,j-1,k))*areaLeft(i,j,k)/dy
                 end if
              enddo
           end do
        end do


#if NDIM == 3

        call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
             blkLimitsGC(LOW,:), areaLeft(:,:,:), blkLimitsGC(HIGH,:))

        do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)+1
           do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

                 if (doAnisoCond) then
#ifdef FLASH_DIFFU_SUPPORTANISO
                    ! calculate (gradT dot b)
                    bz = facezData(MAG_FACE_VAR,i,j,k)
                    by = 0.25*(faceyData(MAG_FACE_VAR,i,j,k) + faceyData(MAG_FACE_VAR,i,j+1,k) + &
                         faceyData(MAG_FACE_VAR,i,j,k-1) + faceyData(MAG_FACE_VAR,i,j+1,k-1))
                    bx = 0.25*(facexData(MAG_FACE_VAR,i,j,k) + facexData(MAG_FACE_VAR,i+1,j,k) + &
                         facexData(MAG_FACE_VAR,i,j,k-1) + facexData(MAG_FACE_VAR,i+1,j,k-1))
                    bx = bx/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    by = by/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    bz = bz/sqrt(bx**2 + by**2 + bz**2 + TINY)
                    gradTdotb = bz*(solnData(iVar,i,j,k)-solnData(iVar,i,j,k-1))*areaLeft(i,j,k)/dz + &
                                by*0.25*(solnData(iVar,i,j+1,k-1)+solnData(iVar,i,j+1,k) - &
                                    solnData(iVar,i,j-1,k-1)-solnData(iVar,i,j-1,k))*areaLeft(i,j,k)/dy + &
                                bx*0.25*(solnData(iVar,i+1,j,k-1)+solnData(iVar,i+1,j,k) - &
                                    solnData(iVar,i-1,j,k-1)-solnData(iVar,i-1,j,k))*areaLeft(i,j,k)/dx 

                    do iv = 1, lastBComp
                       iMyFactorB = iFactorsB(iv)
                       if (iMyFactorB < 1) CYCLE
                       avgFacB = 0.5*(solnData(iMyFactorB,i,j,k)+solnData(iMyFactorB,i,j,k-1))*scalefactor              
                       select case (iv)
                       case(ivPARCOND)
                          scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*bz*gradTdotb
                       case(ivPERPCOND)
                          scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) + &
                               avgFacB*bz*gradTdotb
                          scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*(solnData(iVar,i,j,k)-solnData(iVar,i,j,k-1))*areaLeft(i,j,k)/dz
                       case(ivCROSSCOND)
                          scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) - &
                               avgFacB*0.25*areaLeft(i,j,k)*(bx*(solnData(iVar,i,j+1,k-1)+solnData(iVar,i,j+1,k) - &
                                                                 solnData(iVar,i,j-1,k-1)-solnData(iVar,i,j-1,k))/dy - &
                                                             by*(solnData(iVar,i+1,j,k-1)+solnData(iVar,i+1,j,k) - &
                                                                 solnData(iVar,i-1,j,k-1)-solnData(iVar,i-1,j,k))/dx)
                       end select
                    end do
#endif
                 else
                    avgFacB = 0.5*(solnData(iFactorB,i,j,k)+solnData(iFactorB,i,j,k-1))*scalefactor
                    scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) = scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,i,j,k) - & 
                         avgFacB*(solnData(iVar,i,j,k)-solnData(iVar,i,j,k-1))*areaLeft(i,j,k)/dz              
                 end if
              enddo
           end do
        end do

#endif     
#endif    

        deallocate (areaLeft)     

        call Grid_releaseBlkPtr(blockID,solnData)   

#if NFACE_VARS > 0
       if (doAnisoCond) then
          call Grid_releaseBlkPtr(blockID,facexData,FACEX)
          call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
          if (NDIM == 3) call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
       endif
#endif
        call Grid_releaseBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)          

     end do

  else if (mode==0) then                           ! and scalefactor==0

     ! much simplified loop
     do lb = 1, blockCount     
        blockID = blockList(lb)      
        call Grid_getBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)          
        !!-----------------------------------------------------------------------
        !!     ZERO OUT SCRATCH VARS FOR THERMAL FLUXES.
        !!-----------------------------------------------------------------------
        scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,:,:,:) = 0.0
#if NDIM >= 2
        scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,:,:,:) = 0.0
#if NDIM == 3
        scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,:,:,:) = 0.0
#endif
#endif
        call Grid_releaseBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)          
     end do

  end if

  !!-----------------------------------------------------------------------
  !!     2. DO FLUX CONSERVATION IF NEEDED
  !!-----------------------------------------------------------------------
  
#ifdef FLASH_GRID_PARAMESH
  
  if (mode == 1) then
     

     do lb = 1, blockCount     
        
        blockID = blockList(lb)      
        
        call Grid_getBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)          
        
        call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)
        
        allocate(xflux(NFLUXES,blkLimitsGC(HIGH,IAXIS),   &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
     
        allocate(yflux(NFLUXES,blkLimitsGC(HIGH,IAXIS),   &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        
        allocate(zflux(NFLUXES,blkLimitsGC(HIGH,IAXIS),   &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))        
        
        xflux(1,:,:,:) =  scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,:,:,:)
        call Grid_putFluxData(blockID,IAXIS,xflux,blkLimitsGC(HIGH,:))  
        
#if NDIM >= 2
        yflux(1,:,:,:) =  scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,:,:,:)
        call Grid_putFluxData(blockID,JAXIS,yflux,blkLimitsGC(HIGH,:))
        
#if NDIM ==3
        zflux(1,:,:,:) =  scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,:,:,:)             
        call Grid_putFluxData(blockID,KAXIS,zflux,blkLimitsGC(HIGH,:)) 
#endif
        
#endif     
        deallocate (xflux)
        deallocate (yflux)
        deallocate (zflux)
        
        call Grid_releaseBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)     
        
     end do
     
     call Grid_conserveFluxes(ALLDIR, 0)  
     
     
     do lb = 1, blockCount     
        
        blockID = blockList(lb)      
        
        call Grid_getBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)          
        
        call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)
     
        allocate(xflux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(yflux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        allocate(zflux(NFLUXES,blkLimitsGC(HIGH,IAXIS), &
             blkLimitsGC(HIGH,JAXIS),blkLimitsGC(HIGH,KAXIS)))
        
        call Grid_getFluxData(blockID,IAXIS,xflux,blkLimitsGC(HIGH,:))          
        
        scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,blkLimits(LOW, IAXIS),:,:) = xflux(1,blkLimits(LOW,IAXIS),:,:)
        scrch_Ctr(DFLX_SCRATCH_CENTER_VAR,blkLimits(HIGH,IAXIS)+1,:,:) = xflux(1,blkLimits(HIGH,IAXIS)+1,:,:)

#if NDIM >= 2
        call Grid_getFluxData(blockID,JAXIS,yflux,blkLimitsGC(HIGH,:))          
        scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,:,blkLimits(LOW, JAXIS),:) = yflux(1,:,blkLimits(LOW,JAXIS),:)
        scrch_Ctr(DFLY_SCRATCH_CENTER_VAR,:,blkLimits(HIGH,JAXIS)+1,:) = yflux(1,:,blkLimits(HIGH,JAXIS)+1,:)

#if NDIM == 3
        call Grid_getFluxData(blockID,KAXIS,zflux,blkLimitsGC(HIGH,:))          
        scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,:,:,blkLimits(LOW, KAXIS))   = zflux(1,:,:,blkLimits(LOW,KAXIS))
        scrch_Ctr(DFLZ_SCRATCH_CENTER_VAR,:,:,blkLimits(HIGH,KAXIS)+1) = zflux(1,:,:,blkLimits(HIGH,KAXIS)+1)
#endif
        
#endif               
        
        deallocate (xflux)
        deallocate (yflux)
        deallocate (zflux)
     
        call Grid_releaseBlkPtr(blockID,scrch_Ctr,SCRATCH_CTR)     
     
     end do
     
  end if
     
#endif  
  
  
  call Timers_stop("diff_computeFluxes")       
  
end subroutine diff_getFaceFluxes
