!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/MHD/diff_getEdgeEfields
!!
!!  NAME 
!!
!!  diff_advanceMag
!!
!!  SYNOPSIS
!!
!!  call diff_advanceMag(integer(IN)                  :: blockID,
!!                       real(IN), pointer(:,:,:,:)   ::       U,
!!                       real(IN), dimension(:,:,:)   :: blockEz,
!!                       real(IN), dimension(:,:,:)   :: blockEy,
!!                       real(IN), dimension(:,:,:)   :: blockEx)
!!
!!  DESCRIPTION 
!!      This routine calculates the edge averaged electric fields for magnetic diffusion
!!          either by explicitly computing the face electric fields and averaging as is done in hydro
!!          or from a parallel resistor model using Ampere's Law
!!      
!!
!!
!! ARGUMENTS
!!
!!  blockID     - The ID of the block we're calculating the fields for
!!  U           - pointer to the cell-centered UNK data on the block
!!  blockE[zyx] - the edge-averaged electric fields
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!! We calculate the electric field where 4 cells come together at an edge
!! They should be oriented so that the positive field points in a right hand circulation
!!
!!             +---------------------+---------------------+                           
!!             |                     |                     |         ^y                  
!!             |                     |                     |         |                  
!!             |                     |                     |         |__>               
!!             |                     |                     |        z   x               
!!             |        Ump          |        Upp          |                           
!!             |                     |                     |                           
!!             |                     |                     |         ^z                     
!!             |                     |                     |         |                      
!!             |                     |                     |      <__|                   
!!             |                     |                     |      x   y                 
!!             +---------------------o---------------------+                           
!!             |                     |E                    |                           
!!             |                     |                     |          ^z                    
!!             |                     |                     |          |                     
!!             |                     |                     |          |__>                  
!!             |        Umm          |        Upm          |         x   y                  
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             |                     |                     |                           
!!             +---------------------+---------------------+                           

!!
!!***

subroutine diff_getEdgeEfields(blockID, blkLimitsGC, U, blockEz, blockEy, blockEx)

    use Diffuse_data, only :  diff_resvar, diff_resistivityForm 
    use diff_magData, only : diff_minJ, diff_magHarmonicAvg
    use Grid_interface, only : Grid_getDeltas, Grid_getBlkIndexLimits
    use Driver_interface, only : Driver_abortFlash


#include "Flash.h"
#include "constants.h"

#define DIR_X 1
#define DIR_Y 2
#define DIR_Z 3

    implicit none
    integer, intent(IN) :: blockID
    integer, dimension(LOW:HIGH,MDIM), intent(IN) :: blkLimitsGC
    real, POINTER, dimension(:,:,:,:) :: U
#ifdef FIXEDBLOCKSIZE
          real, intent(OUT)           :: blockEz(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)

          real, intent(OUT), OPTIONAL :: blockEy(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)

          real, intent(OUT), OPTIONAL :: blockEx(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)
#else
          real, intent(OUT)           :: blockEz(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1, &
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )

          real, intent(OUT), OPTIONAL :: blockEy(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1,&
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )

          real, intent(OUT), OPTIONAL :: blockEx(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1, &
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )
#endif

  integer :: i,j,k
  integer :: ilo, jlo, klo
  integer :: ihi, jhi, khi
  integer, dimension(LOW:HIGH,MDIM) :: blkLimits, GCblkLimits
  real   , dimension(MDIM) :: del

    call Grid_getDeltas(blockID, del)
    call Grid_getBlkIndexLimits(blockID,blkLimits,GCblkLimits)
    ilo = blkLimits(LOW,IAXIS)
    ihi = blkLimits(HIGH,IAXIS) 
    jlo = blkLimits(LOW,JAXIS)
    jhi = blkLimits(HIGH,JAXIS) 
    klo = blkLimits(LOW,KAXIS)
    khi = blkLimits(HIGH,KAXIS)


    do k = klo, khi+K3D
       do j = jlo, jhi+K2D
          do i = ilo, ihi+1
             call calcEdgeField( blockEz(i,j,k), &
                   U(:,i-1,j-1,k), &
                   U(:,i  ,j-1,k), &
                   U(:,i  ,j  ,k), &
                   U(:,i-1,j  ,k), &
                   DIR_X,    DIR_Y &
                   )

#if NDIM > 2
             call calcEdgeField( blockEy(i,j,k), &
                   U(:,i-1,j,k-1), &
                   U(:,i-1,j,k  ), &
                   U(:,i  ,j,k  ), &
                   U(:,i  ,j,k-1), &
                   DIR_Z,    DIR_X &
                   )

             call calcEdgeField( blockEx(i,j,k), &
                   U(:,i,j-1,k-1), &
                   U(:,i,j  ,k-1), &
                   U(:,i,j  ,k  ), &
                   U(:,i,j-1,k  ), &
                   DIR_Y,    DIR_Z &
                   )
#endif
          enddo
       enddo
    enddo

    return

contains

    subroutine calcEdgeField(Efield, Umm, Upm, Upp, Ump, dir1, dir2)

        implicit none
        real, intent(OUT) :: Efield
        real, dimension(NUNK_VARS), intent(IN) :: Umm, Upm, Upp, Ump
        integer, intent(IN) :: dir1, dir2

        !In principle one might want to calculate this another way. We leave that flexibility here
        call  finiteDifference(Efield, Umm, Upm, Upp, Ump, dir1, dir2)

    endsubroutine calcEdgeField

    subroutine finiteDifference(Efield, Umm, Upm, Upp, Ump, dir1, dir2)
        
        implicit none
        real, intent(OUT) :: Efield
        real, dimension(NUNK_VARS), intent(IN) :: Umm, Upm, Upp, Ump
        integer, intent(IN) :: dir1, dir2

        real :: eta, dx1, dx2
        real :: B0, L0
        integer :: MAG1, MAG2

        dx1 = del(dir1)
        dx2 = del(dir2)

        MAG1 = MAGX_VAR + dir1 - 1
        MAG2 = MAGX_VAR + dir2 - 1
        B0 = SQRt(avgB(Upp,Upm,Ump,Umm)**2) + 1.e-36
        L0 = 0.5*(dx1 + dx2)

        eta = calcEdgeRes(Umm, Upm, Upp, Ump)
        Efield = 0.5*                                                           & 
            (                                                                   & 
                ( diff(Upp(MAG2), Ump(MAG2), dx1)  + diff(Upm(MAG2), Umm(MAG2), dx1) ) - &
                ( diff(Upp(MAG1), Upm(MAG1), dx2)  + diff(Ump(MAG1), Umm(MAG1), dx2) )   &
            )
      ! Efield = diff(Upp(MAG1), Upm(MAG1), dx2)
      ! if (abs(eta*Efield) > 1.e-10)print *, Efield, Efield/B0
      ! if (abs(Efield*L0/B0) < 1.e-12) Efield = 0.
        Efield = eta*Efield
        return
        
    endsubroutine finiteDifference

    function diff(f2, f1, del) result (df)

        implicit none

        real, intent(IN) :: f1, f2, del
        real :: df, f0

        ! f0 = 0.5*(abs(f1) + abs(f2)) + 1.e-36
        df = 1./del*(f2 - f1)
        ! if (abs(df) < diff_minJ) df = 0.
        return

    end function diff

    function avgB(U1, U2, U3, U4) result(B)

        implicit none

        real, dimension(NUNK_VARS), intent(IN) :: U1, U2, U3, U4
        integer :: var
        real :: B

        B = 0
        do var = MAGX_VAR, MAGZ_VAR
          B = B + 0.5*(U1(var) + U2(var) + U3(var) + U4(var) )**2
        enddo


        return
    end function avgB

    function calcEdgeRes(U1, U2, U3, U4) result(eta)

        implicit none

        real, dimension(NUNK_VARS), intent(IN) :: U1, U2, U3, U4
        real :: eta1, eta2, eta3, eta4
        real :: eta

        if (diff_resistivityForm == FULLANISO) then
            call Driver_abortFlash('FULLANISO not yet implemented for implicit magnetic resistivity')
        endif

        call getEta(U1, eta1)
        call getEta(U2, eta2)
        call getEta(U3, eta3)
        call getEta(U4, eta4)

        if (diff_magHarmonicAvg) then
            eta = 1./eta1 + 1./eta2 + 1./eta3 + 1./eta4
            eta = 4./eta
        else
            eta = 0.25*(eta1 + eta2 + eta3 + eta4)
        endif
        return
    end function calcEdgeRes

    subroutine getEta(soln, isoEta, aniEta)

        implicit none
        real, dimension(NUNK_VARS), intent(IN) :: soln
        real, intent(OUT) :: isoEta
        real, optional, intent(OUT) :: aniEta
        
        if (present(aniEta)) then
            isoEta = soln(RES2_VAR)
            aniEta = soln(RES1_VAR) - isoEta
            return
        endif
        
        isoEta = soln(diff_resVar)

        return
    end subroutine getEta

    subroutine parallelResistors(Efield, Umm, Upm, Upp, Ump, dir1, dir2)
        
        implicit none
        real, intent(OUT) :: Efield
        real, dimension(NUNK_VARS), intent(IN) :: Umm, Upm, Upp, Ump
        integer, intent(IN) :: dir1, dir2
        
    endsubroutine parallelResistors

end subroutine diff_getEdgeEfields
