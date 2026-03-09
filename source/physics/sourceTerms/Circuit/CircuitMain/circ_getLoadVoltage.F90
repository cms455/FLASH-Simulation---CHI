!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/circ_getLoadVoltage
!!
!! NAME
!!  circ_getLoadVoltage
!!
!!
!! SYNOPSIS
!!  circ_getLoadVoltage(integer(IN) :: blkcnt,
!!                      integer(IN) :: blklst(blkcnt),
!!                         real(IN) :: stime,
!!                         real(IN) :: dtOld,
!!                      real(INOUT) :: Vt)
!!
!! DESCRIPTION
!!  Calculates induced load voltage for circuit model.
!!
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  stime - current simulation time
!!  dtOld - previous time step
!!  Vt    - induced target (load) voltage
!!
!!***

subroutine circ_getLoadVoltage(blkcnt, blklst, stime, dtOld, Vt)
  use Circuit_data, ONLY : circ_useFluxVtMethod, circ_fluxOld, circ_emagOld, &
                           circ_globalComm, circ_IloadOld, circ_cylLength
  use Grid_interface,  ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, &
                              Grid_getSingleCellVol, Grid_releaseBlkPtr
  use Diffuse_interface, ONLY : Diffuse_getQOhm
  use Grid_data, ONLY : gr_geometry						  
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(in) :: stime
  real, intent(in) :: dtOld
  real, intent(inout) :: Vt

  real :: fluxNew, emagNew, lsumQ, gsumQ, dvol, KE, & 
          gfact, vel(3), JxB(3)
  integer :: point(MDIM)
  integer :: lb, blockID, ilo, ihi, jlo, jhi, klo, khi, i, j, k, error
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real, pointer, dimension(:,:,:,:) :: solnData, scrchPtr
  ! real, allocatable, dimension(:,:,:) :: QOhm   !! cell-centered j . E
  real :: cylLength
  real, parameter :: eps=1.e-36

  !! If the volume routine has not been altered, circ_cylLength may need to be
  !! changed in flash.par to desired value for 1D sims. For NDIM > 1, it should remain 1.
  cylLength = 1.
  if (NDIM == 1) cylLength = circ_cylLength

  !! gfact is used to get sign of cross product right for cylindrical geometry
  gfact = 1.
  if (gr_geometry == CYLINDRICAL) gfact = 1.

  if (circ_useFluxVtMethod) then
     call circ_fluxCalc(blkcnt, blklst,fluxNew)
     if (stime==0.) circ_fluxOld = fluxNew
     Vt = (fluxNew - circ_fluxOld)/dtOld
     circ_fluxOld = fluxNew

  else
     !! Vt = d/dt(L*I) + R*I
     !! magnetic energy term L*I = 2*emag / I
     call circ_emagCalc(blkcnt, blklst,emagNew)
     if (stime==0.) circ_emagOld = emagNew
     Vt = 0.5*(emagNew - circ_emagOld)/dtOld
     circ_emagOld = emagNew

     !! resistive term R*I = sum(eta*J**2) / I
     lsumQ = 0.
     do lb = 1, blkcnt
        blockID = blklst(lb)
        call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
        call Grid_getBlkPtr(blockID,solnData,CENTER)

        ilo = blkLimitsGC(LOW,IAXIS)
        ihi = blkLimitsGC(HIGH,IAXIS) 
        jlo = blkLimitsGC(LOW,JAXIS)
        jhi = blkLimitsGC(HIGH,JAXIS) 
        klo = blkLimitsGC(LOW,KAXIS)
        khi = blkLimitsGC(HIGH,KAXIS)
        ! allocate(QOhm(ilo:ihi,jlo:jhi,klo:khi))
        ! QOhm = 0.
        ! call Diffuse_getQOhm(blockID, solnData, QOhm)
        call Grid_getBlkPtr(blockID, scrchPtr, SCRATCH_CTR)

        call Diffuse_getQOhm(blockID, solnData, scrchPtr(QOHM_SCRATCH_CENTER_VAR,:,:,:))

        do k=klo, khi
           do j=jlo, jhi
              do i=ilo, ihi
                 point(IAXIS) = i
                 point(JAXIS) = j
                 point(KAXIS) = k
                 call Grid_getSingleCellVol(blockID, EXTERIOR, point, dvol)
                 dvol = dvol*cylLength
                 lsumQ = lsumQ + scrchPtr(QOHM_SCRATCH_CENTER_VAR,i,j,k)*dvol

                 !! kinetic energy term from J x B
                 vel(1:3) = solnData(VELX_VAR:VELZ_VAR,i,j,k)
                 JxB(1) = gfact*(solnData(CURY_VAR,i,j,k)*solnData(MAGZ_VAR,i,j,k) - &
                                 solnData(CURZ_VAR,i,j,k)*solnData(MAGY_VAR,i,j,k))
                 JxB(2) = gfact*(solnData(CURZ_VAR,i,j,k)*solnData(MAGX_VAR,i,j,k) - &
                                 solnData(CURX_VAR,i,j,k)*solnData(MAGZ_VAR,i,j,k))
                 JxB(3) = gfact*(solnData(CURX_VAR,i,j,k)*solnData(MAGY_VAR,i,j,k) - &
                                 solnData(CURY_VAR,i,j,k)*solnData(MAGX_VAR,i,j,k))
                 KE = dot_product(vel(1:3),JxB(1:3))
                 lsumQ = lsumQ + KE*dvol
              end do
           end do
        end do
        call Grid_releaseBlkPtr(blockID,solnData,CENTER)
        ! deallocate(QOhm)
     end do

     !! Sum Ohmic heating + kinetic energy  and communicate result across all procs
     call MPI_AllReduce (lsumQ, gsumQ, 1, FLASH_REAL, MPI_SUM, circ_globalComm, error)
     gsumQ = gsumQ*1.e-7  !! erg to J

     !! combine magnetic energy and resistive terms
     Vt = Vt + gsumQ / (circ_IloadOld+eps)

  end if

  return
end subroutine circ_getLoadVoltage
