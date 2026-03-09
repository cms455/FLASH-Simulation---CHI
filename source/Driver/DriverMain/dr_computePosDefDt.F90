!!****if* source/Driver/DriverMain/dr_computePosDefDt
!!
!! NAME
!!
!!  dr_computePosDefDt
!!
!!
!! SYNOPSIS
!!
!!  dr_computePosDefDt(integer(IN)    :: blockID,
!!                  real(IN)       :: uxgrid(GRID_ILO_GC:GRID_IHI_GC),
!!                  real(IN)       :: uygrid(GRID_JLO_GC:GRID_JHI_GC),
!!                  real(IN)       :: uzgrid(GRID_KLO_GC:GRID_KHI_GC),
!!                  integer(IN)    :: blkLimits(2,MDIM)
!!                  integer(IN)    :: blkLimitsGC(2,MDIM)
!!                  real,pointer   :: U(:,:,:,:),
!!                  real(INOUT)    :: dtCheck,
!!                  integer(INOUT) :: dtMinLoc(5),
!!                  real(INOUT), optional :: extraInfo)
!!  
!!
!! DESCRIPTION
!!
!!  This routine computes an addtional timestep limiter that tries to ensure
!!  quantities that are meant to be positive definite (actually, non-negative
!!  definite) stay so.
!!
!!  For each PD quantity, including the quantity "volume", in each cell:
!!  a worst-case estimate of outflux over each of the cell faces is conputed.
!!  the time to completely deplete the quantity contained in the cell given
!!  this outflux is computed. A user-adjusted scale factor (similar to the
!!  familiar CFL factor) is applied, and the worst (shortest) timestep
!!  encountered is returned.
!!
!! ARGUMENTS
!!
!!  blockID       -  local block ID
!!  uxgrid        -  velocity of grid expansion in x directions
!!  uygrid        -  velocity of grid expansion in y directions
!!  uzgrid        -  velocity of grid expansion in z directions
!!  blkLimits     -  the indices for the interior endpoints of the block
!!  blkLimitsGC   -  the indices for endpoints including the guardcells
!!  U             -  the physical, solution data from grid
!!  dtCheck       -  variable to hold timestep constraint
!!  dtMinLoc(5)   -  array to hold location of cell responsible for minimum dt:
!!                   dtMinLoc(1) = i index
!!                   dtMinLoc(2) = j index
!!                   dtMinLoc(3) = k index
!!                   dtMinLoc(4) = blockID
!!                   dtMinLoc(5) = hy_meshMe
!!  extraInfo     -  Driver_computeDt can provide extra info to the caller
!!                   using this argument.
!!
!!***

!!REORDER(4): U

Subroutine dr_computePosDefDt( blockID,       &
                            uxgrid, &
                            uygrid, &
                            uzgrid, &
                            blkLimits, blkLimitsGC, &
                            U,  dtCheck, dtMinLoc,  &
                            extraInfo)


#include "Flash.h"
#include "constants.h"

  use Driver_data, ONLY: dr_meshMe, dr_usePosdefComputeDt, dr_posdefComputeDtOption, &
       dr_posdefDtminValid, dr_posdefComputeDtFirstCall, dr_restart, &
       dr_posdefDtmin, dr_dtminLoc, dr_dtminCflPosd, &
       dr_cfl, dr_cfl_original, dr_cflStencil, &
       dr_useVaryingCFLP, &
       dr_numPosdefVars, dr_posdefVar
  use Grid_interface, ONLY : Grid_getBlkBC, Grid_getGeometry
  use Driver_interface, ONLY : Driver_abortFlash
  implicit none

  !! Arguments type declaration ------------------------------------------
  integer, intent(IN) :: blockID 
  integer,dimension(LOW:HIGH,MDIM), intent(IN) :: blkLimits,blkLimitsGC

#ifdef FIXEDBLOCKSIZE
  real, dimension(GRID_ILO_GC:GRID_IHI_GC), intent(IN) :: uxgrid
  real, dimension(GRID_JLO_GC:GRID_JHI_GC), intent(IN) :: uygrid
  real, dimension(GRID_KLO_GC:GRID_KHI_GC), intent(IN) :: uzgrid
#else
  real, dimension(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)), intent(IN) :: uxgrid
  real, dimension(blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)), intent(IN) :: uygrid
  real, dimension(blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)), intent(IN) :: uzgrid
#endif

  real, pointer         :: U(:,:,:,:)
  real,   intent(INOUT) :: dtCheck
  integer,intent(INOUT) :: dtMinLoc(5)
  real, OPTIONAL,intent(INOUT) :: extraInfo

#ifdef VELX_VAR
  !! ----------------------------------------------------------------------
  real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) :: faceAreasX
#if NDIM > 1
  real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)  ,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+1,&
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) :: faceAreasY
#endif
#if NDIM > 2
  real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)  ,&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),&
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)+1 ) :: faceAreasZ
#endif
  real, dimension(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),&
                    blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
                    blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS) ) :: cellVolumes
#ifdef EION_VAR
!  integer, parameter :: dr_numPosdefChkVars = 6
!  integer, parameter :: dr_posdefChkVars(dr_numPosdefChkVars) = (/DENS_VAR,EELE_VAR,ERAD_VAR,EION_VAR,&
!       YE_MSCALAR,SUMY_MSCALAR/)
!!$  integer, parameter :: dr_posdefChkVars(dr_numPosdefChkVars) = (/DENS_VAR,-1,EELE_VAR,ERAD_VAR,EION_VAR,&
!!$       PUSH_SPEC,FOAM_SPEC,&
!!$       CHAM_SPEC,&
!!$       YE_MSCALAR,SUMY_MSCALAR/)
#else
!!$  integer, parameter :: dr_numPosdefChkVars = 1
!!$  integer, parameter :: dr_posdefChkVars(dr_numPosdefChkVars) = (/DENS_VAR/)
#endif
  integer :: dr_geometry
  integer :: i, j, k, temploc(5)
  integer :: imS,ipS,jmS,jpS,kmS,kpS
  integer :: dir, vVar, iv, ivar
  integer :: isize, jsize, ksize
  integer :: neighLo(MDIM),neighHi(MDIM)
  real    :: delxinv, delyinv, delzinv, dt_temp, dt_ltemp
  real    :: localCflPosd, tempCflPosd, dtCflPosdLoc
  real    ::               tempVarPosd, dtVarPosdLoc
  real    :: loVelout, hiVelout
  real    :: qCent, qLo, qHi
  real    :: loFluxOut, hiFluxOut, fluxOut
  integer, dimension(2,MDIM) :: bcs

  !! Case 1: we exit this routine if not needed.
  if (.not. dr_usePosdefComputeDt) return

  call Grid_getGeometry(dr_geometry)

  !! Case 2a: we pass the already computed dt information to Driver_computeDt
  !!          if it appears valid and the saved location's block ID matches the blockID argument.
  !!         In this case, hydro dt gets computed in either 
  !!          (i) hy_uhd_energyFix (hy_hydroComputeDtOption=0), or 
  !!         (ii) hy_uhd_getFaceFlux (hy_hydroComputeDtOption=1)

  if ((dr_posdefComputeDtOption .ne. -1) .and. &
       dr_posdefDtminValid .and. &
      (.not. dr_posdefComputeDtFirstCall .OR. dr_restart)) then
     dtCflPosdLoc = dr_cfl
     if ( dr_posdefDtmin < dtCheck .AND. dr_dtminloc(4) == blockID) then
        dtCheck  = dr_posdefDtmin
        dtMinLoc = dr_dtminloc(1:5)
        dtCflPosdLoc = dr_dtminCflPosd
     endif

  !! Case 2: we simply pass the already computed dt information to Driver_computeDt.
  !!         In this case, hydro dt gets computed in either 
  !!          (i) hy_uhd_energyFix (hy_hydroComputeDtOption=0), or 
  !!         (ii) hy_uhd_getFaceFlux (hy_hydroComputeDtOption=1)
  else if ((dr_posdefComputeDtOption .ne. -1) .and. &
       dr_posdefDtminValid .and. &
      (.not. dr_posdefComputeDtFirstCall)) then
     if ( dr_posdefDtmin < dtCheck ) then
        dtCheck  = dr_posdefDtmin
        dtMinLoc = dr_dtminloc(1:5)
     endif

     if (present(extraInfo)) then
        extraInfo = 0.
        if (dr_useVaryingCFLP) then
           extraInfo = dr_cfl_original
           if (dr_cfl <= extraInfo) then
              extraInfo = dr_cfl
           endif
           dtCflPosdLoc = extraInfo
        else
           extrainfo = 0.
        endif
     endif

  else
     !! Case 3: dr_posdefComputeDtOption = -1
     !!         We perform the global loop to compute hydro dt in the old way.
     !!         This implementation provides the full geometry supports for computing dt.
     !! NOTE: we always call this global compute dt for the very first step.
     if (dr_posdefComputeDtFirstCall) dr_posdefComputeDtFirstCall = .false.

     dt_temp    = 0.
     temploc(:) = 0


     dtCflPosdLoc = dr_cfl_original
     tempCflPosd  = dr_cfl_original
#ifndef CFLP_VAR
     localCflPosd = dr_cfl
#endif
     dtVarPosdLoc = -2.0
     tempVarPosd  = -2.0

     iSize = blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS)+1
     jSize = blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS)+1
     kSize = blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS)+1
     call Grid_getBlkData(blockID, CELL_FACEAREA, ILO_FACE, EXTERIOR, &
          (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
          faceAreasX(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)+1,&
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
          (/isize+1, jsize, ksize/) )
#if NDIM > 1
     call Grid_getBlkData(blockID, CELL_FACEAREA, JLO_FACE, EXTERIOR, &
          (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
          faceAreasY(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),&
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)+1,  &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
          (/isize, jsize+1, ksize/) )
#endif
#if NDIM > 2
     call Grid_getBlkData(blockID, CELL_FACEAREA, KLO_FACE, EXTERIOR, &
          (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
          faceAreasZ(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),&
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),  &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)+1), &
          (/isize, jsize, ksize+1/) )
#endif
     call Grid_getBlkData(blockID, CELL_VOLUME, 0, EXTERIOR, &
          (/blkLimits(LOW,IAXIS),blkLimits(LOW,JAXIS),blkLimits(LOW,KAXIS)/), &
          cellVolumes(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS), &
          blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS), &
          blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)), &
          (/isize, jsize, ksize/) )


     do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
        do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
           do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)

#ifdef BDRY_VAR /* Do not compute time step dt when in the solid boundary cells */
              if (U(BDRY_VAR,i,j,k) .LE. 0.0) then
#endif
#ifdef CFLP_VAR
                 if (dr_cflStencil<1) then
                    localCflPosd = U(CFLP_VAR,i,j,k)
                 else
                    call Grid_getBlkBC(blockID,bcs)
                    imS=max(blkLimitsGC(LOW,IAXIS), i-dr_cflStencil)
                    ipS=min(blkLimitsGC(HIGH,IAXIS),i+dr_cflStencil)
                    
                    if (bcs(LOW,IAXIS) <= PARAMESH_PHYSICAL_BOUNDARY) &
                         imS = max(blkLimits(LOW,IAXIS), imS)
                    if (bcs(HIGH,IAXIS) <= PARAMESH_PHYSICAL_BOUNDARY) &
                         ipS = min(blkLimits(HIGH,IAXIS), ipS)
#if NDIM > 1
                    jmS=max(blkLimitsGC(LOW,JAXIS), j-dr_cflStencil)
                    jpS=min(blkLimitsGC(HIGH,JAXIS),j+dr_cflStencil)
                    
                    if (bcs(LOW,JAXIS) <= PARAMESH_PHYSICAL_BOUNDARY) &
                         jmS = max(blkLimits(LOW,JAXIS), jmS)
                    if (bcs(HIGH,JAXIS) <= PARAMESH_PHYSICAL_BOUNDARY) &
                         jpS = min(blkLimits(HIGH,JAXIS), jpS)
#else
                    jmS = 1; jpS=1
#endif
#if NDIM > 2
                    kmS=max(blkLimitsGC(LOW,KAXIS), k-dr_cflStencil)
                    kpS=min(blkLimitsGC(HIGH,KAXIS),k+dr_cflStencil)
                    
                    if (bcs(LOW,KAXIS) <= PARAMESH_PHYSICAL_BOUNDARY) &
                         kmS = max(blkLimits(LOW,KAXIS), kmS)
                    if (bcs(HIGH,KAXIS) <= PARAMESH_PHYSICAL_BOUNDARY) &
                         kpS = min(blkLimits(HIGH,KAXIS), kpS)
#else
                    kmS = 1; kpS=1
#endif
                    localCflPosd = minval(U(CFLP_VAR,imS:ipS,jmS:jpS,kmS:kpS))
                 end if
#endif



                 do iv = 1,dr_numPosdefVars
                    ivar = dr_posdefVar(iv)
                    qCent = getQden(ivar,i,j,k)
                    if (qCent .LE. 0.0) CYCLE ! already messed up...

                    fluxOut = 0.0
                    do dir=1,NDIM
                       neighLo(1:MDIM) = (/i,j,k/)
                       neighHi(1:MDIM) = (/i,j,k/)
                       neighLo(dir) = neighLo(dir) - 1
                       neighHi(dir) = neighHi(dir) + 1

                       vVar = VELX_VAR + dir - 1
                       loVelout = - min(U(vVar,i,j,k),U(vVar,neighLo(IAXIS),neighLo(JAXIS),neighLo(KAXIS)))
                       qLo  =  getQden(ivar,neighLo(IAXIS),neighLo(JAXIS),neighLo(KAXIS))
                       loFluxOut = max(sign(qCent,loVelout), &
                                       min(     qCent *2.0, &
                                           sign(qLo  ,loVelout))) &
                            * abs(loVelout)

                       hiVelout =   max(U(vVar,i,j,k),U(vVar,neighHi(IAXIS),neighHi(JAXIS),neighHi(KAXIS)))
                       qHi  =  getQden(ivar,neighHi(IAXIS),neighHi(JAXIS),neighHi(KAXIS))
                       hiFluxOut = max(sign(qCent,hiVelout), &
                                       min(     qCent *2.0, &
                                           sign(qHi  ,hiVelout))) &
                            * abs(hiVelout)
                       select case (dir)
                       case(IAXIS)
                          loFluxOut = loFluxOut * faceAreasX(i  ,j,k)
                          hiFluxOut = hiFluxOut * faceAreasX(i+1,j,k)
#if NDIM > 1
                       case(JAXIS)
                          loFluxOut = loFluxOut * faceAreasY(i  ,j,k)
                          hiFluxOut = hiFluxOut * faceAreasY(i,j+1,k)
#endif
#if NDIM > 2
                       case(KAXIS)
                          loFluxOut = loFluxOut * faceAreasZ(i  ,j,k)
                          hiFluxOut = hiFluxOut * faceAreasZ(i,j,k+1)
#endif
                       end select

                       fluxOut = fluxOut + loFluxOut + hiFluxOut
                    end do
                    if (fluxOut > 0.0) then
                       dt_ltemp = fluxOut / (cellVolumes(i,j,k)*getQden(ivar,i,j,k))
                       if (dt_ltemp * tempCflPosd > dt_temp * localCflPosd) then
                          dt_temp    = dt_ltemp
                          tempCflPosd    = localCflPosd
                          tempVarPosd    = ivar
                          temploc(1) = i
                          temploc(2) = j
                          temploc(3) = k
                          temploc(4) = blockID
                          temploc(5) = dr_meshMe
                       endif
                    end if
                 end do
#ifdef BDRY_VAR
              endif
#endif
           enddo
        enddo
     enddo


     if (dt_temp .NE. 0.0) then
        dt_temp = tempCflPosd / dt_temp
     else
        dt_temp = huge(1.0)
     end if
     if (dt_temp < dtCheck) then
        dtCheck = dt_temp
        dtMinLoc = temploc
        dtCflPosdLoc = tempCflPosd
        dtVarPosdLoc = tempVarPosd
     endif

 
  endif ! end if of if (dr_posdefComputeDtOption .ne. -1) then



  !! For the purpose of having screen output for varying CFLP
  if (present(extraInfo)) then
     extraInfo = 0.
     if (dr_useVaryingCFLP) then
        extraInfo = dr_cfl_original
        if (dtCflPosdLoc <= extraInfo) then
           extraInfo = dtCflPosdLoc
        endif
     else
        extraInfo = 0.
     endif
     extraInfo = dtVarPosdLoc
  endif

  if(dtCheck <= 0.0) then
     print*,'dtCheck=',dtCheck
     call Driver_abortFlash("[dr_computePosDefDt]: Computed dt is not positive! Aborting!")
  endif
  return

contains

  ! get quantity as a  density
  PURE real function getQden(ivar,i,j,k)
    use Simulation_interface, ONLY : Simulation_getVarnameType
    use Driver_data, ONLY : dr_globalMe, dr_vartypes
    integer, intent(IN) :: ivar,i,j,k
    integer :: vtype

    if (ivar .LE. 0) then
       getQden = 1.0            !"density of volume" = 1.
    else
       vtype = dr_vartypes(ivar)
       if (vtype == VARTYPE_PER_VOLUME) then
          getQden = U(ivar,i,j,k)
#ifdef DENS_VAR
       else if (vtype == VARTYPE_PER_MASS) then
          getQden = U(ivar,i,j,k)*U(DENS_VAR,i,j,k)
#endif
       else
#if(0)
          if (dr_globalMe == MASTER_PE) then
             print*,"Don't know how to apply dr_computePosDefDt to variable",ivar,' of type',vtype
          end if
          call Driver_abortFlash("Don't know how to apply dr_computePosDefDt to variable")
#endif
          getQden = U(ivar,i,j,k)
       end if
    end if
  end function getQden

#else
  ! Nothing to do if there is no VELX_VAR !
#endif

End Subroutine dr_computePosDefDt


