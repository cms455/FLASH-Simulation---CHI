!!****if* source/Grid/GridSolvers/HYPRE/gr_hypreApplyBcToFaceMag
!!
!!  NAME
!!
!!  gr_hypreApplyBcToFaceMag
!!
!!  SYNOPSIS
!!
!!  call gr_hypreApplyBcToFaceMag (integer, intent(IN) :: blkLimitsGC(2,MDIM),
!!                              integer, intent(IN) :: blkLimits(2,MDIM),
!!                              integer, intent(IN) :: part,
!!                              integer, intent(IN) :: var,
!!                              integer, intent(IN) :: iFactorsB,
!!                              integer, intent(IN) :: bcType,
!!                              integer, intent(IN) :: direction,
!!                              real,    intent(IN) :: bcValue(2),
!!                              real,    intent(IN) :: dt,
!!                              real,    intent(IN) :: theta,
!!                              real,    intent(IN) :: del,
!!                              integer, intent(IN) :: Lower(MDIM),
!!                              real,    intent(IN) :: scalefactor,
!!                              real,    intent(IN) :: faceArea(:,:,:),
!!                              real,    intent(IN) :: solnVec(:,:,:,:))
!!
!!  DESCRIPTION
!!      This routines modifies Matrix A (as in AX=B) or the right hand side B
!!      to account for the applied physical boundary conditions. The
!!      applied boundary conditions might or might not require changes
!!      to the RHS, particularly the way the diffusion operator has been
!!      implemented, OUTFLOW BC ends up as a no-op.
!!
!! ARGUMENTS
!!
!!   blkLimitsGC  : an array that holds the lower and upper indices of the
!!                  section of block with the guard cells. 
!!   blkLimits    : an array that holds the lower and upper indices of the section
!!                  of block without the guard cells.
!!   part         : HYPRE part to which the block belongs to. Determined based
!!                  on its refinement level.
!!   var          : Variable as numbered by HYPRE
!!   iFactorsB    : Variables as numbered by FLASH. Resistivities
!!   bcType       : GRID_PDE_BND_NEUMANN, VACUUM, OUTSTREAM (in development),
!!                  GRID_PDE_BND_DIRICHLET, GRID_PDE_BND_GIVENGRAD 
!!   direction    : LOWER or UPPER face (i.e. ILO_FACE, IHI_FACE, JLO_FACE ...)
!!   bcValue      : used when GRID_PDE_BND_DIRICHLET/GRID_PDE_BND_GIVENGRAD is specified as bcType
!!                  GRID_PDE_BND_DIRICHLET
!!                    bcValue(1) -> Value of B-field specified on boundary.
!!                    bcValue(2) -> Value of Resistivity specified on boundary.
!!                  GRID_PDE_BND_GIVENGRAD
!!                     bcValue(1) -> Value of gradient as specified on boundary.
!!                     bcValue(2) -> not used.
!!   dt           : Global time step.
!!   theta        : Varies scheme (0-> Explicit, 1-> backward euler, 0.5 -> Crank Nicholson
!!   del          : dx/dy/dz.
!!   Lower        : Lower limits of the domain (Global, computed based on
!!                  strides and block CornerID).
!!   scalefactor  : used to scale the RHS properly. Used with GIVENRAD, DIRICHLET only.
!!   faceArea     : Areas of the cells on the face (ILO_FACE, JLO_FACE ....).
!!                  At the same refinement level, cell values differ only for non-Cartesian
!!                  coordinates.
!!   solnVec      : slice of UNK corresponding to a particular block (blockID).
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!  
!!
!!***

!!REORDER(4): solnVec

subroutine gr_hypreApplyBcToFaceMag(blkLimits,blkLimitsGC,part,var,iFactorsB,bcType,direction, &
     bcValue, dt, theta, del, Lower, scalefactor, faceArea, solnVec, blockID, &
     facBptrX,facBptrY,facBptrZ)
  
  use gr_hypreData,   ONLY : gr_hypreLower, gr_hypreUpper,gr_speedlt,gr_asol, &
                             gr_hypreMatA, gr_hypreVecB, &
                             gr_hypreResistivityForm
  use Grid_data,      ONLY : gr_meshMe, gr_geometry, gr_meshComm                            
  use Grid_interface,   ONLY : GRID_PDE_BND_PERIODIC,  &
                               GRID_PDE_BND_NEUMANN,   &
                               GRID_PDE_BND_DIRICHLET, &
                               GRID_PDE_BND_GIVENGRAD, &
                               Grid_getCellCoords
  
!==== B.Liu for c/gpu wrapper ====
#ifdef FLASH_HYPRE_CUDA
  use, intrinsic :: iso_c_binding
  use, intrinsic :: iso_fortran_env, only: int64
  use gr_hypreCudaWrapper 
#endif
!=============  
  implicit none
#include "Flash.h"  
#include "constants.h"
#include "FortranLangFeatures.fh"
#include "HYPREf.h"
  
  integer, intent(IN) :: blkLimits (2,MDIM) 
  integer, intent(IN) :: blkLimitsGC (2,MDIM)
  integer, intent(IN) :: part
  integer, intent(IN) :: var
  integer, intent(IN) :: iFactorsB(2)
  integer, intent(IN) :: bcType
  integer, intent(IN) :: direction
  real,    intent(IN) :: bcValue(2)
  real,    intent(IN) :: dt
  real,    intent(IN) :: theta
  real,    intent(IN) :: del
  integer, intent(IN) :: Lower(MDIM)  
  real,    intent(IN) :: scalefactor
  real,    intent(IN) :: faceArea(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
                                  blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
                                  blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS))
  real,    intent(IN) :: solnVec(NUNK_VARS, blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
                                            blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
                                            blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS))   
  integer, intent(IN) :: blockID
  real, POINTER_INTENT_IN, OPTIONAL :: facBptrX(:,:,:,:),facBptrY(:,:,:,:),facBptrZ(:,:,:,:)
  

  integer :: ierr
  integer :: datasize(MDIM)
  integer :: nentries 
  integer :: stencil_indices(1)  
  integer :: i, j, k
  real    :: coeff  
  real, POINTER, DIMENSION(:,:,:) :: facBptr1
  logical :: useFcB
  integer, dimension(MDIM) :: Upper
  integer :: index    (MDIM)
  integer :: BoxLow   (MDIM)
  integer :: BoxHigh  (MDIM)
  integer :: axis, pos(MDIM), offs(MDIM)
  integer :: ii
  real, parameter :: beta=2./3.
  
  !real, allocatable :: BoxVal(:), rCenter(:)
  !real, allocatable :: RHSVal(:)
!! B.Liu
#ifdef FLASH_HYPRE_CUDA  
  integer :: dataLen, stat
  real, pointer :: BoxVal(:), rCenter(:), RHSVal(:) !B.Liu
  type(c_ptr) :: p_values, p_rCvalues, p_rHvalues
#else
  real, allocatable :: BoxVal(:), rCenter(:) 
  real, allocatable :: RHSVal(:)
#endif

  
  real :: cond,rn,rbdry
  real :: eta, inv_dVr
  integer :: cvarPARRES, cvarPERPRES, sizeX, compOffset

  integer :: ioff
  integer :: joff
  integer :: koff

  
  if (bcType == GRID_PDE_BND_NEUMANN) return
      
  cvarPARRES   = iFactorsB(1)
  cvarPERPRES  = iFactorsB(2)


  BoxLow(IAXIS) = blkLimits(LOW,IAXIS)
  BoxLow(JAXIS) = blkLimits(LOW,JAXIS)
  BoxLow(KAXIS) = blkLimits(LOW,KAXIS)
  
  BoxHigh(IAXIS) = blkLimits(HIGH,IAXIS)
  BoxHigh(JAXIS) = blkLimits(HIGH,JAXIS)
  BoxHigh(KAXIS) = blkLimits(HIGH,KAXIS)

  nullify(facBptr1)
  select case (direction)
  case (ILO_FACE,IHI_FACE)
     if (present(facBptrX)) then
        if (associated(facBptrX)) call AssoMed(facBptr1,facBptrX,iFactorsB(1)) ! facBptr1(:,:,:) => facBptrX(iFactorB,:,:,:)
     end if
  case (JLO_FACE,JHI_FACE)     
     if (present(facBptrY)) then
        if (associated(facBptrY)) call AssoMed(facBptr1,facBptrY,iFactorsB(1)) ! facBptr1(:,:,:) => facBptrY(iFactorB,:,:,:)
     end if
  case (KLO_FACE,KHI_FACE)
     if (present(facBptrZ)) then
        if (associated(facBptrZ)) call AssoMed(facBptr1,facBptrZ,iFactorsB(1)) ! facBptr1(:,:,:) => facBptrZ(iFactorB,:,:,:)
     end if
  end select   
  useFcB = associated(facBptr1)

  index = Lower
  
  ioff = 0
  joff = 0
  koff = 0
  select case (direction)
  case (ILO_FACE)
     BoxHigh(IAXIS) = blkLimits(LOW,IAXIS)
  case (IHI_FACE)
     index  (NDIM-IAXIS+1)  = Lower(NDIM-IAXIS+1)+ &
          (blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS))
     BoxLow (IAXIS)  = blkLimits(HIGH,IAXIS)    
     ioff = 1
  case (JLO_FACE)
     BoxHigh(JAXIS) = blkLimits(LOW,JAXIS)     
  case (JHI_FACE)     
     index  (NDIM-K2D*JAXIS+1)  = Lower(NDIM-K2D*JAXIS+1)+ &
          (blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS))
     BoxLow (JAXIS) = blkLimits(HIGH,JAXIS)
     joff = 1
  case (KLO_FACE)
     BoxHigh(KAXIS) = blkLimits(LOW,KAXIS)
  case (KHI_FACE)
     index  (NDIM-K3D*KAXIS+1)  = Lower(NDIM-K3D*KAXIS+1)+ &
          (blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS))
     BoxLow(KAXIS)  = blkLimits(HIGH,KAXIS)     
     koff = 1
  end select   
  
  do i=1, NDIM
     Upper(i) =  index(i) +  &
          BoxHigh(NDIM-i+1)-BoxLow(NDIM-i+1)
  end do
  
  datasize = BoxHigh - BoxLow + 1
  
  !allocate(BoxVal(product(dataSize(1:NDIM))))
  !!===== B.Liu ==
#ifdef FLASH_HYPRE_CUDA
  dataLen=product(dataSize(1:NDIM))
  stat = device_malloc_managed(int(dataLen * 8, int64), p_values)
  call c_f_pointer(p_values, BoxVal, [dataLen])
#else
  allocate(BoxVal(product(dataSize(1:NDIM))))
#endif
  !!==============
  
  select case (bcType)
     
  case (VACUUM)     
     do k = BoxLow(KAXIS), BoxHigh(KAXIS)
        do j = BoxLow(JAXIS), BoxHigh(JAXIS)
           do i = BoxLow(IAXIS), BoxHigh(IAXIS)
              
              ii = (k - BoxLow(KAXIS)  + 1)                             +  &
                   (j - BoxLow(JAXIS))*dataSize(KAXIS)                  +  &
                   (i - BoxLow(IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)   
              
              if (useFcB) then
                 cond  = facBptr1(i+ioff,j+joff,k+koff)* faceArea(i+ioff,j+joff,k+koff)
                 coeff = 2.0*facBptr1(i+ioff,j+joff,k+koff)/(gr_speedlt*del)
              else
                 cond  = solnVec(iFactorsB(1),i,j,k)* faceArea(i+ioff,j+joff,k+koff)
                 coeff = 2.0*solnVec(iFactorsB(1),i,j,k)/(gr_speedlt*del)
              end if
              
              BoxVal(ii) =  - ((coeff - 0.5)/(coeff + 0.5))*cond*theta*dt/(del) & 
                   +  theta*(cond/del)*dt

           end do
        end do
     end do


  case(OUTSTREAM)

     select case (direction)
     case(ILO_FACE,IHI_FACE)
        axis = IAXIS
     case(JLO_FACE,JHI_FACE)
        axis = JAXIS
     case(KLO_FACE,KHI_FACE)
        axis = KAXIS
     end select
     !allocate(rCenter(blkLimits(LOW,axis):blkLimits(HIGH,axis)))
    !!===== B.Liu ====
#ifdef FLASH_HYPRE_CUDA
     dataLen=blkLimits(HIGH,axis)-blkLimits(LOW,axis)+1
     stat = device_malloc_managed(int(dataLen * 8, int64), p_rCvalues)
     call c_f_pointer(p_rCvalues, rCenter, [dataLen])
#else
     allocate(rCenter(blkLimits(LOW,axis):blkLimits(HIGH,axis)))
#endif
   !!=======

     call Grid_getCellCoords(axis,blockID, CENTER, .false.,rCenter,size(rCenter))

     

    do k = BoxLow(KAXIS), BoxHigh(KAXIS)
        do j = BoxLow(JAXIS), BoxHigh(JAXIS)
           do i = BoxLow(IAXIS), BoxHigh(IAXIS)

              pos = (/i,j,k/)
              rn    = rCenter(pos(axis))
              offs = (/ioff,joff,koff/)
              rbdry = rn + del*(offs(axis) - 0.5)   
              
              ii = (k - BoxLow(KAXIS)  + 1)                             +  &
                   (j - BoxLow(JAXIS))*dataSize(KAXIS)                  +  &
                   (i - BoxLow(IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)   
              
              
!              cond  = solnVec(iFactorsB(1),i,j,k)* faceArea(i+ioff,j+joff,k+koff)
!              coeff = 2.0*solnVec(iFactorsB(1),i,j,k)/(gr_speedlt*del)              
              
              BoxVal(ii) =  theta*gr_speedlt*((rn/rbdry)**2)*faceArea(i+ioff,j+joff,k+koff)*dt

           end do
        end do
     end do
     !deallocate(rCenter)
     !!====== B.Liu ===
#ifdef FLASH_HYPRE_CUDA
     stat = device_free(p_rCvalues) !B.Liu
#else
     deallocate(rCenter)
#endif
     

  !! This is a hard-coded BC for a set Bz (Cartesian) or 
  !! Bphi (cylindrical) value at the upper-i boundary     
  case (GRID_PDE_BND_DIRICHLET)    

     if (gr_geometry == CYLINDRICAL) then
        !allocate(rCenter(blkLimitsGC(HIGH,IAXIS)))
    !!===== B.Liu ====
#ifdef FLASH_HYPRE_CUDA
        dataLen=blkLimitsGC(HIGH,IAXIS)
        stat = device_malloc_managed(int(dataLen * 8, int64), p_rCvalues)
        call c_f_pointer(p_rCvalues, rCenter, [dataLen])
#else
        allocate(rCenter(blkLimitsGC(HIGH,IAXIS)))
#endif
   !!=======
        call Grid_getCellCoords(IAXIS, blockID, CENTER, .true., rCenter,blkLimitsGC(HIGH,IAXIS))
     end if

    ! allocate(RHSVal(product(dataSize(1:NDIM))))
    !!===== B.Liu ====
#ifdef FLASH_HYPRE_CUDA
     dataLen=product(dataSize(1:NDIM))
     stat = device_malloc_managed(int(dataLen * 8, int64), p_rHvalues)
     call c_f_pointer(p_rHvalues, RHSVal, [dataLen])
#else
     allocate(RHSVal(product(dataSize(1:NDIM))))
#endif
   !!=======
     RHSVal = 0.0     

     do k = BoxLow(KAXIS), BoxHigh(KAXIS)
        do j = BoxLow(JAXIS), BoxHigh(JAXIS)
           do i = BoxLow(IAXIS), BoxHigh(IAXIS)              
              ii = (k - BoxLow(KAXIS)  + 1)                             +  &
                   (j - BoxLow(JAXIS))*dataSize(KAXIS)                  +  &
                   (i - BoxLow(IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)  
              
              if (bcValue(2) .GE. 0.0) then
                 eta = bcValue(2) 
              else if (useFcB) then
                 eta = facBptr1(i+ioff,j+joff,k+koff)
              else
                 if (gr_hypreResistivityForm == PARALLEL) then
                    eta = solnVec(cvarPARRES,i,j,k)
                 elseif (gr_hypreResistivityForm == PERPENDICULAR) then
                    eta = solnVec(cvarPERPRES,i,j,k)
                 end if
              end if
             

              if (gr_geometry == CYLINDRICAL .and. var==2) then
                 eta = eta/del  !! With UG, we are using a finite difference
              else
                 eta = eta*faceArea(i+ioff,j+joff,k+koff)
              end if

              !! really intended for upper-r BC of Bphi
              if (gr_geometry == CYLINDRICAL .and. var==2 .and. direction==IHI_FACE) then
                 inv_dVr = rCenter(i+ioff)*rCenter(i+ioff) - rCenter(i)*abs(rCenter(i))
                 inv_dVr = 2.0/inv_dVr

                 !! Modify matrix
                 BoxVal(ii) = eta*theta*dt*inv_dVr*(rCenter(i+ioff) + rCenter(i)) 

                 !! Modify RHS              
                 RHSVal(ii) = scalefactor*eta*dt*inv_dVr*2.0*rCenter(i+ioff)*bcValue(1)

              else  !! Cartesian or non-Bphi upper-r
                 !! Modify matrix
                 BoxVal(ii) = eta*theta*dt/del + eta*theta*dt/del                                               

                 !! Modify RHS              
                 RHSVal(ii) = scalefactor*eta*(dt/del)*2.0*bcValue(1)              

              end if
           end do
        end do
     end do
     
     if (scalefactor /= 0.0) then             
        call HYPRE_SStructVectorAddToBoxValu(gr_hypreVecB, part,index(1:NDIM), &
             Upper(1:NDIM), var, RHSVal(:), ierr)         
     end if
     
    ! deallocate(RHSVal)
#ifdef FLASH_HYPRE_CUDA
     stat = device_free(p_rHvalues) !B.Liu
#else
     deallocate(RHSVal)
#endif

#ifdef FLASH_HYPRE_CUDA
     if (gr_geometry == CYLINDRICAL) stat = device_free(p_rHvalues) !B.Liu
#else
     if (gr_geometry == CYLINDRICAL) deallocate(rCenter)
#endif

  case (GRID_PDE_BND_GIVENGRAD)
     
     !allocate(RHSVal(product(dataSize(1:NDIM))))
    !!===== B.Liu ====
#ifdef FLASH_HYPRE_CUDA
     dataLen=product(dataSize(1:NDIM))
     stat = device_malloc_managed(int(dataLen * 8, int64), p_rHvalues)
     call c_f_pointer(p_rHvalues, RHSVal, [dataLen])
#else
     allocate(RHSVal(product(dataSize(1:NDIM))))
#endif
   !!=======
     
     RHSVal = 0.0     
     BoxVal = 0.0
     
     do k = BoxLow(KAXIS), BoxHigh(KAXIS)
        do j = BoxLow(JAXIS), BoxHigh(JAXIS)
           do i = BoxLow(IAXIS), BoxHigh(IAXIS)

              ii = (k - BoxLow(KAXIS)  + 1)                             +  &
                   (j - BoxLow(JAXIS))*dataSize(KAXIS)                  +  &
                   (i - BoxLow(IAXIS))*dataSize(KAXIS)*dataSize(JAXIS)             
              
              if (useFcB) then
                 cond = facBptr1(i+ioff,j+joff,k+koff)*faceArea(i+ioff,j+joff,k+koff)
              else
                 cond = solnVec(iFactorsB(1),i,j,k)*faceArea(i+ioff,j+joff,k+koff)
              end if
              
              !! Modify matrix.
              !! BoxVal(ii) = -theta*cond*dt/del +  theta*cond*dt/del
              !! The terms cancels with the diagnol element in matrix.
              
              !! Modify RHS              
              RHSVal(ii) = - scalefactor*theta*dt*bcValue(1)                    
              
           end do
        end do
     end do

     if (scalefactor /= 0.0) then             
        call HYPRE_SStructVectorAddToBoxValu(gr_hypreVecB, part,index(1:NDIM), &
             Upper(1:NDIM), var, RHSVal(:), ierr)         
     end if
     
     
!     deallocate(RHSVal)     
#ifdef FLASH_HYPRE_CUDA
     stat = device_free(p_rHvalues) !B.Liu
#else
     deallocate(RHSVal)
#endif


  case default
     if (gr_meshMe == MASTER_PE) then
        print*,'gr_hypreApplyBcToFaceMag: Invalid BC type',bcType,' for direction',direction,', var',var
     end if
     call Driver_abortFlash("gr_hypreApplyBcToFaceMag: Invalid boundary condition type")

  end select
  
  
  
  nentries = 1
  compOffset = var*(2*NDIM**2 + 1)

  
  call HYPRE_SStructMatrixAddToBoxValu(gr_hypreMatA, part, index(1:NDIM), & 
       Upper(1:NDIM), var, nentries, (/compOffset/), BoxVal(:), ierr)  
  

#ifdef FLASH_HYPRE_CUDA
     stat = device_free(p_values) !B.Liu
#else
  deallocate (BoxVal)
#endif 

  return
  
contains
  subroutine AssoMed(pp, mm, varNo)
    real,POINTER_INTENT_OUT :: pp(:,:,:)
    real,POINTER_INTENT_IN  :: mm(:,:,:,:)
    integer,intent(in) :: varNo
    call AssoFin(pp,mm(varNo,:,:,:),lbound(mm,2),lbound(mm,3),lbound(mm,4))
  end subroutine AssoMed

  subroutine AssoFin(pp, dd, lb2,lb3,lb4)
    real,POINTER_INTENT_OUT :: pp(:,:,:)
    integer, intent(in) :: lb2,lb3,lb4
    real,   intent(in),target :: dd(lb2:,lb3:,lb4:)
    pp => dd
  end subroutine AssoFin
end subroutine gr_hypreApplyBcToFaceMag

