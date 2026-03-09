!!****if* source/physics/Hydro/HydroMain/unsplit/hy_uhd_DataReconstructNormalDir_GP
!!
!! NAME
!!
!!  hy_uhd_DataReconstructNormalDir_GP
!!
!! SYNOPSIS
!!
!!  call hy_uhd_DataReconstructNormalDir_GP(integer(IN) :: radius,
!!                                    integer(IN) :: dir,
!!                                    real(IN)    :: dt,
!!                                    real(IN)    :: delta,
!!                                    pointer(IN) :: Data1D(:,:),
!!                                    pointer(IN) :: DataGrav1D(:),
!!                                    real(IN)    :: FlatCoeff,
!!                                    logical(IN) :: TransUpdateOnly,
!!                                    real(OUT)   :: lambda0(:),
!!                                    real(OUT)   :: leig0(:,:),
!!                                    real(OUT)   :: reig0(:,:),
!!                                    real(OUT)   :: Wp(:),
!!                                    real(OUT)   :: Wm(:),
!!                                    real(OUT)   :: sig(:),
!!                                    real(IN),optional :: dnBnormal,
!!                                    real(IN),optional :: dnGLMnormal,
!!                                    real(IN),optional :: aBnormal(:),
!!                                    real(IN),optional :: aGLMnormal(:),
!!                                    real(OUT),optional :: Sr(:),
!!                                    real(OUT),optional :: Sl(:),
!!                                    real(OUT),optional :: SpcSig(:))
!!
!! ARGUMENTS
!!
!!  dir         - normal direction along which the reconstuction is performed
!!  dt          - timestep
!!  delta       - deltas in each {x,y,z} direction
!!  Data1D      - pointer array holding neighboring stencil hydro/MHD data for reconstruction, 2R+1 pt 1D GP stencil
!!  DataGrav1D  - pointer array holding neighboring stencil gravity data for reconstruction
!!  FlatCoeff   - flattening parameters, primarily for PPM
!!  TransUpdateOnly - a switch for a selective transverse flux update in the normal direction
!!  lambda      - eigenvalue
!!  leig        - left eigenvector
!!  reig        - right eigenvector
!!  Wp,Wm       - left(minus) and right(plus) Riemann states
!!  sig         - transverse flux term
!!  dnBnormal   - MHD multidimensional term for constrained-transport (i.e., USM) MHD scheme
!!  dnGLMnormal - additional term for GLM-MHD
!!  aBnormal    - MHD multidimensional term for constrained-transport (i.e., USM) MHD scheme
!!  aGLMnormal  - additional term for GLM-MHD
!!  Sr          - right Riemann state of species and mass scalars 
!!  Sl          - left  Riemann state of species and mass scalars 
!!  SpcSig      - transverse flux term for spieces and mass scalars
!!
!!
!! DESCRIPTION
!!
!!  This subroutine provides a (2*R+1) order accurate 1D GP reconstruction
!!
!! REFERENCES
!!
!!  * A. Reyes, D. Lee, C. Graziani, P. Tzeferacos, A New Class of High-Order Methods for Fluid Dynamics Simulations using Gaussian Process Modeling,
!!    Journal of Scientific Computing 76 (2018) 443-480.
!!
!!***

Subroutine hy_uhd_DataReconstructNormalDir_GP&
     (radius,dir,dt,delta,Data1D,DataGrav1D,&
      FlatCoeff,TransUpdateOnly, &
      lambda0,leig0,reig0,&
      Wp,Wm,sig,&
      dnBnormal,aBnormal,&     !These are optional
      dnGLMnormal,aGLMnormal,& !These are optional
      Sr,Sl,SpcSig)            !These are optional

  use Hydro_data,           ONLY : hy_gp_radius,      &
                                   hy_gp_Zk,          &
                                   hy_gp_Wk,          &
                                   hy_gp_Pk,          &
                                   hy_charLimiting,   &
                                   hy_eswitch,        &
                                   hy_RiemannSolver,  &
                                   hy_tiny,           &
                                   hy_flattening,     &
                                   hy_transOrder,     &
                                   hy_ContactSteepening,&
                                   hy_upwindTVD,      &
                                   hy_3Torder,        &
                                   hy_useAuxEintEqn,  &
                                   hy_fullSpecMsFluxHandling

  use hy_uhd_interface,     ONLY : hy_uhd_TVDslope,       &
                                   hy_uhd_upwindTransverseFlux,&
                                   hy_uhd_eigenParameters, &
                                   hy_uhd_eigenValue,      &
                                   hy_uhd_eigenVector

  use hy_slopeLimiters, ONLY : checkMedian, minmod, mc, vanLeer
  use Timers_interface,     ONLY : Timers_start, Timers_stop

  implicit none

#include "constants.h"
#include "Flash.h"
#include "UHD.h"

  !!-----Arguments---------------------------------------------------------
  integer,intent(IN) :: dir, radius
  real,   intent(IN) :: dt,delta
  real, pointer, dimension(:,:) :: Data1D
  real, pointer, dimension(:)   :: DataGrav1D
  real,    intent(IN) :: FlatCoeff
  logical, intent(IN) :: TransUpdateOnly
  real, dimension(HY_WAVENUM),intent(OUT) :: lambda0
  real, dimension(HY_VARINUM,HY_WAVENUM),intent(OUT) :: leig0
  real, dimension(HY_VARINUM,HY_WAVENUM),intent(OUT) :: reig0
  real,intent(OUT),dimension(HY_VARINUMMAX) :: Wp,Wm
  real,intent(OUT),dimension(HY_VARINUMMAX) :: sig
  !optional arguments for MHD-----
  real,intent(IN), optional :: dnBnormal,dnGLMnormal
  real,intent(IN), dimension(HY_VARINUM), optional :: aBnormal,aGLMnormal
  !-------------------------------
  real,intent(OUT),dimension(HY_NSPEC),   optional :: Sr,Sl
  real,intent(OUT),dimension(:),          optional :: SpcSig
  !!------------------------------------------------------------------------

  integer :: n,m, nVar, iBeg, hyEndVar,hyEndPrimVar, iC, R
  real    :: dtn,hdtn,qdtn,factor
  real    :: constA,constB,constC,constD,lambdaMax,lambdaMin
  real    :: temp1, temp2, temp3, eta_steep, del2rhoR, del2rhoL, Flattening
  real, dimension(HY_VARINUMMAX) :: vec,sigL,sigR
  real, dimension(HY_VARINUMMAX) :: vecL,vecR,delW,W6,delbar0,delbarP,delbarN,C0,C1,C2
  real, dimension(HY_VARINUMMAX),target :: Vm,Vc,Vp
  real, dimension(HY_VARINUMMAX, 2*radius+1),target :: Vstate
  real, PARAMETER :: eta1=20.E0, eta2=0.05E0,epsln=0.01E0,K0=0.1E0


  !positivity preserving
  real :: umin, umax, max_u, min_u, uvar, Tau
  real, dimension(3) :: unodes

  ! EIG SYSTEM
  logical :: cons=.false.
  real    :: cf,uN,cs,ca,as,af,hyp
  real, pointer, dimension(:) :: vm1Ptr,vc0Ptr,vp1Ptr
  real, dimension(MDIM) :: beta
  real, dimension(HY_WAVENUM)   :: lambdaP,lambdaN,lambdaPP,lambdaNN
  real, dimension(HY_VARINUM,HY_WAVENUM) :: leigP,leigN,reigP,reigN


#if (NSPECIES+NMASS_SCALARS) > 0
  ! Species and mass scalars
  integer :: isph, ispu !isph for hydro scope index, ispu for unk index
  real, dimension(HY_NSPEC, 2*radius+1), target :: SpcState
  real :: delbarSp0,Sp6
#endif


  ! GP-WENO parameters
  integer :: wenoExp !(for the expontent of weno5)
  integer :: NVAR_DO
  real :: tiny, f0
  real :: sumAlpha,errorCheck,errorCheck1
  
  real, dimension(radius+1,2) :: CandRS, nonLin_wgts
  real, dimension(radius+1  ) :: smth_ind
  real, dimension(2*radius+1)   :: GPstencil
  real, dimension(6)   :: Intp,Intm
  real, dimension(HY_VARINUMMAX,2*radius+1) :: Wstencil !stencil of char. vars.
  real, dimension(HY_VARINUMMAX) :: Wc0,Wp0,Wpp0,Wm0,Wmm0,&  ! characteristic variables
                                    vecL_temp, vecR_temp, &
                                    vecL_temp1,vecR_temp1,&
                                    vecL_temp2,vecR_temp2


  tiny=1.e-36
  wenoExp = 2
  R = radius
  ! Debugging mode compilation complains when these are not initialized.
  if (present(Sr)) Sr = 0.
  if (present(Sl)) Sl = 0.
  if (present(SpcSig)) SpcSig = 0.


  ! Set index range depending on hydro or MHD
  ! default for for hydro
  hyEndVar  = HY_ENER
#ifdef FLASH_USM_MHD /* for USM-MHD */
  hyEndVar  = HY_MAGZ
#elif defined(FLASH_UGLM_MHD)
  hyEndVar  = HY_MAGZ
#endif

  hyEndPrimVar = hyEndVar
  if (hy_useAuxEintEqn) hyEndVar = HY_EINT
#ifdef FLASH_UHD_3T
  hyEndVar = HY_END_VARS
#endif
#ifdef GRAVITY
  hyEndVar = HY_GRAV
#endif

  iC = R+1
  If (TransUpdateOnly) Then
     iC = 2
     R  = 1
  Endif
  !! ----------------------------------------------------------------------
  !! 1D array under consideration
  !! ----------------------------------------------------------------------

  !! [A] Usual hydro variables
  do n = -R, R
     Vstate(HY_DENS        , iC+n) = Data1D(DENS_VAR         , iC+n)
     Vstate(HY_VELX:HY_VELZ, iC+n) = Data1D(VELX_VAR:VELZ_VAR, iC+n)
     Vstate(HY_PRES        , iC+n) = Data1D(PRES_VAR         , iC+n)
     Vstate(HY_GAMC:HY_GAME, iC+n) = Data1D(GAMC_VAR:GAME_VAR, iC+n)
     Vstate(HY_EINT        , iC+n) = Data1D(EINT_VAR         , iC+n)

  !! [B] magnetic fields for MHD
#ifdef FLASH_USM_MHD
     Vstate(HY_MAGX:HY_MAGZ, iC+n) = Data1D(MAGX_VAR:MAGZ_VAR ,iC+n)
#endif

  !! [C] 3T variables
#ifdef FLASH_UHD_3T
     Vstate(HY_EELE:HY_ERAD, iC+n) = (/Data1D(EELE_VAR,iC+n),Data1D(EION_VAR,iC+n),Data1D(ERAD_VAR,iC+n)/)
#endif

     !! [D] Gravity component
#ifdef GRAVITY
     Vstate(HY_GRAV,iC+n) = DataGrav1D(iC+n)
#endif
  
  !! [E] Species
#if (NSPECIES+NMASS_SCALARS) > 0
     if (hy_fullSpecMsFluxHandling) then
        do ispu = SPECIES_BEGIN, MASS_SCALARS_END !SPECIES_END
           isph= ispu-NPROP_VARS
           SpcState(isph, iC+n) = Data1D(ispu,iC+n)
        enddo
     endif
#endif
  end do !n = -R, R
  !Vstate(HY_GAMC:HY_GAME,iC) = Data1D(GAMC_VAR:GAME_VAR,iC)

  !!**********************!!
  !! BEGIN RECONSTRUCTION !!
  !!**********************!!

  !! half dt & delta
  dtn=dt/delta
  hdtn=0.5*dtn
  qdtn=0.25*dtn

  !! initialize arrays with zero
  sigL=0.;    sigR=0.
  vecL=0.;    vecR=0.
  Wp=0.;      Wm=0.

  call hy_uhd_eigenParameters&
       (Vstate(HY_DENS:HY_GAME,iC),dir,uN,cf&
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
       ,C_alfn=ca,C_slow=cs,A_f=af,A_s=as,B_beta=beta&
#ifdef FLASH_UGLM_MHD
       ,C_hyp=hyp&
#endif
#endif
       )
  
  call hy_uhd_eigenValue&
       (lambda0,uN,cf&
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
       ,C_alfn=ca,C_slow=cs&
#ifdef FLASH_UGLM_MHD
       ,C_hyp=hyp&
#endif
#endif
       )
  call hy_uhd_eigenVector&
       (leig0,reig0,Vstate(HY_DENS:HY_GAME,iC),dir,.false.,cf&
#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
       ,C_alfn=ca,C_slow=cs,A_f=af,A_s=as,B_beta=beta&
#ifdef FLASH_UGLM_MHD
       ,C_hyp=hyp&
#endif
#endif
       )
!  Vstate(HY_GAMC:HY_GAME,iC) = Data1D(GAMC_VAR:GAME_VAR,iC)*Data1D(DENS_VAR,iC)
  !! -------------------------------------------------------------------------------------!
  !! [1] First we compute transverse flux if we are interested in running ----------------!
  !!     multi-dimensional cases ---------------------------------------------------------!
  !! -------------------------------------------------------------------------------------!
  if (NDIM > 1) then

     vm1Ptr => Vstate (:,iC-1)
     vc0Ptr => Vstate (:,iC  )
     vp1Ptr => Vstate (:,iC+1)

     call hy_uhd_upwindTransverseFlux&
          (dir,hy_transOrder,vm1Ptr,vc0Ptr,vp1Ptr,lambda0,leig0,reig0,HY_END_VARS,sig)

#if (NSPECIES+NMASS_SCALARS) > 0
     if (hy_fullSpecMsFluxHandling .AND. present(SpcSig)) then
        vm1Ptr => SpcState (:,iC-1)
        vc0Ptr => SpcState (:,iC  )
        vp1Ptr => SpcState (:,iC+1)

        call hy_uhd_upwindTransverseFlux&
          (dir,hy_transOrder,vm1Ptr,vc0Ptr,vp1Ptr,lambda0,leig0,reig0,HY_NSPEC,SpcSig,speciesScalar=.true.)
     endif
#endif
  endif ! NDIM > 1



  !! -------------------------------------------------------------------------------------!
  !! [2] Apply TVD slope limiter for normal gradients ------------------------------------!
  !! -------------------------------------------------------------------------------------!
  IF (.not. TransUpdateOnly) THEN
     call hy_uhd_TVDslope(dir,Vstate(:,iC-1), Vstate(:,iC), Vstate(:,iC+1), lambda0,leig0,delbar0)

     !! First initialize flattening coefficients
     if (hy_flattening) then
        Flattening = FlatCoeff
     else
        Flattening = 0.
     endif



     !! -------------------------------------------------------------------------------!
     !! [3] Begin reconstruction for GP -----------------------------------------------!
     !! -------------------------------------------------------------------------------!
     !! (a) GP interpolation at the left and right cell interfaces
!!$     vecL = Vstate(:,iC)
!!$     vecR = Vstate(:,iC)
     if (hy_charLimiting) then
        ! Initialize characteristic variables W*
        WStencil(hyEndPrimVar+1:,:) = Vstate(hyEndPrimVar+1:,:)
        NVAR_DO = HY_WAVENUM
     else
        WStencil = Vstate
        NVAR_DO = HY_VARINUM3
     endif

     do nVar=1,hyEndVar
        if (nVar .le. NVAR_DO) then
           if (hy_charLimiting) then
              ! Note: It is important to use eigenvectors of the cell Vc at which the reconstruction of
              !       the two left and right states, Wm and Wp, are considered
              do n = -R, R
                 GPstencil(iC+n) = dot_product(leig0(HY_DENS:hyEndPrimvar,nvar), Vstate(HY_DENS:hyEndPrimVar,iC+n))
              end do
           else
              GPstencil(:) = Vstate(nVar,:)
           endif
        else
           GPstencil(:) = Vstate(nVar,:)
        endif
        !! Calculate the candidate Riemann States from sub stencils
        !! as well as the smoothness indicators
        !! then calculate the nonlinear weights
        
        do m = 1, R+1
           !use the same weights for left/right Riemann states to force symmetries
           CandRS(m,1) = dot_product(hy_gp_Zk(:,2,R+2-m),GPstencil(m+R:m:-1)) !i-1/2
           CandRS(m,2) = dot_product(hy_gp_Zk(:,2,    m),GPstencil(m  :m+R )) !i+1/2
           
           smth_ind(m) = dot_product(hy_gp_Pk(:,1),GPstencil(m:m+R))**2
           do n = 2, R+1
              smth_ind(m) = smth_ind(m) + dot_product(hy_gp_Pk(:,n),GPstencil(m:m+R))**2
           end do

           nonLin_wgts(m,1) = hy_gp_Wk(R+2-m,2)/(tiny+smth_ind(m))**wenoExp
           nonLin_wgts(m,2) = hy_gp_Wk(m,2)/(tiny+smth_ind(m))**wenoExp
        end do

        !! Normalize weights
        sumAlpha = SUM(nonLin_wgts(:,1))
        nonLin_wgts(:,1) = nonLin_wgts(:,1)/sumAlpha
        sumAlpha = SUM(nonLin_wgts(:,2))
        nonLin_wgts(:,2) = nonLin_wgts(:,2)/sumAlpha

        !! Compute interface value at i+1/2
        vecR(nvar) = dot_product(nonLin_wgts(:,2),CandRS(:,2))
        vecL(nvar) = dot_product(nonLin_wgts(:,1),CandRS(:,1))

     enddo


     if (hy_charLimiting) then
        ! characteristic variables at i+1/2 ---------------------------
        vecR(HY_DENS:hyEndPrimVar) = &
             reig0(HY_DENS:hyEndPrimVar,HY_FASTLEFT)*vecR(HY_FASTLEFT)+&
#ifdef FLASH_USM_MHD
             reig0(HY_DENS:hyEndPrimVar,HY_ALFNLEFT)*vecR(HY_ALFNLEFT)+&
#endif
             reig0(HY_DENS:hyEndPrimVar,HY_SLOWLEFT)*vecR(HY_SLOWLEFT)+&
             reig0(HY_DENS:hyEndPrimVar,HY_ENTROPY )*vecR(HY_ENTROPY )+&
             reig0(HY_DENS:hyEndPrimVar,HY_SLOWRGHT)*vecR(HY_SLOWRGHT)+&
#ifdef FLASH_USM_MHD
             reig0(HY_DENS:hyEndPrimVar,HY_ALFNRGHT)*vecR(HY_ALFNRGHT)+&
#endif
             reig0(HY_DENS:hyEndPrimVar,HY_FASTRGHT)*vecR(HY_FASTRGHT)

        ! characteristic variables at i-1/2 ---------------------------
        vecL(HY_DENS:hyEndPrimVar) = &
             reig0(HY_DENS:hyEndPrimVar,HY_FASTLEFT)*vecL(HY_FASTLEFT)+&
#ifdef FLASH_USM_MHD
             reig0(HY_DENS:hyEndPrimVar,HY_ALFNLEFT)*vecL(HY_ALFNLEFT)+&
#endif
             reig0(HY_DENS:hyEndPrimVar,HY_SLOWLEFT)*vecL(HY_SLOWLEFT)+&
             reig0(HY_DENS:hyEndPrimVar,HY_ENTROPY )*vecL(HY_ENTROPY )+&
             reig0(HY_DENS:hyEndPrimVar,HY_SLOWRGHT)*vecL(HY_SLOWRGHT)+&
#ifdef FLASH_USM_MHD
             reig0(HY_DENS:hyEndPrimVar,HY_ALFNRGHT)*vecL(HY_ALFNRGHT)+&
#endif
             reig0(HY_DENS:hyEndPrimVar,HY_FASTRGHT)*vecL(HY_FASTRGHT)
     endif


     !! (b) GP interpolate species and mass scalars
#if (NSPECIES+NMASS_SCALARS) > 0
     if (hy_fullSpecMsFluxHandling) then

       do isph= 1, HY_NSPEC

          ! Interpolation stencil for GP
          GPstencil(:) = Spcstate(isph,:)
          
          do m = 1, R+1
             CandRS(m,1) = dot_product(hy_gp_Zk(:,2,R+2-m),GPstencil(m+R:m:-1)) !i-1/2
             CandRS(m,2) = dot_product(hy_gp_Zk(:,2,    m),GPstencil(m  :m+R )) !i+1/2

             smth_ind(m) = dot_product(hy_gp_Pk(:,1),GPstencil(m:m+R))**2
             do n = 2, R+1
                smth_ind(m) = smth_ind(m) + dot_product(hy_gp_Pk(:,n),GPstencil(m:m+R))**2
             end do

             nonLin_wgts(m,1) = hy_gp_Wk(m,1)/(tiny+smth_ind(m))**wenoExp
             nonLin_wgts(m,2) = hy_gp_Wk(m,2)/(tiny+smth_ind(m))**wenoExp
          end do

          !! Normalize weights
          sumAlpha = SUM(nonLin_wgts(:,1))
          nonLin_wgts(:,1) = nonLin_wgts(:,1)/sumAlpha
          sumAlpha = SUM(nonLin_wgts(:,2))
          nonLin_wgts(:,2) = nonLin_wgts(:,2)/sumAlpha

          !! Compute interface value at i+1/2
          SR(isph) = dot_product(nonLin_wgts(:,1),CandRS(:,1))
          SL(isph) = dot_product(nonLin_wgts(:,2),CandRS(:,2))
          if (6.*(Sr(isph)-Sl(isph))*(SpcState(isph,iC)-0.5*(Sr(isph)+Sl(isph))) &
               > (Sr(isph)-Sl(isph))**2) then
             Sl(isph) = 3.*SpcState(isph,iC) - 2.*Sr(isph)
          endif
          if (6.*(Sr(isph)-Sl(isph))*(SpcState(isph,iC)-0.5*(Sr(isph)+Sl(isph))) &
               <-(Sr(isph)-Sl(isph))**2) then
             Sr(isph) = 3.*SpcState(isph,iC) - 2.*Sl(isph)
          endif
          delbarSp0 = Sr(isph)-Sl(isph)
          Sp6 = 6.*(SpcState(isph,iC)-0.5*(Sr(isph)+Sl(isph)))

          Sl(isph) = Sl(isph)-min(lambda0(HY_ENTROPY),0.)*hdtn*&
               (delbarSp0+(1.+min(lambda0(HY_ENTROPY),0.)*4./3.*hdtn)*Sp6)

          Sr(isph) = Sr(isph)-max(lambda0(HY_ENTROPY),0.)*hdtn*&
               (delbarSp0-(1.-max(lambda0(HY_ENTROPY),0.)*4./3.*hdtn)*Sp6)
       enddo
          

       if (hy_flattening) then
        Sl(:) = Flattening*SpcState(:,iC) + (1.0-Flattening)*Sl(:)
        Sr(:) = Flattening*SpcState(:,iC) + (1.0-Flattening)*Sr(:)
       endif

     endif
#endif /*  (NSPECIES+NMASS_SCALARS) > 0 */
     !! End of polynomial interpolation for PPM


     !! -------------------------------------------------------------------------------------!
     !! [4] Contact steepening for PPM  -----------------------------------------------------!
     !! -------------------------------------------------------------------------------------!
!!$     if (hy_ContactSteepening) then
!!$        temp1 = Vp(HY_DENS) - Vm(HY_DENS)
!!$        if (abs(temp1) > tiny) then
!!$           ! Eqn 1.17 : Second derivatives
!!$           del2rhoR = (Vpp(HY_DENS)-2.*Vp(HY_DENS)+ Vc(HY_DENS))/(6.*delta*delta)
!!$           del2rhoL = ( Vc(HY_DENS)-2.*Vm(HY_DENS)+Vmm(HY_DENS))/(6.*delta*delta)
!!$
!!$           ! Third derivative
!!$           eta_steep = (del2rhoL-del2rhoR)*delta**2/temp1
!!$           if (del2rhoR*del2rhoL >= 0.) then
!!$              eta_steep = 0.
!!$           endif
!!$           if (epsln*min(Vp(HY_DENS),Vm(HY_DENS))-abs(Vp(HY_DENS) - Vm(HY_DENS)) >= 0.) then
!!$              eta_steep = 0.
!!$           endif
!!$
!!$           ! Eqn 1.16
!!$           eta_steep = max(0., min(1., eta1*(eta_steep - eta2)))
!!$
!!$           ! Eqn 3.2
!!$           temp2 = abs(Vp(HY_PRES)-Vm(HY_PRES))/min(Vp(HY_PRES),Vm(HY_PRES))
!!$           temp3 = abs(Vp(HY_DENS)-Vm(HY_DENS))/min(Vp(HY_DENS),Vm(HY_DENS))
!!$
!!$           if (Vc(HY_GAME)*K0*temp3-temp2 < 0.0) then
!!$              eta_steep = 0.
!!$           endif
!!$
!!$           ! Eqn 1.15
!!$           vecL(HY_DENS) = vecL(HY_DENS)*(1.-eta_steep) + (Vm(HY_DENS)+0.5*delbarN(HY_DENS))*eta_steep
!!$           vecR(HY_DENS) = vecR(HY_DENS)*(1.-eta_steep) + (Vp(HY_DENS)-0.5*delbarP(HY_DENS))*eta_steep
!!$        endif
!!$     endif
!!$     !! End of Contact steepening for PPM

     !! -------------------------------------------------------------------------------------!
     !! [5] Flattening check    -------------------------------------------------------------!
     !! -------------------------------------------------------------------------------------!
     if (hy_flattening) then
        vecL(:) = Flattening*Vstate(:,iC) + (1.0-Flattening)*vecL(:)
        vecR(:) = Flattening*Vstate(:,iC) + (1.0-Flattening)*vecR(:)
     endif

     !! -------------------------------------------------------------------------------------!
     !! [6] Monotonicity check --------------------------------------------------------------!
     !! -------------------------------------------------------------------------------------!
     ! Ensure that the interpolated values lie between the cell-centered values
     ! Limit according to Colella-Woodward Eqn 1.10
     do n=HY_DENS,hyEndVar
        !! NOTE:
        !! This monotone preserving check is not needed for weno theoretically, 
        !! but it helps to preserve symmetry and we keep it here.
        if ( (vecR(n) - Vstate(n,iC))*(Vstate(n,iC)-vecL(n)) <= 0.) then
           vecL(n) = Vstate(n,iC)
           vecR(n) = Vstate(n,iC)
        endif

        if ( 6.*(vecR(n)-vecL(n))*(Vstate(n,iC)-0.5*(vecL(n)+vecR(n))) > (vecR(n) - vecL(n))**2  ) then
           vecL(n) = 3.*Vstate(n,iC) - 2.*vecR(n)
        endif
        if ( 6.*(vecR(n)-vecL(n))*(Vstate(n,iC)-0.5*(vecL(n)+vecR(n))) < -(vecR(n) - vecL(n))**2  ) then
           vecR(n) = 3.*Vstate(n,iC) - 2.*vecL(n)
        endif
     enddo
     C1 = vecR(HY_DENS:hyEndVar) - vecL(HY_DENS:hyEndVar)
     C2 = 3.*(vecR(HY_DENS:hyEndVar) + vecL(HY_DENS:hyEndVar) - 2.*Vstate(HY_DENS:hyEndVar,iC))
     C0 = Vstate(HY_DENS:hyEndVar,iC) - C2(HY_DENS:hyEndVAr)/12.
     
     !! End of Contact steepeing, Flattening, and Monotonicity constraint for PPM


     !! -------------------------------------------------------------------------------------!
     !! [7] Take initial guesses for the left and right states-------------------------------!
     !! -------------------------------------------------------------------------------------!
     !! PPM coefficients for parabolic interpolations
     delW(HY_DENS:hyEndVar) = C1(HY_DENS:hyEndVar)!vecR(HY_DENS:hyEndVar)-vecL(HY_DENS:hyEndVar)
     W6(HY_DENS:hyEndVar)   = -C2(HY_DENS:hyEndVar) 
                             

     !! [7-a] Right states
     !! Primary variables first
     lambdaMax =max(lambda0(HY_FASTRGHT),0.)
     Wp(HY_DENS:hyEndPrimVar) = vecR(HY_DENS:hyEndPrimVar) - lambdaMax*hdtn &
          *(delW(HY_DENS:hyEndPrimVar) - (1.0 - lambdaMax*hdtn*4./3.)*W6(HY_DENS:hyEndPrimVar))

     !! Secondary variables, gamc, game, eint, 3T vars, grav
     lambdaMax =max(lambda0(HY_ENTROPY),0.)
     Wp(hyEndPrimVar+1:hyEndVar) = vecR(hyEndPrimVar+1:hyEndVar) - lambdaMax*hdtn &
          *(delW(hyEndPrimVar+1:hyEndVar) - (1.0 - lambdaMax*hdtn*4./3.)*W6(hyEndPrimVar+1:hyEndVar))

     !! [7-b] Left states
     !! Primary variables first
     lambdaMin = -min(lambda0(HY_FASTLEFT),0.)
     Wm(HY_DENS:hyEndPrimVar) = vecL(HY_DENS:hyEndPrimVar) + lambdaMin*hdtn &
          *(delW(HY_DENS:hyEndPrimVar) + (1.0 - lambdaMin*hdtn*4./3.)*W6(HY_DENS:hyEndPrimVar))

     !! Secondary variables, gamc, game, eint, 3T vars, grav
     lambdaMin = -min(lambda0(HY_ENTROPY),0.)
     Wm(hyEndPrimVar+1:hyEndVar) = vecL(hyEndPrimVar+1:hyEndVar) + lambdaMin*hdtn &
          *(delW(hyEndPrimVar+1:hyEndVar) + (1.0 - lambdaMin*hdtn*4./3.)*W6(hyEndPrimVar+1:hyEndVar))

     !! [7-c] Apply constraints
     !! Force constant state if simple gamma laws
#ifdef FLASH_EOS_GAMMA
     Wp(HY_GAMC:HY_GAME)=Data1D(GAMC_VAR:GAME_VAR,iC)
     Wm(HY_GAMC:HY_GAME)=Data1D(GAMC_VAR:GAME_VAR,iC)
#endif

     !! [7-d] Gravity component shoud only be spatially reconstructed, 
     !!       without being characteristically traced in time along with fluid's wave
#ifdef GRAVITY
     Wp(HY_GRAV) = vecR(HY_GRAV)
     Wm(HY_GRAV) = vecL(HY_GRAV)
#endif
     !! End of initial guesses
     !! End of high-order polynomial interpolations for PPM interface values


     !! -------------------------------------------------------------------------------------!
     !! [8] Advance the above interpolated interface values by 1/2 time step using ----------!
     !!     characteristic tracing method     -----------------------------------------------!
     !! -------------------------------------------------------------------------------------!
     do n=1,HY_WAVENUM
        
        constA = dot_product(leig0(HY_DENS:hyEndPrimVar,n), delW(HY_DENS:hyEndPrimVar))
        constB = dot_product(leig0(HY_DENS:hyEndPrimVar,n),  -W6(HY_DENS:hyEndPrimVar))

        if (hy_RiemannSolver == ROE) then
           if (lambda0(n) < 0.) then
              ! PPM step 10
              !! Left states:
              vecL(HY_DENS:hyEndPrimVar) =  &
                .5*(-1.-   dtn*lambda0(n)                          )*reig0(HY_DENS:hyEndPrimVar,n)*constA &
              +.25*( 1.+2.*dtn*lambda0(n)+4./3.*(dtn*lambda0(n))**2)*reig0(HY_DENS:hyEndPrimVar,n)*constB

              sigL(HY_DENS:hyEndPrimVar) = sigL(HY_DENS:hyEndPrimVar) + vecL(HY_DENS:hyEndPrimVar)

           elseif (lambda0(n) > 0.) then
              !! Right states:
              vecR(HY_DENS:hyEndPrimVar) =  &
                .5*( 1.-   dtn*lambda0(n)                          )*reig0(HY_DENS:hyEndPrimVar,n)*constA &
              +.25*( 1.-2.*dtn*lambda0(n)+4./3.*(dtn*lambda0(n))**2)*reig0(HY_DENS:hyEndPrimVar,n)*constB

              sigR(HY_DENS:hyEndPrimVar) = sigR(HY_DENS:hyEndPrimVar) + vecR(HY_DENS:hyEndPrimVar)

           endif
        else
           !! Left and right states for HLL* type solvers:
           !! For more detail, see "Athena: A new code for astrophysical MHD"
           !! by Stone, Gardiner, Teuben, Hawley, Simon, arXiv:0804.0402v1 [astro-ph] 2 Apr 2008
           !! Apply monotone slope limiting for normal flux
           !! PPM step 10

           !! Left states:
           vecL(HY_DENS:hyEndPrimVar) =  &
                .5*(-1.-   dtn*lambda0(n)                          )*reig0(HY_DENS:hyEndPrimVar,n)*constA &
              +.25*( 1.+2.*dtn*lambda0(n)+4./3.*(dtn*lambda0(n))**2)*reig0(HY_DENS:hyEndPrimVar,n)*constB

           sigL(HY_DENS:hyEndPrimVar) = sigL(HY_DENS:hyEndPrimVar) + vecL(HY_DENS:hyEndPrimVar)

           !! Right states:
           vecR(HY_DENS:hyEndPrimVar) =  &
                .5*( 1.-   dtn*lambda0(n)                          )*reig0(HY_DENS:hyEndPrimVar,n)*constA &
              +.25*( 1.-2.*dtn*lambda0(n)+4./3.*(dtn*lambda0(n))**2)*reig0(HY_DENS:hyEndPrimVar,n)*constB

           sigR(HY_DENS:hyEndPrimVar) = sigR(HY_DENS:hyEndPrimVar) + vecR(HY_DENS:hyEndPrimVar)

        endif
     enddo ! do n=1,HY_WAVENUM

 
     !! -------------------------------------------------------------------------------------!
     !! [9] Consider lower order schemes for 3T variables if requested ----------------------!
     !! -------------------------------------------------------------------------------------!
#ifdef FLASH_UHD_3T
     IF (hy_3Torder .ne. 3) THEN
        if (hy_3Torder == 1) then
           Wp(HY_EINT:HY_ERAD) = Vstate(HY_EINT:HY_ERAD,iC)
           Wm(HY_EINT:HY_ERAD) = Vstate(HY_EINT:HY_ERAD,iC)

        elseif (hy_3Torder == 2) then


           Wp(HY_EINT:HY_ERAD)=Vstate(HY_EINT:HY_ERAD,iC)&
                +0.5*delbar0(HY_EINT:HY_ERAD)*(1.-Flattening)

           Wm(HY_EINT:HY_ERAD)=Vstate(HY_EINT:HY_ERAD,iC)&
                -0.5*delbar0(HY_EINT:HY_ERAD)*(1.-Flattening)

           do nVar=HY_EINT,HY_ERAD
              Wm(nVar) = max(min(Vstate(nVar,iC),Wm(nVar)),min(max(Vstate(nVar,iC),Wm(nVar)),Wm(nVar)))
              Wp(nVar) = max(min(Vstate(nVar,iC),Wp(nVar)),min(max(Vstate(nVar,iC),Wp(nVar)),Wp(nVar)))
           enddo

           Wp(HY_EINT:HY_ERAD)=Wp(HY_EINT:HY_ERAD)&
                -max(lambda0(HY_ENTROPY),0.)*hdtn*delbar0(HY_EINT:HY_ERAD)*(1.-Flattening)

           Wm(HY_EINT:HY_ERAD)=Wm(HY_EINT:HY_ERAD)&
                -min(lambda0(HY_ENTROPY),0.)*hdtn*delbar0(HY_EINT:HY_ERAD)*(1.-Flattening)
        endif
     ENDIF
#endif


     !! -------------------------------------------------------------------------------------!
     !! [10] Finalize the Riemann states in 1D normal direction -----------------------------!
     !! -------------------------------------------------------------------------------------!
     !! Riemann states in normal direction
     !! Note that gamc, game, grav, & 3T variables are treated separately in the above
     Wm(HY_DENS:hyEndPrimVar) = C0(HY_DENS:hyEndPrimVar)+sigL(HY_DENS:hyEndPrimVar)
     Wp(HY_DENS:hyEndPrimVar) = C0(HY_DENS:hyEndPrimVar)+sigR(HY_DENS:hyEndPrimVar)

#if defined(FLASH_USM_MHD) || defined(FLASH_UGLM_MHD)
     Wm(HY_DENS:hyEndPrimVar) = Wm(HY_DENS:hyEndPrimVar)-hdtn*aBnormal(HY_DENS:hyEndPrimVar)*dnBnormal
     Wp(HY_DENS:hyEndPrimVar) = Wp(HY_DENS:hyEndPrimVar)-hdtn*aBnormal(HY_DENS:hyEndPrimVar)*dnBnormal
#ifdef FLASH_UGLM_MHD
     Wm(HY_DENS:hyEndPrimVar) = Wm(HY_DENS:hyEndPrimVar)-hdtn*aGLMnormal(HY_DENS:hyEndPrimVar)*dnGLMnormal
     Wp(HY_DENS:hyEndPrimVar) = Wp(HY_DENS:hyEndPrimVar)-hdtn*aGLMnormal(HY_DENS:hyEndPrimVar)*dnGLMnormal
#endif
#endif

  ENDIF ! end of IF (.not. TransUpdateOnly) THEN
End Subroutine hy_uhd_DataReconstructNormalDir_GP
