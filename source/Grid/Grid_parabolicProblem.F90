!!****if* source/Grid/Grid_parabolicProblem
!!
!! NAME
!!
!!  Grid_parabolicProblem
!!
!! SYNOPSIS
!!
!!
!!  DESCRIPTION 
!!
!!      Module to definie data structure that holds information about the linear system
!!      a particular solver would want to solve
!!      

module Grid_parabolicProblem

    implicit none

#include "constants.h"
#include "Flash.h"

    type parabolicProblemParms
        integer, dimension(:),       allocatable :: iFactorA    ! Stores indices into solnvec for LHS term (weighting factors)
        real,    dimension(:),       allocatable :: FactorA     ! Constant coefficient for LHS term (weighting factor)
        integer, dimension(:,:,:,:), allocatable :: iFactorB    ! Indices in iFactorBMapVisc for transport coefficients
        real,    dimension(:,:,:,:), allocatable :: FactorB     ! Constant coefficients for transport/gradient terms
        integer, dimension(:,:,:,:), allocatable :: iFactorV    ! Indices in iFactorBMapVisc for transport coefficients
        real,    dimension(:,:,:,:), allocatable :: FactorV     ! Constant coefficients for transport/gradient terms
        integer, dimension(:,:),     allocatable :: iFactorC    ! Indices in solnvec with inter variable coupling coefficients
        real,    dimension(:,:),     allocatable :: FactorC     ! Constant coefficients for coupling coefficients
        integer, dimension(:),       allocatable :: iFactorD    ! Indices in solnvec to map to
        real,    dimension(:),       allocatable :: FactorD     ! Constant coefficient for each variable to multiply constant source


        ! These are currently only used in cylindrical geometry when solving for vector transport equations (viscosity/resistivity)
        
        integer, dimension(:,:,:),   allocatable :: iFactorE    ! Indices in solnvec to map to
        real,    dimension(:,:,:),   allocatable :: FactorE     ! Constant coefficients for transport/gradient terms involving geometric source terms        
        
        integer, dimension(:,:,:),   allocatable :: iFactorF    ! Indices in solnvec to map to
        real,    dimension(:,:,:),   allocatable :: FactorF     ! Constant coefficients for transport/gradient terms involving geometric source terms        

        integer, dimension(:,:),     allocatable :: iFactorG    ! Indices in solnvec with inter variable coupling coefficients
        real,    dimension(:,:),     allocatable :: FactorG     ! Constant coefficients for coupling coefficients



        integer, dimension(:),       allocatable :: iVar        ! Stores indices into solnvec for variables to solve
        integer, dimension(:),       allocatable :: iFluxMap    ! Stores unique indices into solnvec
        integer, dimension(:),       allocatable :: iFlux       ! Stores indices in iFluxMapVisc for each variable's maximum flux
        real,    dimension(:),       allocatable :: Flux        ! Stores indices in iFluxMapVisc for each variable's maximum flux
        integer, dimension(:),       allocatable :: mode        ! Flux limiter mode to use for each variable  
        integer                                  :: avgMethod   ! Averaging method to use when calculating boundary transport coefficients.
        integer, dimension(:,:,:),   allocatable :: bcTypes     ! Boundary condition flag
        real,    dimension(:,:,:),   allocatable :: bcValues    ! Value or slope at boundary - when using Neumann or Dirichlet BC's
        real                                     :: theta       !Implicitness of solve
        integer                                  :: iSolution   ! Handle so we can keep track of what equation we are solving. Needs to be unique for each diffusion equation
        integer, dimension(:),       allocatable :: GridTypes   ! Stencil locations for variables in problem
        logical                                  :: useEdgeCenteredCrossDerivs
        integer                                  :: nvars
    end type parabolicProblemParms


    integer, parameter :: ARITHMETIC_MEAN=0, HARMONIC_MEAN=1

    interface avgCoeffs
       module procedure avgCoeffs2, avgCoeffs4
    end interface avgCoeffs
contains

    function Grid_initParabolicProblem(nvars, iSolution) result(problem)
            integer, intent(IN) :: nvars, iSolution
            type(parabolicProblemParms) :: problem

            allocate(problem%iVar(nvars));                        problem%iVar=0
            allocate(problem%iFlux(nvars));                       problem%iFlux=0
            allocate(problem%Flux(nvars));                        problem%Flux=0.
            allocate(problem%FactorB(nvars,nvars,NDIM,NDIM));     problem%FactorB=0.
            allocate(problem%iFactorB(nvars,nvars,NDIM,NDIM));    problem%iFactorB=0
            allocate(problem%FactorV(nvars,nvars,NDIM,NDIM));     problem%FactorV=0.
            allocate(problem%iFactorV(nvars,nvars,NDIM,NDIM));    problem%iFactorV=0
            allocate(problem%mode(nvars));                        problem%mode=0
            allocate(problem%FactorE(nvars,nvars,NDIM));          problem%FactorE=0.
            allocate(problem%iFactorE(nvars,nvars,NDIM));         problem%iFactorE=0.
            allocate(problem%FactorF(nvars,nvars,NDIM));          problem%FactorF=0.
            allocate(problem%iFactorF(nvars,nvars,NDIM));         problem%iFactorF=0.
            allocate(problem%FactorG(nvars,nvars));               problem%FactorG=0.
            allocate(problem%iFactorG(nvars,nvars));              problem%iFactorG=0.
            allocate(problem%iFactorA(nvars));                    problem%iFactorA=0
            allocate(problem%FactorA(nvars));                     problem%FactorA=0.
            allocate(problem%iFactorD(nvars));                    problem%iFactorD=0
            allocate(problem%FactorD(nvars));                     problem%FactorD=0.
            allocate(problem%FactorC(nvars,nvars));               problem%FactorC=0.
            allocate(problem%iFactorC(nvars,nvars));              problem%iFactorC=0
            allocate(problem%bcTypes(NDIM,nvars,2));              problem%bcTypes=0
            allocate(problem%bcValues(NDIM,nvars,2));             problem%bcValues=0.
            allocate(problem%GridTypes(nvars));                   problem%GridTypes=CENTER
            problem%avgMethod=ARITHMETIC_MEAN
            problem%theta     = 1.            
            problem%iSolution = iSolution
            problem%useEdgeCenteredCrossDerivs = .true.
            problem%nvars = nvars
    end function Grid_initParabolicProblem

    elemental function avgCoeffs2(x,y,method) result(avgCoeffs)
      real, intent(in) :: x, y
      integer, intent(in) :: method
      real :: avgCoeffs
      if (method == ARITHMETIC_MEAN) then
         avgCoeffs=.5*(x+y)
      elseif (method == HARMONIC_MEAN) then
         avgCoeffs=2*x*y/(x+y)
      end if
    end function avgCoeffs2



    elemental function avgCoeffs4(x,y,z,w,method) result(avgCoeffs)
      real, intent(in) :: x, y, z, w
      integer, intent(in) :: method
      real :: avgCoeffs
      real :: x1,x2
      if (method == ARITHMETIC_MEAN) then
         avgCoeffs=.25*(x+y+z+w)
      elseif (method == HARMONIC_MEAN) then
      !   avgCoeffs=4./(1./x + 1./y + 1./z + 1./w)
         ! Recursive harmonic mean uses only 3 divisions, 4 mults, and 3 adds instead of 5 divisions, and 3 adds
         x1=x*y/(x+y)
         x2=z*w/(z+w)
         avgCoeffs=4*x1*x2/(x1+x2)
      end if
    end function avgCoeffs4




end module Grid_parabolicProblem

