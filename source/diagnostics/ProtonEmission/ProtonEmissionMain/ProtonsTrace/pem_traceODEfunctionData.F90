!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsTrace/pem_traceODEfunctionData
!!
!! NAME
!!
!!  pem_traceODEfunctionData
!!
!! SYNOPSIS
!!
!!  use pem_traceODEfunctionData
!!  
!! DESCRIPTION
!!
!!  Data module serving as data transmitter to the proton tracing ODE functions
!!  ---------------------------------------------------------------------------
!!   
!!   B(x,y,z)InvC   : magnetic flux density / speed of light components in (x,y,z)-direction
!!   E(x,y,z)       : electric field components in (x,y,z)-direction
!!   Qm             : proton charge per unit mass
!!   (x,y,z)maxCell : the highest (x,y,z)-coordinate of the cell
!!   (x,y,z)minCell : the lowest (x,y,z)-coordinate of the cell
!!  
!! NOTES
!!
!!  All of the variables in here need to have the 'threadprivate' omp attribute!
!!
!!***

Module pem_traceODEfunctionData

  implicit none

  real,    save :: BxInvC, ByInvC, BzInvC
  real,    save :: Ex, Ey, Ez
  real,    save :: Qm
  real,    save :: xmaxCell, ymaxCell, zmaxCell
  real,    save :: xminCell, yminCell, zminCell

  !$omp threadprivate (BxInvC, ByInvC, BzInvC,        &
  !$omp                Ex, Ey, Ez,                    &
  !$omp                Qm,                            &
  !$omp                xmaxCell, ymaxCell, zmaxCell,  &
  !$omp                xminCell, yminCell, zminCell   )

end Module pem_traceODEfunctionData
