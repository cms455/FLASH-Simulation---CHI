!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_recordSpectrumCell
!!
!! NAME
!!
!!  thsc_recordSpectrumCell
!!
!! SYNOPSIS
!!
!!  call thsc_recordSpectrumCell (integer, intent (in) :: tagIR, 
!!                                real,    intent (in) :: Nele,
!!                                real,    intent (in) :: Tele,
!!                                real,    intent (in) :: Tion,
!!                                real,    intent (in) :: cenX,
!!                                real,    intent (in) :: cenY,
!!                                real,    intent (in) :: cenZ,
!!                                real,    intent (in) :: velX,
!!                                real,    intent (in) :: velY,
!!                                real,    intent (in) :: velZ,
!!                                real,    intent (in) :: cellState (:))
!!
!! DESCRIPTION
!!
!!  The current information about the interaction region (IR) cell is added to the IR cell
!!  data array.
!!
!! ARGUMENTS
!!
!!  tagIR     : the IR cell tag
!!  Nele      : the current electron number density of the IR cell
!!  Tele      : the current electron temperature of the IR cell
!!  Tion      : the current ion temperature of the IR cell
!!  cenX      : the x-component of the IR cell center
!!  cenY      : the y-component of the IR cell center
!!  cenZ      : the z-component of the IR cell center
!!  velX      : the x-component of the bulk fluid velocity in the IR cell
!!  velY      : the y-component of the bulk fluid velocity in the IR cell
!!  velZ      : the z-component of the bulk fluid velocity in the IR cell
!!  cellState : the IR cell state vector
!!
!! NOTES
!!          
!!***

subroutine thsc_recordSpectrumCell (tagIR,            &
                                    Nele, Tele, Tion, &
                                    cenX, cenY, cenZ, &
                                    velX, velY, velZ, &
                                    cellState         )

  implicit none

  integer, intent (in) :: tagIR
  real,    intent (in) :: Nele
  real,    intent (in) :: Tele
  real,    intent (in) :: Tion
  real,    intent (in) :: cenX
  real,    intent (in) :: cenY
  real,    intent (in) :: cenZ
  real,    intent (in) :: velX
  real,    intent (in) :: velY
  real,    intent (in) :: velZ
  real,    intent (in) :: cellState  (:)

  return
end subroutine thsc_recordSpectrumCell
