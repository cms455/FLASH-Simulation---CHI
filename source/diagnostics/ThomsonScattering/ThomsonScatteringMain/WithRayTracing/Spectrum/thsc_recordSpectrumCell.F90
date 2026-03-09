!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_recordSpectrumCell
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

  use ThomsonScattering_data, ONLY : thsc_cellIR,           &
                                     thsc_localIRcellCount, &
                                     thsc_numberOfAtoms

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

  use thsc_interface,         ONLY : thsc_cellAtomNumberFractions

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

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

  integer :: first, last
!
!
!     ...Add the IR cell data.
!
!
  if (tagIR > thsc_localIRcellCount) then
      call Driver_abortFlash ("thsc_recordSpectrumCell: Too many IR cells!")
  end if

  thsc_cellIR (IR_NELE, tagIR) = Nele
  thsc_cellIR (IR_TELE, tagIR) = Tele
  thsc_cellIR (IR_TION, tagIR) = Tion
  thsc_cellIR (IR_CENX, tagIR) = cenX
  thsc_cellIR (IR_CENY, tagIR) = cenY
  thsc_cellIR (IR_CENZ, tagIR) = cenZ
  thsc_cellIR (IR_VELX, tagIR) = velX
  thsc_cellIR (IR_VELY, tagIR) = velY
  thsc_cellIR (IR_VELZ, tagIR) = velZ

  first = IR_CELL_ATTRCOUNT + 1
  last  = IR_CELL_ATTRCOUNT + thsc_numberOfAtoms

  call thsc_cellAtomNumberFractions (cellState, thsc_cellIR (first:last, tagIR))
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_recordSpectrumCell
