!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_updatePlasma
!!
!! NAME
!!
!!  thsc_updatePlasma
!!
!! SYNOPSIS
!!
!!  call thsc_updatePlasma (integer (in) :: blockCount, 
!!                          integer (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Updates the physical variables of all cells on all blocks owned by the current processor
!!  after laser energy from the Thomson scattering has been deposited in the domain. This is
!!  done by calling Eos.
!!
!! ARGUMENTS
!!
!!  blockCount : number of blocks on current processor
!!  blockList  : all block ID numbers
!!
!! NOTES
!!
!!***

subroutine thsc_updatePlasma (blockCount,blockList)

  implicit none
  
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine thsc_updatePlasma
