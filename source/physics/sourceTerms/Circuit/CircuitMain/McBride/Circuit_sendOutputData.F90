!!****f* source/physics/sourceTerms/Circuit/CircuitMain/McBride/Circuit_sendOutputData
!!
!! NAME
!!  Circuit_sendOutputData
!!
!! SYNOPSIS
!!
!!  Circuit_sendOutputData()
!!
!! DESCRIPTION
!!
!!  Sends any data from the Circuit unit (stored in Circuit_data) to the
!!  IO unit, through the IO_setScalar interface, for checkpointing.
!!  Can retrieve the data upon restart in Circuit_init through the
!!  IO_getScalar interface.
!!
!! ARGUMENTS
!!
!! USES
!!
!!  IO_setScalar, which puts a scalar into the IO unit so it can make
!!  it into a checkpoint.
!!
!! USED BY
!!
!!  IO_updateScalars, which calls this function to let Circuit know that
!!  the scalars need to be updated for a checkpoint or plot file
!!
!!
!!
!!***

subroutine Circuit_sendOutputData()

  use Circuit_data
  use IO_interface, ONLY : IO_setScalar 

implicit none

  call circ_commonSendOutputData()

  call IO_setScalar("circ_Istack", circ_IstackOld)
  call IO_setScalar("circ_Vc", circ_VcOld)

end subroutine Circuit_sendOutputData

