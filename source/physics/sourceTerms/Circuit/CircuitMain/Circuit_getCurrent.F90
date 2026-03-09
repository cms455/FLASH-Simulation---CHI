!!****f* source/physics/sourceTerms/Circuit/CircuitMain/Circuit_getCurrent
!!
!! NAME
!!
!! 
!!
!! SYNOPSIS
!!
!! call Circuit_getCurrent(real(OUT)    :: IloadNew,
!!                         real(OUT)    :: IloadOld)
!!
!! DESCRIPTION
!!
!!   Fetches the current through the domain at the time levels n & n+1
!!
!! ARGUMENTS
!!
!!   IloadNew : current at t^n+1
!!   IloadOld : current at t^n
!!
!! NOTES
!!   
!!***

subroutine Circuit_getCurrent(IloadOld, IloadNew)
   use circ_commonData, ONLY: circ_IloadOld, circ_IloadNew
   implicit none
   real, intent(OUT) :: IloadOld, IloadNew

   IloadOld = circ_IloadOld
   IloadNew = circ_IloadNew
   return
end subroutine Circuit_getCurrent
