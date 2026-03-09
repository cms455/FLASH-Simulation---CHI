!!****f* source/physics/sourceTerms/Circuit/Circuit_getCurrent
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
!!   IloadNew : 
!!   IloadOld : 
!!
!! NOTES
!!   
!!***

subroutine Circuit_getCurrent(IloadOld, IloadNew)
      implicit none
      real, intent(OUT) :: IloadOld, IloadNew
      IloadOld = 0.
      IloadNew = 0.
      return
end subroutine Circuit_getCurrent
