!!****if* source/Grid/GridSolvers/HYPRE/UG/gr_hypreGridStatus
!!
!!  NAME 
!!
!!  gr_hypreGridStatus
!!
!!  SYNOPSIS
!!
!!  call gr_hypreGridStatus (integer(IN)  :: blockCount,
!!                           integer(IN), dimension(blockCount) :: blockList,
!!                  OPTIONAL,integer(IN)  :: nvars,
!!                  OPTIONAL,logical(IN)  :: doAniso,
!!                  OPTIONAL,logical(IN)  :: doMag)
!!
!!  DESCRIPTION 
!!      With AMR mesh verifies if the grid has been modified, if
!!      modified it resets the HYPRE grid object. If called first time 
!!      it sets up the HYPRE grid. 
!!
!! ARGUMENTS
!!
!!   blockCount     : The number of blocks in the list.   
!!   blockList      : The list of blocks on which the solution must be updated.
!!   nvars          : Number of variables, also number of equations, for a
!!                    system. Default is 1.
!!   doAniso        : Optional logical flag to set up the grid for anisotropic diffusion
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!   HYPRE grid is setup only once in UG. 
!!
!!***

#include "Flash.h"

subroutine gr_hypreGridStatus (blockCount, blockList, nvars, doAniso, doMag)
  
  use gr_hypreData,     ONLY : gr_hypreGridIsSetUp,    &
                               gr_hypreGridIsForAniso, &
                               gr_hypreGridIsForMag
  use gr_interface,     ONLY : gr_hypreSetupGrid
  
  implicit none
  
#include "constants.h" 
  
  integer, intent(IN):: blockCount  
  integer, dimension(blockCount),intent(IN):: blockList
  integer, intent(IN),OPTIONAL :: nvars
  logical, intent(IN),OPTIONAL :: doAniso
  logical, intent(IN),OPTIONAL :: doMag

  integer :: nvarsLoc  
  logical :: forceSetup
  logical :: doAnisoLoc, doMagLoc 
 
  if (present(nvars)) then
     nvarsLoc = nvars
  else
     nvarsLoc = 1
  end if

  if (present(doAniso)) then
     doAnisoLoc = doAniso
  else
     doAnisoLoc = .false.
  end if
 
  if (present(doMag)) then
     doMagLoc = doMag
  else
     doMagLoc = .false.
  end if

  !PRINT*, "GLOBAL LOGICALS"
  !PRINT*, gr_hypreGridIsSetUp
  !PRINT*, gr_hypreGridIsForAniso
  !PRINT*, gr_hypreGridIsForMag
  !PRINT*, "LOCAL LOGICALS"
  !PRINT*, doAnisoLoc
  !PRINT*, doMagLoc

  if (.not. gr_hypreGridIsSetUp) then 
     !! setup grid first time
     call gr_hypreSetupGrid (blockCount, blockList, nvarsLoc, doAnisoLoc, doMagLoc)
  else
     forceSetup = ( gr_hypreGridIsForAniso .NEQV. doAnisoLoc )
     if (.not. forceSetup) then
        forceSetup = ( gr_hypreGridIsForMag .NEQV. doMagLoc )
     end if
     if (forceSetup) then
        call gr_hypreDestroyGrid ()
        call gr_hypreSetupGrid (blockCount, blockList, nvarsLoc, doAnisoLoc, doMagLoc)
     end if
  end if
  
  return
  
end subroutine gr_hypreGridStatus
