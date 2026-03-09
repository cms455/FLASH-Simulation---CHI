
!!****f* physics/materialProperties/Conductivity/ConductivityMain/unitTest
!!
!! NAME
!!
!!  Cond_unitTest
!!
!! SYNOPSIS
!!
!!  Cond_unitTest(integer, intent(in)::fileUnit,
!!                        logical, intent(inout)::perfect  )
!!
!! DESCRIPTION
!!
!!  This is a unitTest setup for testing the Conductivity
!!      unit.  Normally called from Driver_evolveFlash within a Simulation unitTest
!!  See, for example, source/physics/materialProperties/Conductivity/ConductivityMain/unitTest
!!
!! ARGUMENTS
!!
!!    fileUnit  -- number of file unit for diagnostic output
!!    perfect   -- if .true., unitTest has returned correctly
!! 
!! NOTES
!!  In the Simulation unit, you must set your Config file to 
!!    REQUIRES physics/materialProperties/Conductivity/ConductivityMain/unitTest

!!
!!***

subroutine Cond_unitTest(fileUnit,perfect)
!------------------------------------------------------------------------
    implicit none
    
 
    integer, intent(in)         :: fileUnit
    logical, intent(inout)      :: perfect
 
end subroutine Cond_unitTest
