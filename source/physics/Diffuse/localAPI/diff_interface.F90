!!****ih* source/physics/Diffuse/localAPI/diff_interface
!!
!! NAME
!!   diff_interface
!!
!! SYNOPSIS
!!   use diff_interface,ONLY: diff_advanceTherm
!!
!! DESCRIPTION
!! This is the header file for the diffuse module that defines some of its
!! internal routine interfaces.
!!***
Module diff_interface
#include "constants.h"
#include "Flash.h"


  interface
     subroutine diff_advanceTherm(blockCount,blockList,dt,pass)
       implicit none
       integer,intent(IN) :: blockCount
       integer,dimension(blockCount),intent(IN) :: blockList
       real,intent(in) :: dt
       integer, OPTIONAL, intent(IN):: pass
     end subroutine diff_advanceTherm
  end interface

  interface
     subroutine diff_advanceMag(blockCount,blockList,dt,pass)
       implicit none
       integer,intent(IN) :: blockCount
       integer,dimension(blockCount),intent(IN) :: blockList
       real,intent(in) :: dt
       integer, OPTIONAL, intent(IN):: pass
     end subroutine diff_advanceMag
  end interface

  interface
     subroutine diff_advanceVisc(blockCount,blockList,dt,pass)
       implicit none
       integer,intent(IN) :: blockCount
       integer,dimension(blockCount),intent(IN) :: blockList
       real,intent(in) :: dt
       integer, OPTIONAL, intent(IN):: pass
     end subroutine diff_advanceVisc
  end interface

  interface
     subroutine diff_computeAX (blockID, blkLimits, blkLimitsGC, iVar, iFactorA, dt, theta, AX,iFactorC, iFactorD)
       implicit none
       integer, intent(IN) :: blockID
       integer, dimension(2,MDIM),intent(IN) :: blkLimits
       integer, dimension(2,MDIM),intent(IN) :: blkLimitsGC
       integer,intent(IN) :: iVar
       integer,intent(IN) :: iFactorA
       real,intent(IN):: dt
       real,intent(IN):: theta   
       real,intent(OUT) :: AX (blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS), &
            blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS), &
            blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS))
       integer,intent(IN),OPTIONAL :: iFactorC
       integer,intent(IN),OPTIONAL :: iFactorD
     end subroutine diff_computeAX
  end interface

  interface
     subroutine diff_computeblkAMat(blockID, NZ, N, dt, theta, AA, JA, IA, UPTR, iFactorA, iFactorB, iFactorC)
       implicit none
       integer, intent (IN)  :: blockID
       integer, intent (IN)  :: NZ
       integer, intent (IN)  :: N 
       real,    intent (IN)  :: dt
       real,    intent (IN)  :: theta  
       real,    intent (OUT) :: AA  (NZ)
       integer, intent (OUT) :: JA  (NZ)
       integer, intent (OUT) :: IA  (N+1)
       integer, intent (OUT) :: UPTR(N)  
       integer, intent(IN)   :: iFactorA
       integer, intent(IN)   :: iFactorB
       integer, OPTIONAL, intent(IN) :: iFactorC 
     end subroutine diff_computeblkAMat
  end interface

  interface
      subroutine diff_getEdgeEfields(blockID, blkLimitsGC, U, blockEz, blockEy, blockEx)
          implicit none
          integer, intent(IN) :: blockID
          integer, dimension(LOW:HIGH,MDIM), intent(IN) :: blkLimitsGC
          real, POINTER, dimension(:,:,:,:) :: U
#ifdef FIXEDBLOCKSIZE
          real, intent(OUT)           :: blockEz(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)

          real, intent(OUT), OPTIONAL :: blockEy(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)

          real, intent(OUT), OPTIONAL :: blockEx(GRID_ILO_GC:GRID_IHI_GC+1,&
                GRID_JLO_GC:GRID_JHI_GC+1,&
                GRID_KLO_GC:GRID_KHI_GC +1)
#else
          real, intent(OUT)           :: blockEz(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1, &
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )

          real, intent(OUT), OPTIONAL :: blockEy(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1,&
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )

          real, intent(OUT), OPTIONAL :: blockEx(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)+1, &
              blkLimitsGC(LOW,JAXIS):blkLimitsGC(HIGH,JAXIS)+1, &
              blkLimitsGC(LOW,KAXIS):blkLimitsGC(HIGH,KAXIS)+1 )
#endif
    end subroutine diff_getEdgeEFields
end interface

interface diff_getFaceFields
#include "Flash.h"

#if NFACE_VARS < 3
   subroutine diff_getFaceFields2d(blockCount, blockList)
         integer, intent(IN) :: blockCount
         integer, dimension(blockCount), intent(IN) :: blockList
   end subroutine diff_getFaceFields2d
#else

   subroutine diff_getFaceFields3d(blockCount, blockList)
         integer, intent(IN) :: blockCount
         integer, dimension(blockCount), intent(IN) :: blockList
   end subroutine diff_getFaceFields3d
#endif

end interface diff_getFaceFields



      end Module diff_interface
