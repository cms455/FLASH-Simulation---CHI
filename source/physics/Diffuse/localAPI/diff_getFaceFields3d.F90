!!****if* /Users/adamreyes/Documents/research/repos/FLASH/harm/source/physics/Diffuse/localAPI/diff_getFaceFields3d
!!
!! NAME
!!
!! 
!!
!! SYNOPSIS
!!
!! call diff_getFaceFields2d(integer(IN)  :: blockCount(BLOCKCOUNT),
!!                           integer(IN)  :: blockList(BLOCKCOUNT),
!!                           integer(IN)  :: blockCount)
!!
!! DESCRIPTION
!!
!!   reconstructs the divergence-free face magnetic fields from the divergence-free cell-centered fields
!!
!! ARGUMENTS
!!
!!   blockList : list of blocks where fields must be calculated
!!   blockCount : number of blocks in the list
!!
!! NOTES
!!   
!!***
subroutine diff_getFaceFields3d(blockCount, blockList)
      implicit none
      integer, intent(IN) :: blockCount
      integer, dimension(blockCount), intent(IN) :: blockList


      return
end subroutine diff_getFaceFields3d
