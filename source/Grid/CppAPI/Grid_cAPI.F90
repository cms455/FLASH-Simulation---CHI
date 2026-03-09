subroutine gr_getBlkPtr(blockID, dataPtr, gridDataStruct) bind(C, name="gr_getBlkPtr")
        use Grid_interface, ONLY: Grid_getBlkPtr, Grid_releaseBlkPtr
        use, intrinsic :: iso_c_binding
        implicit none
#include "Flash.h"

        integer(c_int), value, intent(IN) :: blockID, gridDataStruct
        type(c_ptr), intent(INOUT) :: dataPtr
        real, dimension(:,:,:,:), pointer :: dataPtr_f

        call Grid_getBlkPtr(blockID, dataPtr_f, gridDataStruct)
        dataPtr = c_loc(dataPtr_f)
        call Grid_releaseBlkPtr(blockID, dataPtr_f, gridDataStruct)
end subroutine gr_getBlkPtr

subroutine gr_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC, gridDataStruct) bind(C, name="gr_getBlkIndexLimits")
        use Grid_interface, ONLY: Grid_getBlkIndexLimits
        use, intrinsic :: iso_c_binding
        implicit none
#include "constants.h"

        integer(c_int), value, intent(IN) :: blockID, gridDataStruct
        integer(c_int), dimension(2,MDIM)            :: blkLimits, blkLimitsGC

        integer, dimension(2,MDIM) :: blkLimits_f, blkLimitsGC_f

        call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC, gridDataStruct)

end subroutine gr_getBLkIndexLimits

subroutine gr_getCellCoords(axis, blockID, edge, guardcell, coordinates, size) bind(C, name="gr_getCellCoords")
        use Grid_interface, ONLY: Grid_getCellCoords
        use, intrinsic :: iso_c_binding
        implicit none
        integer(c_int), value, intent(IN) :: axis, blockID, edge, size
        logical(c_bool), value, intent(IN) :: guardcell
        real(c_double), dimension(size)   :: coordinates


        call Grid_getCellCoords(axis, blockID, edge, logical(guardcell), coordinates, size)
end subroutine gr_getCellCoords

subroutine gr_getDeltas(blockID, del) bind(C, name="gr_getDeltas")
        use Grid_interface, ONLY: Grid_getDeltas
        use iso_c_binding
        implicit none
#include "Flash.h"
        integer(c_int), value, intent(IN) :: blockID
        real(c_double), dimension(MDIM) :: del

        call Grid_getDeltas(blockID, del)
end subroutine gr_getDeltas

subroutine gr_getListOfBlocks(blockType, listofBLocks, count, refinementLevel, region_bndBox, includePartialBlocks) &
                             bind(C,name="gr_getListOfBlocks")
    use Grid_interface, ONLY: Grid_getListOfBlocks
    use iso_c_binding
    implicit none
#include "constants.h"
#include "Flash.h"
    integer(c_int), value, intent(IN) :: blockType
    integer(c_int), dimension(MAXBLOCKS) :: listofBlocks
    integer(c_int) :: count
    real(c_double), dimension(LOW:HIGH,MDIM), intent(IN), optional :: region_bndBox
    integer(c_int), intent(in), optional :: refinementLevel
    logical(c_bool), intent(in), optional :: includePartialBlocks
    logical :: includeP
    includeP = .false.
    if (present(includePartialBlocks)) includeP = logical(includePartialBlocks)

    call Grid_getListOfBlocks(blockType, listofBLocks, count, refinementLevel, region_bndBox, includeP)

end subroutine gr_getListOfBlocks

