Module Grid_cInterface
    implicit none

    interface
        subroutine gr_bcApplyToRegionSpecialized(bcType, gridDataStruct, guard, axis, face, &
                                                regionData, regionSize, applied, blockHandle, &
                                                secondDir, thirdDir, endPoints, blkLimitsGC) bind(C,name="gr_bcApplyToRegionSpecialized")
#include "constants.h"
                use iso_c_binding
                implicit none
                integer(c_int), intent(IN) :: bcType,axis,face,guard,gridDataStruct
                integer(c_int),dimension(REGION_DIM),intent(IN) :: regionSize
                real(c_double),dimension(*),intent(INOUT)::regionData
                logical(c_bool), intent(OUT) :: applied
                integer(c_int),intent(IN) :: blockHandle
                integer(c_int),intent(IN) :: secondDir,thirdDir
                integer(c_int),intent(IN),dimension(LOW:HIGH,MDIM) :: endPoints, blkLimitsGC
        end subroutine gr_bcApplyToRegionSpecialized
    end interface
end Module Grid_cInterface
