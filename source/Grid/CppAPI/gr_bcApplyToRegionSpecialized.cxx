#include "Grid_cInterface.hxx"
#include "Grid_cppAPI.hxx"

#include "Simulation_cInterface.hxx"

#include <iostream>

/* void sim_bcApply(const int &face, Grid::bcRegion &regionData); */
/* { */
/*     std::cout << "wtf\n"; */
/* } */

void gr_bcApplyToRegionSpecialized(const int &bcType, const int &gridDataStruct, const int &guard, const int &axis, const int &face,
                                       double *regionData, const int *regionSize, bool &applied, const int &blockHandle,
                                       const int &secondDir, const int &thirdDir, const int *endPoints, const int *blkLimits)
{
    applied = false;
    if (bcType != USER_DEFINED) return;

    applied = true;
    Grid::bcRegion region(bcType, gridDataStruct, guard, axis, regionData, regionSize, blockHandle,
                          secondDir, thirdDir, endPoints);

    sim_bcApply(axis,face, region);

}

