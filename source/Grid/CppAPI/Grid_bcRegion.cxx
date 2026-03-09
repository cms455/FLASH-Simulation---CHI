#include "Grid_cppAPI.hxx"

#include "Flash.h"
#include "constants.h"

#include <algorithm>

#include <cstdio>

Grid::bcRegion::bcRegion(const int bcType, const int gridDataStruct, const int guard, const int axis,
                         double *regionData, const int *sizeRegion, const int blockHandle,
                         const int secondDir, const int thirdDir, const int *endPoints)
                        : nGuard(guard), dataStruct(gridDataStruct)
{
    std::copy(&sizeRegion[0], &sizeRegion[4], regionSize.begin());

    std::array<int, 2*MDIM> blkLimits, blkLimitsGC;
    gr_getBlkIndexLimits(blockHandle, blkLimits.data(), blkLimitsGC.data(), gridDataStruct);

    std::array<double,MDIM> deltaXYZ;
    gr_getDeltas(blockHandle, deltaXYZ.data());
    delta[0] = deltaXYZ[axis     -1];
    delta[1] = deltaXYZ[secondDir-1];
    delta[2] = deltaXYZ[thirdDir -1];

    const int size1 = blkLimitsGC[1+(axis     -1)*(MDIM-1)];
    const int size2 = blkLimitsGC[1+(secondDir-1)*(MDIM-1)];
    const int size3 = blkLimitsGC[1+(thirdDir -1)*(MDIM-1)];

    std::array<int, 3> xStrct = {{CENTER, CENTER, CENTER}};
    switch (gridDataStruct)
    {
        case (FACEX, FACEY, FACEZ):
            xStrct[axis] = FACES;
            nVars = NFACE_VARS;
            break;
        default :
            nVars = NUNK_VARS;
            break;
    }

    std::vector<double> x1(size1);
    std::vector<double> x2(size2);
    std::vector<double> x3(size3);

    gr_getCellCoords(axis     , blockHandle, xStrct[axis     -1], true, x1.data(), size1);
    gr_getCellCoords(secondDir, blockHandle, xStrct[secondDir-1], true, x2.data(), size2);
    gr_getCellCoords(thirdDir , blockHandle, xStrct[thirdDir -1], true, x3.data(), size3);

    coord1.resize(regionSize[BC_DIR-1    ]);
    coord2.resize(regionSize[SECOND_DIR-1]);
    coord3.resize(regionSize[THIRD_DIR-1 ]);

    int start1 = endPoints[0 + 2*(axis     -1)]-1;
    int start2 = endPoints[0 + 2*(secondDir-1)]-1;
    int start3 = endPoints[0 + 2*(thirdDir -1)]-1;
    int end1   = endPoints[1 + 2*(axis     -1)]-1;
    int end2   = endPoints[1 + 2*(secondDir-1)]-1;
    int end3   = endPoints[1 + 2*(thirdDir -1)]-1;
    
    for (int i = 0; i<coord1.size(); ++i) coord1[i] = x1[i+start1];
    for (int i = 0; i<coord2.size(); ++i) coord2[i] = x2[i+start2];
    for (int i = 0; i<coord3.size(); ++i) coord3[i] = x3[i+start3];

    dataPtr = regionData;
}

double* Grid::bcRegion::data()
{
    return dataPtr;
}

double& Grid::bcRegion::operator() (const int var, const int i, const int j, const int k)
{
    return dataPtr[k + regionSize[THIRD_DIR-1]*(j + regionSize[SECOND_DIR-1]*(i + regionSize[BC_DIR-1]*(var-1)  ))];
}
