#include "Grid_cppAPI.hxx"

#include "constants.h"
#include "Flash.h"

#include <cstdio>

Grid::Block::Block(int blockID, int dataStruct=CENTER)
{
    blkLimits.resize(2*MDIM);
    blkLimitsGC.resize(2*MDIM);
    gr_getBlkIndexLimits(blockID, blkLimits.data(), blkLimitsGC.data(), dataStruct) ;
    gr_getBlkPtr(blockID, &dataPtr, dataStruct);
    gr_getDeltas(blockID, delta.data());

    if (dataStruct == CENTER)
    {
        istride = NUNK_VARS;
        nVars = NUNK_VARS;
    }else
    {
        istride = NFACE_VARS; 
        nVars = NFACE_VARS;
    }
    jstride = istride*blkLimitsGC[1 + 0.*(MDIM-1)];
    kstride = jstride*blkLimitsGC[1 + 1*(MDIM-1)];

    sizeX = blkLimitsGC[1           ];
    sizeY = blkLimitsGC[1+  (MDIM-1)];
    sizeZ = blkLimitsGC[1+2*(MDIM-1)];

    xCoord.resize(sizeX);
    yCoord.resize(sizeY);
    zCoord.resize(sizeZ);
    int xStrct = CENTER;
    int yStrct = CENTER;
    int zStrct = CENTER;
    switch (dataStruct)
    {
        case (FACEX):
            xStrct = FACES;
            break;
        case (FACEY):
            yStrct = FACES;
            break;
        case (FACEZ):
            zStrct = FACES;
        default :
            break;
    }

    gr_getCellCoords(IAXIS, blockID, xStrct, true, xCoord.data(), sizeX);
    gr_getCellCoords(JAXIS, blockID, yStrct, true, yCoord.data(), sizeY);
    gr_getCellCoords(KAXIS, blockID, zStrct, true, zCoord.data(), sizeZ);

    lo = {blkLimits[0]-1, blkLimits[0+(MDIM-1)]-1, blkLimits[0+2*(MDIM-1)]-1};
    hi = {blkLimits[1], blkLimits[1+(MDIM-1)], blkLimits[1+2*(MDIM-1)]};
    loGC = {blkLimitsGC[0]-1, blkLimitsGC[0+(MDIM-1)]-1, blkLimitsGC[0+2*(MDIM-1)]-1};
    hiGC = {blkLimitsGC[1], blkLimitsGC[1+(MDIM-1)], blkLimitsGC[1+2*(MDIM-1)]};
}

Grid::Block::~Block()
{
    dataPtr = 0;
}

double& Grid::Block::operator() (int var, int i, int j, int k)
{
    return dataPtr[var-1 + i*istride + j*jstride + k*kstride];
}

double Grid::Block::get_item(int var, int i, int j, int k)
{
    return dataPtr[var-1+i*istride+j*jstride+k*kstride];
}

double* Grid::Block::data()
{
    return dataPtr;
}
