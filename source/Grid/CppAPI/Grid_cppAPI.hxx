#ifndef GRID_CPPAPI_H
#define GRID_CPPAPI_H

#include "constants.h"

#include <array>
#include <vector>
#include <cstddef>

extern "C"
{
    void gr_getBlkPtr(int blockID, double *dataPtr[], int gridDataStruct);
    void gr_getBlkIndexLimits(int blockID, int *blkLimits, int *blkLimitsGC, int gridDataStruct);
    void gr_getCellCoords(int axis, int blockID, int edge, bool guardcell, double *coordinates, int size);
    void gr_getDeltas(int blockID, double *del);
    void gr_getListOfBlocks(int blockType, int *listOfBlocks, int &count, int *refinementLevel=NULL,
                                                                          int *region_bndBox=NULL,
                                                                          bool *includePartialBlocks=NULL);
}

namespace Grid
{
    class Block
    {
        public:
            Block(int blockID, int dataStruct);
            ~Block();
            void init(int blockID);

            double& operator() (int var, int i, int j, int k);
            double get_item(int var, int i, int j, int k);
            double* data();

            std::vector<double> xCoord, yCoord, zCoord;
            std::array<int,MDIM> lo, hi, loGC, hiGC;
            std::array<double,MDIM> delta;
            int nVars;
        private:
            std::vector<int> blkLimits, blkLimitsGC;
            double *dataPtr;
            int istride, jstride, kstride, sizeX, sizeY, sizeZ;
    };

    class BlockList
    {
        public:
            BlockList(int blockType, int *refinementLevel=NULL, int *region_bndBox=NULL, bool *includePartialBlocks=NULL);
            Block operator() (int lb, int gridDataStruct);

            int nBlocks;
        private:
            std::array<int,MAXBLOCKS> listOfBlocks;
    };

    class bcRegion
    {
        public:
            bcRegion(const int bcType, const int gridDataStruct, const int guard, const int axis,
                         double *regionData,const int *sizeRegion, const int blockHandle,
                         const int secondDir, const int thirdDir, const int *endPoints);
            double &operator() (const int var, const int i, const int j, const int k);
            double *data();

            std::vector<double> coord1, coord2, coord3;
            std::array<int,REGION_DIM> regionSize;
            std::array<double,MDIM> delta;
            const int nGuard, dataStruct;
            int nVars;
        private:
            double *dataPtr;
    };

}

#else
#endif
