#include "Grid_cppAPI.hxx"

#include "constants.h"

#include <array>
#include <cstdio>

Grid::BlockList::BlockList(int blockType, int *refinementLevel, int *region_bndBox, bool *includePartialBlocks)
{
    gr_getListOfBlocks( blockType,  listOfBlocks.data(), nBlocks, refinementLevel, region_bndBox, includePartialBlocks);
}

Grid::Block Grid::BlockList::operator()(int lb, int gridDataStruct=CENTER)
{
    return Grid::Block(listOfBlocks[lb], gridDataStruct);
}
