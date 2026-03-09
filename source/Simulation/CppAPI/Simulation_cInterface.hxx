#ifndef SIMULATION_CINTERFACE_H
#define SIMULATION_CINTERFACE_H
#include "Grid_cppAPI.hxx"
#ifdef __cplusplus
extern "C" 
{
#endif


    void sim_init();
    void sim_adjustEvolution();
    void sim_finalize();
    void sim_initBlock(int blockID);

#ifdef __cplusplus
}

#endif
void sim_bcApply(const int &axis, const int &face, Grid::bcRegion &regionData);
#else
#endif
