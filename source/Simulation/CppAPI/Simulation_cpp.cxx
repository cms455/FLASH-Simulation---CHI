#include "Simulation_cInterface.hxx"

void sim_init(){};
void sim_adjustEvolution(){};
void sim_finalize(){};
void sim_initBlock(int blockID){};
void sim_bcApply(const int &axis, const int &face, Grid::bcRegion &regionData){};
