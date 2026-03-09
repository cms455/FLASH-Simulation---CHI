#include "Simulation_cInterface.hxx"
#include "Grid_cppAPI.hxx"

#include "constants.h"

#include <pybind11/embed.h>

#include <cstdio>

namespace py = pybind11;


namespace
{
    py::module_ pySim;
    py::object  mySim;
}

void sim_init()
{
    pySim = py::module_::import("pySimulation");
    mySim = pySim.attr("Simulation")();
    mySim.attr("init")();
}

void sim_finalize()
{
    mySim.attr("finalize")();
    // need to release python objects before closing the interpreter
    py::handle out = mySim.release();
    py::handle out2 = pySim.release();
}

void sim_initBlock(int blockID)
{
    mySim.attr("initBlock")(blockID);
}

void sim_adjustEvolution()
{
    mySim.attr("adjustEvolution")();
}

void sim_bcApply(const int &axis, const int &face, Grid::bcRegion &regionData)
{
    switch (axis)
    {
        case (IAXIS) :
            switch (face) 
            {
                case (LOW) :
                    mySim.attr("bcILO")(regionData);
                    break;
                case (HIGH) :
                    mySim.attr("bcIHI")(regionData);
                    break;
            }
            break;
        case (JAXIS):
            switch (face) 
            {
                case (LOW) :
                    mySim.attr("bcJLO")(regionData);
                    break;
                case (HIGH) :
                    mySim.attr("bcJHI")(regionData);
                    break;
            }
            break;
        case (KAXIS) :
            switch (face)
            {
                case (LOW) :
                    mySim.attr("bcKLO")(regionData);
                    break;
                case (HIGH) :
                    mySim.attr("bcKHI")(regionData);
                    break;
            }
            break;
        default:
            break;
    }
}
