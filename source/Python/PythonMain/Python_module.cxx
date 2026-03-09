//****if* source/Python/PythonMain/Python_module
//
// NAME
//
//  Python_module
//
//
// SYNOPSIS
//
//  Python_module
//                       
//
// DESCRIPTION
//
//  Here we put together all the methods exposed to python through pybind11 from all the other units
// 
// ARGUMENTS
//
//
// PARAMETERS
//
//
//***
//
#include "Driver_py11.hxx"
#include "Grid_py11.hxx"
#include "RuntimeParameters_py11.hxx"

#include <pybind11/pybind11.h>

namespace py=pybind11;

PYBIND11_MODULE(pyFlash4, m)
{
    auto Driver = m.def_submodule("Driver", "Driver unit");
    auto Grid = m.def_submodule("Grid", "Grid unit");
    auto rp = m.def_submodule("RP", "RuntimeParameters unit");
    Driver_py11(Driver);
    Grid_py11(Grid);
    RuntimeParameters_py11(rp);
}
