#ifndef GRID_PYTHON_H
#define GRID_PYTHON_H
#include <pybind11/pybind11.h>

namespace py=pybind11;

void Grid_py11(py::module &m);
#else
#endif
