#ifndef RADTRANS_PYTHON_H
#define RADTRANS_PYTHON_H

#include <pybind11/pybind11.h>

namespace py=pybind11;

void RadTrans_py11(py::module &m);

#else
#endif

