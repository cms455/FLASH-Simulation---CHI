#include "Driver_cppAPI.hxx"
#include "Driver_data.hxx"

#include <pybind11/pybind11.h>

namespace py=pybind11;

void Driver_py11(py::module &m)
{
    m.doc() = R"mydelimiter(
        Driver
        ------

        Binds data and methods from FLASH's Driver unit
    )mydelimiter";
    m.def("simTime", &dr_simTime, R"mydelimiter(
        returns the current simulation time
    )mydelimiter");
}

PYBIND11_MODULE(Driver, m)
{
    Driver_py11(m);
}
