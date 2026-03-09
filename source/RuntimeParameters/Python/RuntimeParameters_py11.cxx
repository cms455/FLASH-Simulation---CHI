#include "constants.h"
#include "RuntimeParameters_py11.hxx"
#include "RuntimeParameters_cppAPI.hxx"

#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>

#include <string>

RP::RP(const char *name)
{
    mName = name;
}

double rpReal::getVal()
{
    rp_get(mName.c_str(), mVal);
    return mVal;
}

void rpReal::setVal(double val)
{
    rp_setReal(mName.c_str(), val);
}

int rpInt::getVal()
{
    rp_get(mName.c_str(), mVal);
    return mVal;
}

void rpInt::setVal(int val)
{
    rp_setInt(mName.c_str(), val);
}

bool rpLog::getVal()
{
    rp_get(mName.c_str(), mVal);
    return mVal;
}

void rpLog::setVal(int val)
{
    rp_setLog(mName.c_str(), val);
}

std::string rpStr::getVal()
{
    rp_get(mName.c_str(), mVal);
    return mVal;
}

void rpStr::setVal(const char *val)
{
    rp_setStr(mName.c_str(), val);
}

py::tuple getOpt(const char * optString, int hasValue)
{
   int exists;
   char *Val = (char*)malloc(MAX_STRING_LENGTH*sizeof(char));
   rpc_getOpt(optString, hasValue, exists, &Val);
   std::string optValue;
   if (exists == 1)
   {
      optValue = Val;
   } else
   {
      optValue = "none";
   }
   free(Val);
   return py::make_tuple(optValue, exists);

}

namespace py=pybind11;

void RuntimeParameters_py11(py::module &m) {
    m.doc() = R"mydelimiter(
        Runtime Parameters
        ------------------

        Provides bindings to the Runtime Parameters list maintained by FLASH for getting and setting RPs.

        The main utility of this unit is to provide the :py:class:`rp[Int|Real|Log|Str] <flash.pyFlash4.RP.rpInt>`. All the
        availabe runtime parameters will be declared in the :py:mod:`~flash.parm` module and provide a more convenient interface
        for setting/getting values.
       )mydelimiter";
       // python requires we instantiate explicitly each of the template types we want to make available
    m.def("rp_get", &RuntimeParameters_get<double>, py::arg("name")="", py::arg("dummy"), "Returns a real runtime parameter");
    m.def("rp_get", &RuntimeParameters_get<int>, py::arg("name")="", py::arg("dummy"), "Returns an integer runtime parameter");
    m.def("rp_getOpt", &getOpt, 
          R"mydelimiter(
          returns the command line argument optString along with integer to represent if arugment exists in the command invocation
          )mydelimiter");
    m.def("sync", &rp_sync,
          R"mydelimiter(
          synchronize runtime parameters across all mpi ranks
          )mydelimiter");

    m.def("add", [](const char *name, double &value)
          {rp_addReal(name, value);}, R"mydelimiter(
                                      Registers a new real runtime parameter with name and default value
                                      )mydelimiter");
    m.def("add", [](const char *name, int &value)
          {rp_addInt(name, value);}, R"mydelimiter(
                                      Registers a new Int runtime parameter with name and default value
                                      )mydelimiter");
    m.def("add", [](const char *name, bool &value)
          {rp_addLog(name, value);}, R"mydelimiter(
                                      Registers a new logical runtime parameter with name and default value
                                      )mydelimiter");
    /* m.def("add", [](const char *name, char *value[]) */
    /*       {rp_addStr(name, value);}, R"mydelimiter( */
    /*                                   Registers a new str runtime parameter with name and default value */
    /*                                   )mydelimiter"); */

    py::class_<rpReal> cRPr(m,"rpReal");
    cRPr.doc() = "wraps methods for real runtime parameters";
    cRPr.def(py::init<const char*>());
    cRPr.def("setVal", &rpReal::setVal);
    cRPr.def("getVal", &rpReal::getVal);
    cRPr.def("__call__", [](rpReal &self, double val)
    {
        self.setVal(val);
    });

    py::class_<rpInt> cRPi(m,"rpInt");
    cRPi.doc() = "wraps methods for integer runtime parameters";
    cRPi.def(py::init<const char*>());
    cRPi.def("setVal", &rpInt::setVal);
    cRPi.def("getVal", &rpInt::getVal);
    cRPi.def("__call__", [](rpInt &self, int val)
    {
        self.setVal(val);
    });

    py::class_<rpLog> cRPl(m,"rpLog");
    cRPl.doc() = "wraps methods for logical runtime parameters";
    cRPl.def(py::init<const char*>());
    cRPl.def("getVal", &rpLog::getVal);
    cRPl.def("setVal", &rpLog::setVal);
    cRPl.def("__call__", [](rpLog &self, bool val)
    {
        self.setVal(val);
    });

    py::class_<rpStr> cRPs(m,"rpStr");
    cRPs.doc() = "wraps methods for string runtime parameters";
    cRPs.def(py::init<const char*>());
    cRPs.def("setVal", &rpStr::setVal);
    cRPs.def("getVal", &rpStr::getVal);
    cRPs.def("__call__", [](rpStr &self, const char* val)
    {
        self.setVal(val);
    });
}
PYBIND11_MODULE(RP, m)
{
    RuntimeParameters_py11(m);
}
