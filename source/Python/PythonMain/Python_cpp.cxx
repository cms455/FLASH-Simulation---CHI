#include "Python_cInterface.hxx"
#include "RuntimeParameters_py11.hxx"
#include "RuntimeParameters_cppAPI.hxx"
#include "RuntimeParameters_data.hxx"

#include <pybind11/embed.h>

#include <exception>
#include <iostream>


class noParms: public std::exception
{
  virtual const char* what() const throw()
  {
    return "No flash.par found and no python parmfile with parms method";
  }
};

class BadPar: public std::exception
{
  virtual const char* what() const throw()
  {
    return "Bad Line in flashPar.py";
  }
};

namespace py = pybind11;

namespace
{
   bool interpreterInitialized = false;
}

void py_init()
{
    py::initialize_interpreter();
    interpreterInitialized = true;
    // read runtime parameters from python 
}

void py_finalize()
{
   if (interpreterInitialized)
   {
      py::finalize_interpreter();
   }
}
