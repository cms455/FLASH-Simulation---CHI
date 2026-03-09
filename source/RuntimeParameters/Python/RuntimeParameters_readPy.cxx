#include "RuntimeParameters_cppAPI.hxx"

#include "Python_cInterface.hxx"
#include "RuntimeParameters_py11.hxx"
#include "RuntimeParameters_cppAPI.hxx"
#include "RuntimeParameters_data.hxx"
#include "constants.h"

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

void RuntimeParameters_readPy()
{
   try
   {
      py::module_ parm = py::module_::import("flash.parm");
      try
      {
         py::object setParms = parm.attr("setParms");
         try
         {
            setParms();
         }
         catch (py::error_already_set &e)
         {
            if (e.matches(PyExc_AttributeError))
            {
               py::print("[py_init] No parms function");
               if (!rp_readPar()) {throw noParms();}
            } else
            {
               std::cout << e.what() << "\n";
               throw BadPar();
            }
         }
      } catch (py::error_already_set &e)
      {
         if (e.matches(PyExc_AttributeError))
         {
            py::print("[py_init] No parms function");
            if (!rp_readPar()) {throw noParms();}
         } else
         {
            throw;
         }
      }
   } catch (py::error_already_set &e)
   {
      if (e.matches(PyExc_ModuleNotFoundError))
      {
         py::print("No python parm found");
         std:: cout << e.what() << "\n";
      } else
      {
         throw;
      }
   }
};
