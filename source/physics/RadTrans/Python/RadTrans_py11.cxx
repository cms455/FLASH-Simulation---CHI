#include "RadTrans_py11.hxx"
#include "RadTrans_cppAPI.hxx"
#include "Flash.h"

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <vector>
#include <iostream>

namespace py = pybind11;

void RadTrans_py11(py::module &m)
{
   m.def("mgdEFromT", 
         [](int blockID, py::list &list, double trad)
         {
            double tradActual=0.;
            int axis[3] = {list[0].cast<int>(),list[1].cast<int>(),list[2].cast<int>()};
            rt_mgdEFromT(blockID, axis, trad, &tradActual);
            return tradActual;
         },
         py::arg("blockID").none(false), py::arg("list").none(false), py::arg("trad").none(false),
         R"mydelimiter(
            This routine uses a radiation temperature to set the group
            specific radiation energies for all of the groups owned by this
            process in a given cell and block. It also sets the total specific
            radiation energy.

            This routine was created to make it easy to initialize the group
            energies from a temperature in Simulation_initBlock.

            The final, optional argument is tradActual. This is the radiation
            temperature computed from the specific energy. This is necessary
            to handle the case where the highest radiation energy group
            boundary is too small. In this case part of the black body
            spectrum will be cutoff and ERAD_VAR will not exactly equal
            a*trad**4. Thus, this routine will optionally return the correct
            value of trad which accounts for this possibility. Users can use
            this value to set TRAD_VAR in Simulation_initBlock.

            :param    blockId: The blockId of the cell
            :type blockId: int
            :param    axis: An array storing the i,j,k coordinate of the cell
            :type axis: list(3)
            :param    trad: The radiation temperature (K)
            :type trad: float
            :return: The actual radiation temperature computed from erad
            :rtype: float
         )mydelimiter");
      m.def("mgdUFromT",
            [](double trad) -> std::vector<double>
            {
               std::vector<double> urad(MGDR_NONREP_MAXLOCS);
               rt_mgdUFromT(trad, urad.data());
               return urad;
            },
            py::arg("trad").none(false),
            R"mydelimiter(
               This routine uses a radiation temperature to return the group
               radiation energy densities for all of the groups owned by this
               process. It also gets the total radiation energy density.

               This routine was created to make it easy to initialize the group
               energies from a temperature for a Dirichlet BC in Simulation_init.


               :param trad: The radiation temperature (K)
               :type trad: float
               :return: Array of group radiation energy densities
               :rtype: list(float)
            )mydelimiter");
      m.def("mgdSetBC",
            [](int ig, int *f, int *bcType, double *bcValue)
            {
               rt_mgdSetBC(ig, NULL, NULL, f, bcType, bcValue);
            },
            py::arg("ig").none(false), py::arg("f")=NULL,
            py::arg("bcType")=NULL, py::arg("bcValue")=NULL, 
            R"mydelimiter(
               Set the boundary condition for a specific group. Can be invoked in
               one of two modes:

               1. bctypes/bcvalues present: This allows you to easily set the BC on all
                  of the faces of the domain
               2. f/bctype/bcvalue present: This allows you to easily set the BC on a
                  specific face of the domain

               :param ig: energy group number
               :type ig: int
               :param bctypes: boundary condition type on each boundary
               :type bctypes: int(6)
               :param bcvalues: boundary condition value (for dirichlet) on each boundary
               :type bcvalues: float(6)
               :param f: boundary number
               :type f: int
               :param bctype: type of bondary for face f
               :type bctype: int
               :param bcvalue: dirichlet value for face f
               :type bcvalue: float
            )mydelimiter"
      );
}

PYBIND11_MODULE(RadTrans, m)
{
    m.doc() = R"mydelimiter(
        RadTrans Unit
        -------------

        Bindings to FLASH's RadTrans APIs. 

    )mydelimiter";
    RadTrans_py11(m);
}
