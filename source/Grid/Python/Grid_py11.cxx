#include "Grid_py11.hxx"
#include "constants.h"
#include "Flash.h"
#include "Grid_cppAPI.hxx"

#include <pybind11/detail/common.h>
#include <pybind11/numpy.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstddef>
#include <cstdio>
#include <iostream>

namespace py = pybind11;

py::array_t<double, py::array::f_style> block2array(Grid::Block block) {
  double *blockP = block.data();
  auto capsule = py::capsule(blockP, [](void *block) { block = NULL; });
  return py::array_t<double, py::array::f_style>(
             block.nVars * block.hiGC[0] * block.hiGC[1] * block.hiGC[2],
             block.data(), capsule)
      .reshape({block.nVars, block.hiGC[0], block.hiGC[1], block.hiGC[2]});
}
py::array region2array(Grid::bcRegion region) {
  double *regionP = region.data();
  auto capsule = py::capsule(regionP, [](void *region) { region = NULL; });
  int size = 1;
  for (int &e : region.regionSize)
    size = size * e;
  return py::array(size, region.data(), capsule)
      .reshape(
          {region.regionSize[STRUCTSIZE - 1], region.regionSize[THIRD_DIR - 1],
           region.regionSize[SECOND_DIR - 1], region.regionSize[BC_DIR - 1]});
}

void Grid_py11(py::module &m) {
  py::class_<Grid::Block> cB(m, "Block", py::buffer_protocol());
  /* .def(float () [](int var, int i, int j, int k) ) */
  cB.doc() = R"mydelimiter(
        Holds the grid data on a block for a single data structure either ``CENTER`` or ``FACE[XYZ]``.

        Can be cast to a numpy array

        .. code-block::
            
            myBlock = Block(blockID)
            solnVec = np.array(myBlock, copy=False)

        Using ``copy=False`` allows ``solnVec`` to use the same block pointer as `myBlock`. 

        the data may be accessed
        i.e., 

        .. code-block::

            solnVec[var,i,j,k]
    )mydelimiter";
  cB.def(py::init<const int, const int>(), py::arg("blockID") = 1,
         py::arg("dataStruct") = CENTER,
         R"mydelimiter(
                :param blockID: local block id
                :type blockID: int
                :param dataStruct: specifies the data structure (optional)

                   |  - The options are defined in :py:mod:`~flash.constantsH` and they are :
                   |  - CENTER cell centered variables (default)
                   |  - FACEX  face centered variable on faces along IAXIS
                   |  - FACEY  face centered variable on faces along JAXIS
                   |  - FACEZ  face centered variable on faces along IAXIS
                   |  - SCRATCH scratch space that can fit cell and face centered variables
                   |  - SCRATCH_CTR scratch space for cell centered variables
                   |  - SCRATCH_FACEX scratch space facex variables
                   |  - SCRATCH_FACEY scratch space facey variables
                   |  - SCRATCH_FACEZ scratch space facez variables
            )mydelimiter");
  cB.def(
      "__setitem__",
      [](Grid::Block &self, py::args args) {
        py::tuple t = args[0];
        int var = t[0].cast<int>();
        int i = t[1].cast<int>();
        int j = t[2].cast<int>();
        int k = t[3].cast<int>();
        double val = args[1].cast<double>();
        self(var + 1, i, j, k) = val;
      },
      R"mydelimiter(
        Assigns the grid data at ``(var,BC_DIR,SECOND_DIR,THIRD_DIR)``.

        :param *args: (var,i,j,k)
        :param var: 1-indexed grid variable, such as any of ``*_VAR`` from :py:mod:`~flash.FlashH`.
        :type  var: int
        :param i: 0-indexed to IAXIS in the region
        :type  i: int
        :param j: 0-indexed to JAXIS in the region
        :type  j: int
        :param k: 0-indexed to KAXIS in the region
        :type  k: int
    )mydelimiter");

  cB.def(
      "__getitem__",
      [](Grid::Block &self, py::args &args) {
        py::tuple t = args[0];
        int var = t[0].cast<int>();
        int i = t[1].cast<int>();
        int j = t[2].cast<int>();
        int k = t[3].cast<int>();
        return self(var + 1, i, j, k);
      },
      R"mydelimiter(
        Access the grid data at ``(var,BC_DIR,SECOND_DIR,THIRD_DIR)``.

        :param var: 0-indexed grid variable, such as any of ``*_VAR`` from :py:mod:`~flash.FlashH`.
        :type  var: int
        :param i: 0-indexed to IAXIS in the region
        :type  i: int               
        :param j: 0-indexed to JAXIS in the region
        :type  j: int               
        :param k: 0-indexed to KAXIS in the region
        :type  k: int
    )mydelimiter");
  cB.def_readonly(
      "lo", &Grid::Block::lo,
      "array[3] holding the index of the first interior cell of the block");
  cB.def_readonly(
      "loGC", &Grid::Block::loGC,
      "array[3] holding the index of the first guard cell of the block");
  cB.def_readonly("hi", &Grid::Block::hi,
                  "array[3] holding the index of the last interior cell + 1");
  cB.def_readonly("hiGC", &Grid::Block::hiGC,
                  "array[3] holding the index of the last guard cell +1");
  cB.def_readonly("xCoord", &Grid::Block::xCoord,
                  "physical coordinates in ``DIR_X``\n");
  cB.def_readonly("yCoord", &Grid::Block::yCoord,
                  "physical coordinates in ``DIR_Y``\n");
  cB.def_readonly("zCoord", &Grid::Block::zCoord,
                  "physical coordinates in ``DIR_Z``\n");
  cB.def_readonly("delta", &Grid::Block::delta,
                  "array[3] with the cell widths");
  cB.def_readonly("nVars", &Grid::Block::nVars,
                  "number of variables held in this grid data structure");
  cB.def_buffer([](Grid::Block &B) -> py::buffer_info {
    return py::buffer_info(
        B.data(),                                /* Pointer to buffer */
        sizeof(double),                          /* Size of one scalar */
        py::format_descriptor<double>::format(), /* Python struct-style format
                                                    descriptor */
        4,                                       /* Number of dimensions */
        {B.nVars, B.hiGC[0], B.hiGC[1], B.hiGC[2]}, /* Buffer dimensions */
        {
            sizeof(double), /* Strides (in bytes) for each index */
            sizeof(double) * B.nVars,
            sizeof(double) * B.nVars * B.hiGC[0],
            sizeof(double) * B.nVars * B.hiGC[0] * B.hiGC[1],
        });
  });

  py::class_<Grid::BlockList> cBL(m, "BlockList", R"mydelimiter(
        Maintains a list of a single block-type that are owned by the current process. Use :py:meth:`__call__` to return
        a :py:class:`Block`.
    )mydelimiter");
  cBL.def(py::init<const int, int *, int *, bool *>(), py::arg("blockType"),
          py::arg("refinementLevel") = NULL, py::arg("region_bndBox") = NULL,
          py::arg("includePartialBlocks") = NULL);
  cBL.def("__call__", &Grid::BlockList::operator(), py::arg("lb"),
          py::arg("gridDataStruct") = CENTER,
          R"mydelimiter(
                Returns a Block data structure for the ``lb``-th block on the list
                
                :param lb: index on the list of blocks to retrieve a :py:class:`Block`
                :type lb: int
                :param gridDataStruct: request this data structure from :py:class:`Block`.
                :return: :py:class:`Block` data for the requested block
                :rtype: :py:class:`Block`

                   |  - The options are defined in :py:mod:`~flash.constantsH` and they are :
                   |  - CENTER cell centered variables (default)
                   |  - FACEX  face centered variable on faces along IAXIS
                   |  - FACEY  face centered variable on faces along JAXIS
                   |  - FACEZ  face centered variable on faces along IAXIS
                   |  - SCRATCH scratch space that can fit cell and face centered variables
                   |  - SCRATCH_CTR scratch space for cell centered variables
                   |  - SCRATCH_FACEX scratch space facex variables
                   |  - SCRATCH_FACEY scratch space facey variables
                   |  - SCRATCH_FACEZ scratch space facez variables
                :type gridDataStruct: int
        )mydelimiter");
  cBL.def_readonly("nBlocks", &Grid::BlockList::nBlocks, R"mydelimiter(
        Total number of blocks held in the list
    )mydelimiter");

  // bcRegion
  py::class_<Grid::bcRegion> cBC(m, "bcRegion", py::buffer_protocol(),
                                 R"mydelimiter(
        A region of data corresponding to the physical domain boundary normal to the :py:data:`axis`-direction. Data can be either
        ``FACE[XYZ]`` or ``CENTER``. ``BC_DIR``, ``SECOND_DIR`` and ``THIRD_DIR`` will always be a cyclic permutation of the FLASH
        ``[IJK]AXIS``s, and correspondingly the coordinates :py:data:`coord1`, :py:data:`coord2` and :py:data:`coord3`

        the :py:class:`bcRegion` may be cast to a numpy array

        .. code-block:: python

            regionData = numpy.arary(region, copy=False)

        Data is accessed

        .. code-block:: python
      
            regionData[i1,i2,i3,var]

    )mydelimiter");
  cBC.def(py::init<const int, const int, const int, const int, double *, int *,
                   const int, const int, const int, const int *>());
  cBC.def(
      "__setitem__",
      [](Grid::bcRegion &self, py::args args) {
        py::tuple t = args[0];
        int var = t[0].cast<int>();
        int i = t[1].cast<int>();
        int j = t[2].cast<int>();
        int k = t[3].cast<int>();
        double val = args[1].cast<double>();
        self(var + 1, i, j, k) = val;
      },
      R"mydelimiter(
        Assigns the grid data at ``(var,BC_DIR,SECOND_DIR,THIRD_DIR)``.

        :param var: 1-indexed grid variable, such as any of ``*_VAR`` from :py:mod:`~flash.FlashH`.
        :type  var: int
        :param i: 0-indexed to BC_DIR in the region
        :type  i: int
        :param j: 0-indexed to BC_DIR in the region
        :type  j: int
        :param k: 0-indexed to BC_DIR in the region
        :type  k: int
    )mydelimiter");

  cBC.def(
      "__getitem__",
      [](Grid::bcRegion &self, py::args &args) {
        py::tuple t = args[0];
        int var = t[0].cast<int>();
        int i = t[1].cast<int>();
        int j = t[2].cast<int>();
        int k = t[3].cast<int>();
        return self(var + 1, i, j, k);
      },
      R"mydelimiter(
        Access the grid data at ``(var,BC_DIR,SECOND_DIR,THIRD_DIR)``.

        :param *args: (var, i, j, k)
        :param var: 1-indexed grid variable, such as any of ``*_VAR`` from :py:mod:`~flash.FlashH`.
        :type  var: int
        :param i: 0-indexed to BC_DIR in the region
        :type  i: int
        :param j: 0-indexed to SECOND_DIR in the region
        :type  j: int
        :param k: 0-indexed to THIRD_DIR in the region
        :type  k: int
    )mydelimiter");
  cBC.def_readonly("coord1", &Grid::bcRegion::coord1,
                   "physical coordinates in the ``BC_DIR``");
  cBC.def_readonly("coord2", &Grid::bcRegion::coord2,
                   "physical coordinates in the ``SECOND_DIR``");
  cBC.def_readonly("coord3", &Grid::bcRegion::coord3,
                   "physical coordinates in the ``THIRD_DIR``");
  cBC.def_readonly("regionSize", &Grid::bcRegion::regionSize,
                   "shape of the region, corresponds to ``regionData.shape``");
  cBC.def_readonly("delta", &Grid::bcRegion::delta,
                   "cell widths in the permuted directions");
  cBC.def_readonly("nVars", &Grid::bcRegion::nVars,
                   "Number of variables in the region data");
  cBC.def_readonly("nGuard", &Grid::bcRegion::nGuard,
                   "number of guard cells. ``regionSize[BC_DIR]=2*nGuard``");
  cBC.def_readonly("dataStruct", &Grid::bcRegion::dataStruct,
                   "grid data struct contained in this object");
    cBC.def_buffer([](Grid::bcRegion &B) -> py::buffer_info
    {
    return py::buffer_info(
          B.data(),
          sizeof(double),
          py::format_descriptor<double>::format(), 
          4,
          {B.regionSize[BC_DIR-1], B.regionSize[SECOND_DIR-1],B.regionSize[THIRD_DIR-1], B.nVars},
          { sizeof(double),
            sizeof(double)*B.regionSize[BC_DIR-1],
            sizeof(double)*B.regionSize[BC_DIR-1]*B.regionSize[SECOND_DIR-1],
            sizeof(double)*B.regionSize[BC_DIR-1]*B.regionSize[SECOND_DIR-1]*B.regionSize[THIRD_DIR-1]
          });
   });
}

PYBIND11_MODULE(Grid, m)
{
    m.doc() = R"mydelimiter(
        Grid Unit
        ---------

        Bindings to FLASH's Grid APIs. Many of the methods are wrapped into this module's classes, with member variables 
        that are initialized on constuction with the Grid data.

    )mydelimiter";
    Grid_py11(m);
}
