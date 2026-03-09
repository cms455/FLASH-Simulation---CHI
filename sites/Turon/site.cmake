# set(CMAKE_MODULE_PATH "${CMAKE_MODULE_PATH} /usr/local/flash-deps/openmpi")
# look for packages
# set(Python_ROOT_DIR "/opt/homebrew/Frameworks/Python.framework/Versions/3.11")
# set(PYTHON_EXECUTABLE "/opt/homebrew/bin/python")
find_package(Python COMPONENTS Interpreter Development REQUIRED)
set(PYBIND11_DIR "/opt/homebrew/Caskroom/miniconda/base/pkgs/pybind11-2.10.4-py311h48ca7d4_0/lib/python3.11/site-packages/pybind11")
set(MPI_DIR "/usr/local/flash-deps/openmpi")
set(HDF5_DIR "/usr/local/flash-deps/hdf5")
set(HYPRE_DIR "/usr/local/flash-deps/hypre")
set(BLA_VENDOR "OpenBLAS")

# can specify other hdf5 components such as Fortran, CXX, etc
set(HDF5_COMPONENTS C)

# specify compilers
set(CMAKE_Fortran_COMPILER  ${MPI_DIR}/bin/mpif90)
set(CMAKE_C_COMPILER  ${MPI_DIR}/bin/mpicc)
set(CMAKE_CXX_COMPILER ${MPI_DIR}/bin/mpicxx)

#compiler flags
set(FFLAGS "-ffree-line-length-0 -fdefault-real-8 -fdefault-double-8 -fallow-argument-mismatch")
# set(CFLAGS "")
# set(CXXFLAGS "")
# we're going to be using c++ compiler as the linker, need to link against gfortran
# link_libraries('gfortran')

#library specific flags
