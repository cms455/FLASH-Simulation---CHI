# set(CMAKE_MODULE_PATH /Users/adamreyes/Documents/research/repos/FLASH/tools/cmake)
# look for packages
set(HYPRE_DIR "/usr/local/flash-deps/hypre")
set(PYBIND11_DIR "/usr/local/lib/python3.10/dist-packages")

# can specify other hdf5 components such as Fortran, CXX, etc
set(HDF5_COMPONENTS C)

# specify compilers
set(CMAKE_Fortran_COMPILER mpif90)
set(CMAKE_C_COMPILER mpicc)
set(CMAKE_CXX_COMPILER mpicxx)

#compiler flags
set(FFLAGS "-ffree-line-length-0 -fdefault-real-8 -fdefault-double-8 -fallow-argument-mismatch")
set(CFLAGS "")
set(CXXFLAGS "")

#library specific flags
