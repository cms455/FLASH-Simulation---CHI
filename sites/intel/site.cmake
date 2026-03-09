# set(CMAKE_MODULE_PATH /Users/adamreyes/Documents/research/repos/FLASH/tools/cmake)
# look for packages
set(HYPRE_DIR "/usr/local/flash-deps/hypre")
set(PYBIND11_DIR "/usr/local/lib/python3.10/dist-packages")

# can specify other hdf5 components such as Fortran, CXX, etc
set(HDF5_COMPONENTS C)

# specify compilers
set(CMAKE_Fortran_COMPILER mpiifort)
set(CMAKE_C_COMPILER mpiicc)
set(CMAKE_CXX_COMPILER mpiicpc)

#compiler flags
set(FFLAGS "-r8 -i4 -real-size 64 -diag-disable 10120")

#library specific flags
