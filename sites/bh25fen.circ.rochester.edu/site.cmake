## Author: A. Reyes 08 2023
## To use the python bindings I made an anaconda environment and installed pybind11 & numpy
### module load anaconda3
### conda activate flash
### module load cmake
### module load flash/b1


# look for packages
set(PYBIND11_DIR "")
set(MPI_DIR "")
set(HDF5_DIR "")
set(HYPRE_DIR "")

# can specify other hdf5 components such as Fortran, CXX, etc
set(HDF5_COMPONENTS C)

# specify compilers
set(CMAKE_Fortran_COMPILER mpiifort)
set(CMAKE_C_COMPILER mpiicc)
set(CMAKE_CXX_COMPILER mpiicpc)

#compiler flags
set(FFLAGS "-r8 -i4 -O3 -real_size 64 -diag-disable 10120")
set(CFLAGS "-D_LARGEFILE64_SOURCE -D_FORTIFY_SOURCE=2 -diag-disable 10120")
set(CXXFLAGS "")

