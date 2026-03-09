# look for packages in these directories
# set(Python_ROOT_DIR "/opt/homebrew/Frameworks/Python.framework/Versions/3.11")
# set(PYTHON_EXECUTABLE "/opt/homebrew/bin/python")
# find_package(Python COMPONENTS Interpreter Development REQUIRED)
# set(PYBIND11_DIR "/opt/homebrew/Caskroom/miniconda/base/pkgs/pybind11-2.10.4-py311h48ca7d4_0/lib/python3.11/site-packages/pybind11")
set(HYPRE_DIR "/global/common/software/m3744/hypre/2.30.0")
set(KOKKOS_DIR "/global/common/software/m3744/kokkos/cray-mpich/4.2.0")
# set(HDF5_DIR "/global/common/software/m3744/hdf5/ompi/1.14.3")

# can specify other hdf5 components such as Fortran, CXX, etc
set(HDF5_COMPONENTS C)

# specify compilers
set(CMAKE_Fortran_COMPILER  ftn)
set(CMAKE_C_COMPILER  cc)
set(CMAKE_CXX_COMPILER CC)
# set(CMAKE_Fortran_COMPILER  mpif90)
# set(CMAKE_C_COMPILER  mpicc)
# set(CMAKE_CXX_COMPILER mpicxx)

#compiler flags
set(FFLAGS "-ffree-line-length-0 -fdefault-real-8 -fdefault-double-8 -fallow-argument-mismatch")
set(CFLAGS "")
set(CXXFLAGS "")


