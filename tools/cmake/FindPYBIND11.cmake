set(PY11 TRUE)
set(pybind11_DIR PYBIND11_DIR)
find_package(pybind11 REQUIRED HINTS ${PYBIND11_DIR})
