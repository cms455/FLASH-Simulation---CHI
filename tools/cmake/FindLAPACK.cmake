if(LIB_LAPACK)
   message(WARNING "User provided lapack library ${LIB_LAPACK}")
   add_library(LAPACK::LAPACK UNKNOWN IMPORTED)
   set_target_properties(LAPACK::LAPACK PROPERTIES
      IMPORTED_LOCATION "${LIB_LAPACK}")

else()
   set(TEMP_PATH = ${CMAKE_MODULE_PATH})
   set(CMAKE_MODULE_PATH "")
   find_package(LAPACK MODULE REQUIRED)
   set(CMAKE_MODULE_PATH ${TEMP_PATH})

endif()

