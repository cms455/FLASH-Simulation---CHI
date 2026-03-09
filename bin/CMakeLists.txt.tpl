cmake_minimum_required(VERSION 3.12)
if ( NOT CMAKE_BUILD_TYPE )
   set(CMAKE_CONFIGURATION_TYPES "Release;Debug;MinSizeRel;RelWithDebInfo")
   set(CMAKE_BUILD_TYPE RelWithDebInfo
       CACHE STRING
       "Choose the build type, e.g. Release, Debug, or RelWithDebInfo." FORCE)
endif()
if (NOT EXENAME )
   set(EXENAME "flash4")
endif()

include(objects.cmake)
include(defines.cmake)
include(${FLASH_HOME_DIR}/tools/cmake/defaults.cmake)
include(site.cmake)
project(flash4 LANGUAGES Fortran C CXX)

set(CMAKE_MODULE_PATH ${FLASH_HOME_DIR}/tools/cmake)


set(CMAKE_SKIP_BUILD_RPATH FALSE)
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)

set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/flash/pyFlash4")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# generate the build related source files
find_program(BSTAMP make_bstamp ${CMAKE_CURRENT_SOURCE_DIR}/source)
find_program(RELEAS make_release ${CMAKE_CURRENT_SOURCE_DIR}/source)
find_program(BSTATS make_bstats ${CMAKE_CURRENT_SOURCE_DIR}/source)
execute_process(COMMAND ${BSTAMP})
execute_process(COMMAND ${RELEAS} ${FLASH_HOME_DIR})
execute_process(COMMAND ${BSTATS} ${FFLAGS} ${CFLAGS})
execute_process(COMMAND ${CMAKE_COMMAND} -E touch ${CMAKE_SOURCE_DIR}/source/dummy.f90)
 
list(APPEND _sources setup_buildstamp.F90 setup_flashRelease.F90 setup_getFlashUnits.F90 setup_buildstats.c)

find_package(@%(findLibraries) REQUIRED)

list(TRANSFORM _sources PREPEND source/)

# set the binaries to build
set( CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/mod )
add_library(lib_flash4 OBJECT ${_sources})
target_link_libraries(lib_flash4 PUBLIC %(libTargs)s)

# dummy fortran file to force cmake to link main against fortran libraries when using c++ main
add_executable(${EXENAME} source/%(flashmain)s source/dummy.f90)
if (PY11)
# we should pull these from the pyMakefiles
    %(includeList)s
    list(TRANSFORM _pySources PREPEND source/)
    set(otherMods lib_flash4)
    foreach(pyLib IN LISTS _pyMods)
        set_target_properties(${pyLib} PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/flash/pyFlash4")
        install(TARGETS ${pyLib} DESTINATION ${CMAKE_INSTALL_PREFIX}/flash/pyFlash4)
        target_link_libraries(${pyLib} PUBLIC ${otherMods} )
	     set_property(TARGET ${pyLib} PROPERTY POSITION_INDEPENDENT_CODE ON)
        set(otherMods ${pyLib})
    endforeach()
    target_link_libraries(${EXENAME} PUBLIC ${_pyMods} )
    set_property(TARGET ${EXENAME} PROPERTY POSITION_INDEPENDENT_CODE ON)
    set_property(TARGET lib_flash4 PROPERTY POSITION_INDEPENDENT_CODE ON)
else()
    target_link_libraries(${EXENAME} PUBLIC lib_flash4)
endif()
#set_property(TARGET ${EXENAME} PROPERTY LINKER_LANGUAGE Fortran)


%(datafiles)s
list(TRANSFORM RUNFILES PREPEND "${CMAKE_BINARY_DIR}/")
install(FILES ${RUNFILES} DESTINATION ${CMAKE_INSTALL_PREFIX})
install(DIRECTORY "${CMAKE_BINARY_DIR}/flash" DESTINATION ${CMAKE_INSTALL_PREFIX})
install(TARGETS ${EXENAME} DESTINATION ${CMAKE_INSTALL_PREFIX})



%(flagRedirect)s

add_custom_command(TARGET ${EXENAME} POST_BUILD COMMAND touch .success)
