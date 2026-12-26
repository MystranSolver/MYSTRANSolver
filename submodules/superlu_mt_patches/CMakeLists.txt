cmake_minimum_required(VERSION 3.13)

# Project Version
project(SuperLU_MT C)
set(VERSION_MAJOR "4")
set(VERSION_MINOR "0")
set(VERSION_BugFix "0")
set(PROJECT_VERSION ${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_BugFix})

# Compatiblitly to xSDK standard
# (Extreme-scale Scientific Software Development Kit)
set(USE_XSDK_DEFAULTS TRUE)

# The XSDK standard does not allow using internally built BLAS
if(NOT "${enable_internal_blaslib}" STREQUAL "")
  if(USE_XSDK_DEFAULTS)
    set(enable_blaslib_xSDK OFF)
  else()
    set(enable_blaslib_xSDK ON)
  endif()
else()
  set(enable_blaslib_xSDK ${enable_internal_blaslib})
endif()

if(NOT "${enable_fortran}" STREQUAL "")
  if(XSDK_ENABLE_Fortran)
    set(enable_fortran_xSDK ON)
  else()
    set(enable_fortran_xSDK OFF)
  endif()
else()
  set(enable_fortran_xSDK ${enable_fortran})
endif()

set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type")

# set up options
option(enable_internal_blaslib "Build the CBLAS library" ${enable_blaslib_xSDK})
option(enable_single "Enable single precision library" ON)
option(enable_double "Enable double precision library" ON)
option(enable_complex "Enable complex precision library" ON)
option(enable_complex16 "Enable complex16 precision library" ON)
option(enable_matlabmex "Build the Matlab mex library" OFF)
option(enable_doc "Add target 'doc' to build Doxygen documentation" OFF)
option(enable_examples "Build examples" ON)
option(enable_fortran "Build Fortran interface" ${enable_fortran_xSDK})
option(enable_tests "Build tests" ON)
option(BUILD_SHARED_LIBS "shared/static" OFF)

include(GNUInstallDirs)
include(CheckLibraryExists)
check_library_exists(m sin "" HAVE_LIB_M)

# #####################################################################
#
# Find packages
#
# #####################################################################
#
# ##find_package (BLAS REQUIRED)
# -- BLAS
option(TPL_ENABLE_INTERNAL_BLASLIB "Build the CBLAS library" ${enable_internal_blaslib})
option(TPL_BLAS_LIBRARIES "List of absolute paths to blas libraries [].")

if(NOT enable_internal_blaslib)
  if(TPL_BLAS_LIBRARIES)
    set(BLAS_FOUND TRUE)
  else()
    find_package(BLAS)

    if(BLAS_FOUND)
      set(TPL_BLAS_LIBRARIES "${BLAS_LIBRARIES}" CACHE FILEPATH
        "Set from FindBLAS.cmake BLAS_LIBRARIES." FORCE)
    endif()
  endif()
endif()

if(BLAS_FOUND)
  message("-- Using TPL_BLAS_LIBRARIES='${TPL_BLAS_LIBRARIES}'")
  set(CMAKE_C_FLAGS "-DUSE_VENDOR_BLAS ${CMAKE_C_FLAGS}")
  set(BLAS_LIB ${TPL_BLAS_LIBRARIES})

  # fix up BLAS library name
  string(REPLACE ";" " " BLAS_LIB_STR "${BLAS_LIB}")
  set(BLAS_LIB_EXPORT ${BLAS_LIB_STR})
else()
  # MYSTRAN never lets SuperLU_MT build its own bundled CBLAS: BLAS comes
  # exclusively from either the system or the Reference-LAPACK submodule,
  # both forwarded via TPL_BLAS_LIBRARIES from the top-level CMakeLists.
  message(FATAL_ERROR
    "SuperLU_MT could not find a BLAS provider. The MYSTRAN build is "
    "expected to always pass TPL_BLAS_LIBRARIES; building SuperLU_MT's "
    "internal CBLAS is disabled.")
endif()

# -- METIS
option(TPL_ENABLE_METISLIB "Build the METIS library" OFF)
option(TPL_METIS_LIBRARIES "List of absolute paths to METIS link libraries [].")
option(TPL_METIS_INCLUDE_DIRS "List of absolute paths to METIS include directories [].")

# --------------------- METIS ---------------------
if(TPL_ENABLE_METISLIB) # # want to use metis
  if(NOT TPL_METIS_LIBRARIES)
    message(FATAL_ERROR "TPL_METIS_LIBRARIES option should be set for METIS support to be enabled.")
  endif()

  if(NOT TPL_METIS_INCLUDE_DIRS)
    message(FATAL_ERROR "TPL_METIS_INCLUDE_DIRS option be set for METIS support to be enabled.")
  endif()

  foreach(dir ${TPL_METIS_INCLUDE_DIRS})
    if(NOT MINGW AND NOT EXISTS ${dir})
      message(FATAL_ERROR "METIS include directory not found: ${dir}")
    endif()

    set(CMAKE_C_FLAGS "-I${dir} ${CMAKE_C_FLAGS}")
  endforeach()

  message("-- Enabled support for METIS.")
  set(METIS_FOUND TRUE)

  set(METIS_LIB ${TPL_METIS_LIBRARIES})

  # fix up METIS library names
  string(REPLACE ";" " " METIS_LIB_STR "${METIS_LIB}")
  set(METIS_LIB_EXPORT ${METIS_LIB_STR})
else()
  message("-- Will not link with METIS.")
endif()

if(METIS_FOUND)
  set(HAVE_METIS TRUE)

  if(TPL_METIS_INCLUDE_DIRS)
    include_directories(${TPL_METIS_INCLUDE_DIRS})
  endif()
endif()

set(PLAT "_OPENMP" CACHE STRING "threading flavor _PTHREAD/_OPENMP")

if(PLAT STREQUAL "_PTHREAD")
  find_package(Threads REQUIRED)
elseif(PLAT STREQUAL "_OPENMP")
  find_package(OpenMP REQUIRED)
else()
  message(SEND_ERROR "invalid PLAT setting")
endif()

enable_language(C)

if(enable_fortran)
  enable_language(Fortran)
endif()

set(SUPERLU_MT_VERSION "${PROJECT_VERSION}")

set(SUPERLUMT_INSTALL_INCLUDEDIR ${CMAKE_INSTALL_INCLUDEDIR}/superlu_mt CACHE STRING "include dir")

add_subdirectory(SRC)

# add_subdirectory(EXAMPLE)

# if(enable_tests)
# enable_testing()
# add_subdirectory(TESTING)
# endif()

# if (enable_doc)
# add_subdirectory(DOC)
# endif()
