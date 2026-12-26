# CMakeLists.txt for compiling MYSTRAN with gfortran in a GNU environment
# based on an older CMakeLists.txt by ceanwang@gmail.com
# made to work again by Bruno Borges Paschoalinoto (2020)

# set up basic project info
cmake_minimum_required(VERSION 3.18)
include(CheckFunctionExists)

project(Mystran)
enable_language(Fortran)

option(MYSTRAN_ILP64 "Experimental: use wide sparse indices in LDLT and SuperLU" OFF)
if(MYSTRAN_ILP64)
  if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" OR NOT CMAKE_C_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
    message(FATAL_ERROR "The experimental MYSTRAN_ILP64 build requires GNU Fortran and a GNU-compatible C compiler.")
  endif()
endif()

if(WIN32)
  enable_language(RC)
endif()

string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" _MYSTRAN_CPU_ARCH)
set(_MYSTRAN_DEFAULT_MARCH "")
set(_MYSTRAN_DEFAULT_MTUNE "")

if(_MYSTRAN_CPU_ARCH MATCHES "^(x86_64|amd64|x64)$")
  set(_MYSTRAN_DEFAULT_MARCH "x86-64")
  set(_MYSTRAN_DEFAULT_MTUNE "generic")
endif()

set(MYSTRAN_MARCH "${_MYSTRAN_DEFAULT_MARCH}" CACHE STRING "CPU instruction set (-march); empty for compiler default")
set(MYSTRAN_MTUNE "${_MYSTRAN_DEFAULT_MTUNE}" CACHE STRING "CPU tuning (-mtune); empty for compiler default")

include(CheckCCompilerFlag)
include(CheckCXXCompilerFlag)
include(CheckFortranCompilerFlag)
set(_MYSTRAN_CPU_FLAGS "")

foreach(_cpu_option MARCH MTUNE)
  if(NOT "${MYSTRAN_${_cpu_option}}" STREQUAL "")
    if(NOT "${MYSTRAN_${_cpu_option}}" MATCHES "^[A-Za-z0-9_.+-]+$")
      message(FATAL_ERROR "MYSTRAN_${_cpu_option} must be a single CPU name or empty.")
    endif()

    string(TOLOWER "${_cpu_option}" _cpu_option_lower)
    set(_cpu_flag "-${_cpu_option_lower}=${MYSTRAN_${_cpu_option}}")
    string(MD5 _cpu_flag_hash "${_cpu_flag}")

    foreach(_cpu_language C CXX Fortran)
      set(_cpu_check "_MYSTRAN_${_cpu_language}_CPU_${_cpu_flag_hash}")

      if(_cpu_language STREQUAL "C")
        check_c_compiler_flag("${_cpu_flag}" ${_cpu_check})
      elseif(_cpu_language STREQUAL "CXX")
        check_cxx_compiler_flag("${_cpu_flag}" ${_cpu_check})
      else()
        check_fortran_compiler_flag("${_cpu_flag}" ${_cpu_check})
      endif()

      if(NOT ${_cpu_check})
        message(FATAL_ERROR
          "${CMAKE_${_cpu_language}_COMPILER_ID} ${_cpu_language} compiler does not support ${_cpu_flag}. "
          "Choose a supported MYSTRAN_${_cpu_option}, or set it to an empty string for the compiler default.")
      endif()
    endforeach()

    list(APPEND _MYSTRAN_CPU_FLAGS "${_cpu_flag}")
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX,Fortran>:${_cpu_flag}>")
  endif()
endforeach()

message(STATUS "MYSTRAN CPU flags: ${_MYSTRAN_CPU_FLAGS}")

# basic compiler and output options
set(CMAKE_SOURCE_DIR "${PROJECT_SOURCE_DIR}/Source")
set(PROJECT_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}/Binaries")
set(CMAKE_FLAGS "-c -fbacktrace")

# set(CMAKE_BUILD_TYPE Debug)

# set some dirs
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/lib")
set(CMAKE_Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/mod")
include_directories("${CMAKE_SOURCE_DIR}/INCLUDE")

# uncomment this to debug
# set(CMAKE_VERBOSE_MAKEFILE true)

# register the Profile build type, just in case
set(CMAKE_CONFIGURATION_TYPES
  Debug
  Release
  RelWithDebInfo
  MinSizeRel
  Profiling
  Deterministic
  CACHE STRING "" FORCE
)

get_property(_MYSTRAN_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT _MYSTRAN_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "RelWithDebInfo" CACHE STRING "Build type" FORCE)
endif()

# suppress cmake warnings for superlu
if(NOT DEFINED CMAKE_SUPPRESS_DEVELOPER_WARNINGS)
  set(CMAKE_SUPPRESS_DEVELOPER_WARNINGS 1 CACHE INTERNAL "No dev warnings")
endif()

# build static libraries throughout this tree
set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build static libraries" FORCE)

# recommend the appropriate make command
if(WIN32)
  set(RECOMMENDED_MAKE "mingw32-make")
else()
  set(RECOMMENDED_MAKE "make")
endif()

# submodules (i.e. SuperLU)
find_package(Git QUIET)

if(GIT_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
  option(GIT_SUBMODULE "Check submodules during build" ON)

  if(GIT_SUBMODULE)
    message(STATUS "Updating submodules")
    execute_process(
      COMMAND ${GIT_EXECUTABLE} submodule update --init --recursive --force
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
      RESULT_VARIABLE GIT_SUBMOD_RESULT
    )

    if(NOT GIT_SUBMOD_RESULT EQUAL "0")
      message(
        FATAL_ERROR
        "git submodule update --init --recursive --force failed"
      )
    endif()
  endif()
endif()

# All git submodules and their patch overlays live under submodules/.
set(SUBMODULES_DIR "${PROJECT_SOURCE_DIR}/submodules")
set(SUPERLU_DIR "${SUBMODULES_DIR}/superlu")
set(SUPERLU_PATCHES_DIR "${SUBMODULES_DIR}/superlu_patches")
set(SUPERLU_MT_DIR "${SUBMODULES_DIR}/superlu_mt")
set(SUPERLU_MT_PATCHES_DIR "${SUBMODULES_DIR}/superlu_mt_patches")
set(METIS_DIR "${SUBMODULES_DIR}/metis")
set(GKLIB_DIR "${SUBMODULES_DIR}/GKlib")
set(METIS_PATCHES_DIR "${SUBMODULES_DIR}/metis_patches")
set(GKLIB_PATCHES_DIR "${SUBMODULES_DIR}/gklib_patches")
set(MYSTRAN_LAPACK_DIR "${SUBMODULES_DIR}/lapack")

if(NOT DEFINED TPL_ENABLE_METISLIB)
  set(TPL_ENABLE_METISLIB ON CACHE BOOL "Enable METIS for SuperLU")
endif()

if(TPL_ENABLE_METISLIB)
  if(NOT EXISTS "${GKLIB_DIR}/CMakeLists.txt")
    message(FATAL_ERROR "The GKlib submodule was not downloaded.")
  endif()

  if(NOT EXISTS "${METIS_DIR}/CMakeLists.txt")
    message(FATAL_ERROR "The METIS submodule was not downloaded.")
  endif()

  message(STATUS "Applying patches to GKlib...")
  file(GLOB_RECURSE GKLIB_PATCH_FILES RELATIVE "${GKLIB_PATCHES_DIR}" "${GKLIB_PATCHES_DIR}/*")

  foreach(file IN LISTS GKLIB_PATCH_FILES)
    set(src "${GKLIB_PATCHES_DIR}/${file}")
    set(dst "${GKLIB_DIR}/${file}")

    get_filename_component(dst_dir "${dst}" DIRECTORY)
    file(MAKE_DIRECTORY "${dst_dir}")

    message(STATUS "  Patching: ${file}")
    file(COPY "${src}" DESTINATION "${dst_dir}")
  endforeach()

  message(STATUS "GKlib patched.")

  message(STATUS "Applying patches to METIS...")
  file(GLOB_RECURSE METIS_PATCH_FILES RELATIVE "${METIS_PATCHES_DIR}" "${METIS_PATCHES_DIR}/*")

  foreach(file IN LISTS METIS_PATCH_FILES)
    set(src "${METIS_PATCHES_DIR}/${file}")
    set(dst "${METIS_DIR}/${file}")

    get_filename_component(dst_dir "${dst}" DIRECTORY)
    file(MAKE_DIRECTORY "${dst_dir}")

    message(STATUS "  Patching: ${file}")
    file(COPY "${src}" DESTINATION "${dst_dir}")
  endforeach()

  message(STATUS "METIS patched.")

  set(SHARED OFF CACHE BOOL "Build vendored GKlib/METIS as static libraries" FORCE)
  set(GKLIB_BUILD_APPS OFF CACHE BOOL "Build GKlib applications" FORCE)
  set(METIS_BUILD_PROGRAMS OFF CACHE BOOL "Build METIS command line programs" FORCE)
  set(GKLIB_PATH "${GKLIB_DIR}" CACHE PATH "GKlib source directory" FORCE)
  if(MYSTRAN_ILP64)
    set(IDX64 ON)
  endif()

  # Use a binary directory that is disjoint from the source tree. The MYSTRAN
  # build is performed in-source (CMAKE_BINARY_DIR == CMAKE_SOURCE_DIR), so
  # using "${CMAKE_BINARY_DIR}/metis/METIS" would make METIS' binary dir alias
  # its source dir and cause the patched CMakeLists.txt to overwrite the source
  # include/metis.h on every reconfigure (forcing a full METIS rebuild).
  add_subdirectory("${GKLIB_DIR}" "${PROJECT_BINARY_DIR}/GKlib")
  add_subdirectory("${METIS_DIR}" "${PROJECT_BINARY_DIR}/METIS")

  set(TPL_METIS_LIBRARIES "${CMAKE_ARCHIVE_OUTPUT_DIRECTORY}/libmetis.a;${CMAKE_ARCHIVE_OUTPUT_DIRECTORY}/libGKlib.a" CACHE STRING "METIS static libraries" FORCE)
  set(TPL_METIS_INCLUDE_DIRS "${PROJECT_BINARY_DIR}/METIS/include" CACHE PATH "METIS include directory" FORCE)

endif()

if(NOT USE_SUPERLU_MT)
  message(STATUS "Applying patches to SUPERLU...")
  file(GLOB_RECURSE SUPERLU_PATCH_FILES RELATIVE "${SUPERLU_PATCHES_DIR}" "${SUPERLU_PATCHES_DIR}/*")

  foreach(file IN LISTS SUPERLU_PATCH_FILES)
    set(src "${SUPERLU_PATCHES_DIR}/${file}")
    set(dst "${SUPERLU_DIR}/${file}")

    get_filename_component(dst_dir "${dst}" DIRECTORY)
    file(MAKE_DIRECTORY "${dst_dir}")

    message(STATUS "  Patching: ${file}")
    file(COPY "${src}" DESTINATION "${dst_dir}")
  endforeach()

  message(STATUS "SuperLU patched.")
endif()

# -----------------------------------------------------------------------
# BLAS / LAPACK provider resolution
#
# Single user-facing knob `MYSTRAN_BLAS_LAPACK` with three values:
# AUTO      (default) - try system BLAS+LAPACK; fall back to building
# Reference-LAPACK from the bundled submodule
# SYSTEM              - require system BLAS+LAPACK; FATAL_ERROR if missing
# EMBEDDED            - always build Reference-LAPACK + its reference BLAS
# from the Source/lapack submodule
#
# The mode is resolved here, BEFORE add_subdirectory() for SuperLU /
# SuperLU_MT, so we can forward the result to those subprojects via
# `TPL_BLAS_LIBRARIES` and `enable_internal_blaslib` and avoid duplicate
# symbols when statically linking on Windows (no symbol interposition).
#
# This replaces the older `MYSTRAN_BLAS` knob (which only governed BLAS,
# while LAPACK was always embedded under Source/Modules/LAPACK/*.f). The
# embedded LAPACK tree has been deleted; MYSTRAN now always links a real
# BLAS+LAPACK provider, and the only remaining MYSTRAN-specific routines
# (the handful of mathematically modified ones) live in
# Source/Modules/MYSTRAN_LAPACK_EXT/.
# -----------------------------------------------------------------------

# Backwards-compat: legacy `-Denable_internal_blaslib=...` and
# `-DMYSTRAN_BLAS=...` map to the new variable on first configure.
if(DEFINED enable_internal_blaslib AND NOT DEFINED MYSTRAN_BLAS_LAPACK AND NOT _MYSTRAN_BLAS_LAPACK_LEGACY_MAPPED)
  if(enable_internal_blaslib)
    set(_LEGACY_MODE "EMBEDDED")
  else()
    set(_LEGACY_MODE "SYSTEM")
  endif()

  message(DEPRECATION
    "'enable_internal_blaslib' is deprecated; "
    "use -DMYSTRAN_BLAS_LAPACK=${_LEGACY_MODE} instead.")
  set(MYSTRAN_BLAS_LAPACK "${_LEGACY_MODE}"
    CACHE STRING "BLAS+LAPACK provider: AUTO, SYSTEM, or EMBEDDED" FORCE)
  set(_MYSTRAN_BLAS_LAPACK_LEGACY_MAPPED TRUE CACHE INTERNAL "")
endif()

if(DEFINED MYSTRAN_BLAS AND NOT DEFINED MYSTRAN_BLAS_LAPACK AND NOT _MYSTRAN_BLAS_LAPACK_LEGACY_MAPPED)
  message(DEPRECATION
    "'MYSTRAN_BLAS' is deprecated; "
    "use -DMYSTRAN_BLAS_LAPACK=${MYSTRAN_BLAS} instead.")
  set(MYSTRAN_BLAS_LAPACK "${MYSTRAN_BLAS}"
    CACHE STRING "BLAS+LAPACK provider: AUTO, SYSTEM, or EMBEDDED" FORCE)
  set(_MYSTRAN_BLAS_LAPACK_LEGACY_MAPPED TRUE CACHE INTERNAL "")
endif()

set(_MYSTRAN_BLAS_LAPACK_LEGACY_MAPPED TRUE CACHE INTERNAL "")
set(MYSTRAN_BLAS_LAPACK "AUTO"
  CACHE STRING "BLAS+LAPACK provider: AUTO, SYSTEM, or EMBEDDED")
set_property(CACHE MYSTRAN_BLAS_LAPACK PROPERTY STRINGS AUTO SYSTEM EMBEDDED)

if(NOT MYSTRAN_BLAS_LAPACK MATCHES "^(AUTO|SYSTEM|EMBEDDED)$")
  message(FATAL_ERROR
    "MYSTRAN_BLAS_LAPACK must be AUTO, SYSTEM, or EMBEDDED "
    "(got '${MYSTRAN_BLAS_LAPACK}').")
endif()

set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK FALSE)

if(NOT MYSTRAN_BLAS_LAPACK STREQUAL "EMBEDDED")
  if(DEFINED BLA_SIZEOF_INTEGER AND NOT BLA_SIZEOF_INTEGER STREQUAL "" AND
     NOT BLA_SIZEOF_INTEGER STREQUAL "4")
    message(FATAL_ERROR "MYSTRAN requires a BLAS/LAPACK with 32-bit integer arguments; set BLA_SIZEOF_INTEGER=4.")
  endif()
  if((NOT DEFINED BLA_SIZEOF_INTEGER OR BLA_SIZEOF_INTEGER STREQUAL "") AND
     CMAKE_VERSION VERSION_GREATER_EQUAL "3.22")
    set(BLA_SIZEOF_INTEGER 4)
  endif()
  # Do not mistake the value forwarded to SuperLU on a previous configure
  # for a user-supplied system library when switching providers.
  set(_MYSTRAN_USER_TPL_BLAS "${TPL_BLAS_LIBRARIES}")
  if(DEFINED _MYSTRAN_FORWARDED_TPL_BLAS AND
     "${TPL_BLAS_LIBRARIES}" STREQUAL "${_MYSTRAN_FORWARDED_TPL_BLAS}")
    set(_MYSTRAN_USER_TPL_BLAS "${_MYSTRAN_USER_BLAS_CONFIG}")
  endif()
  set(_MYSTRAN_USER_BLAS_CONFIG "${_MYSTRAN_USER_TPL_BLAS}"
    CACHE INTERNAL "User-specified BLAS libraries" FORCE)
  if(_MYSTRAN_FORWARDED_TPL_BLAS STREQUAL "blas")
    if(BLAS_LIBRARIES STREQUAL "blas")
      unset(BLAS_LIBRARIES CACHE)
      unset(BLAS_LIBRARIES)
    endif()
    if(LAPACK_LIBRARIES STREQUAL "lapack")
      unset(LAPACK_LIBRARIES CACHE)
      unset(LAPACK_LIBRARIES)
    endif()
  endif()

  if(WIN32)
    set(BLA_STATIC ON)
    set(BLA_PREFER_PKGCONFIG OFF)
    set(_MYSTRAN_FIND_LIBRARY_SUFFIXES "${CMAKE_FIND_LIBRARY_SUFFIXES}")
    set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
    set(_MYSTRAN_REQUIRED_LINK_OPTIONS "${CMAKE_REQUIRED_LINK_OPTIONS}")
    list(APPEND CMAKE_REQUIRED_LINK_OPTIONS -static -fopenmp)
    # FindBLAS/FindLAPACK cache their individual results across reconfigures.
    get_cmake_property(_MYSTRAN_CACHE_VARS CACHE_VARIABLES)
    foreach(_var IN LISTS _MYSTRAN_CACHE_VARS)
      if(_var MATCHES "^(BLAS|LAPACK)_.+_LIBRARY$")
        if("${${_var}}" MATCHES "\\.(dll\\.a|dll|so|dylib)$")
          unset(${_var} CACHE)
        endif()
      elseif(_var MATCHES "^(BLAS|LAPACK)_.+_WORKS$")
        unset(${_var} CACHE)
      endif()
    endforeach()
  endif()

  if(_MYSTRAN_USER_TPL_BLAS)
    set(BLAS_FOUND TRUE)
    set(BLAS_LIBRARIES "${_MYSTRAN_USER_TPL_BLAS}")
  else()
    find_package(BLAS QUIET)
  endif()

  if(BLAS_FOUND)
    set(_MYSTRAN_SELECTED_BLAS "${BLAS_LIBRARIES}")
    find_package(LAPACK QUIET)
    # FindLAPACK invokes FindBLAS again, which can overwrite a manual choice.
    set(BLAS_LIBRARIES "${_MYSTRAN_SELECTED_BLAS}")
  endif()

  if(WIN32)
    set(CMAKE_FIND_LIBRARY_SUFFIXES "${_MYSTRAN_FIND_LIBRARY_SUFFIXES}")
    set(CMAKE_REQUIRED_LINK_OPTIONS "${_MYSTRAN_REQUIRED_LINK_OPTIONS}")
  endif()

  if(BLAS_FOUND AND LAPACK_FOUND)
    set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK TRUE)
  endif()

  if(WIN32 AND _MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK)
    # A MinGW import library can also be named .a. Check its defined
    # import symbols, rather than relying on the filename alone.
    set(_MYSTRAN_WINDOWS_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
    list(REMOVE_DUPLICATES _MYSTRAN_WINDOWS_LIBRARIES)
    foreach(_lib IN LISTS _MYSTRAN_WINDOWS_LIBRARIES)
      if(IS_ABSOLUTE "${_lib}")
        if(NOT EXISTS "${_lib}" OR NOT _lib MATCHES "\\.a$")
          set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK FALSE)
          set(_MYSTRAN_STATIC_FAILURE "Not a static archive: ${_lib}")
          break()
        endif()
        execute_process(
          COMMAND "${CMAKE_NM}" -g "${_lib}"
          RESULT_VARIABLE _nm_result OUTPUT_VARIABLE _nm_output ERROR_VARIABLE _nm_error)
        if(NOT "${_nm_result}" STREQUAL "0")
          set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK FALSE)
          set(_MYSTRAN_STATIC_FAILURE "Cannot inspect ${_lib}: ${_nm_error}")
          break()
        elseif(_nm_output MATCHES "(^|\n)[^\n]*[ \t][A-TV-Za-tv-z][ \t]+__imp_")
          set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK FALSE)
          set(_MYSTRAN_STATIC_FAILURE "Import library depends on a DLL: ${_lib}")
          break()
        endif()
        if(_nm_output MATCHES "(^|\n)[^\n]*[ \t]U[ \t]+(GOMP_|omp_)")
          set(_MYSTRAN_BLAS_NEEDS_OPENMP TRUE)
        endif()
      elseif(NOT _lib MATCHES "^(-fopenmp|-pthread|-Wl,--start-group|-Wl,--end-group)$")
        set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK FALSE)
        set(_MYSTRAN_STATIC_FAILURE "Cannot verify library without an absolute path: ${_lib}")
        break()
      endif()
    endforeach()

    if(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK)
      if(_MYSTRAN_BLAS_NEEDS_OPENMP)
        list(APPEND BLAS_LIBRARIES -fopenmp)
      endif()
      include(CheckFortranSourceCompiles)
      include(CMakePushCheckState)
      cmake_push_check_state(RESET)
      set(CMAKE_REQUIRED_LINK_OPTIONS "-static")
      set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
      unset(_MYSTRAN_STATIC_BLAS_LINKS CACHE)
      check_fortran_source_compiles(
        "program test
         double precision a(1,1)
         integer info
         call dgemm('N','N',1,1,1,1d0,a,1,a,1,0d0,a,1)
         call dpotrf('U',1,a,1,info)
         end program"
        _MYSTRAN_STATIC_BLAS_LINKS SRC_EXT F90)
      cmake_pop_check_state()
      if(NOT _MYSTRAN_STATIC_BLAS_LINKS)
        set(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK FALSE)
        set(_MYSTRAN_STATIC_FAILURE "The selected libraries could not be linked statically; see CMake's configure log.")
      endif()
    endif()
  endif()
endif()

if(MYSTRAN_BLAS_LAPACK STREQUAL "SYSTEM" AND NOT _MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK)
  message(FATAL_ERROR
    "MYSTRAN_BLAS_LAPACK=SYSTEM was requested but a system BLAS+LAPACK "
    "could not be located.\n"
    "Install OpenBLAS (Debian/Ubuntu: 'libopenblas-dev'; "
    "MSYS2 UCRT64: 'mingw-w64-ucrt-x86_64-openblas') or set TPL_BLAS_LIBRARIES "
    "manually. Use -DMYSTRAN_BLAS_LAPACK=EMBEDDED to build the bundled "
    "Reference-LAPACK submodule instead.\n${_MYSTRAN_STATIC_FAILURE}")
endif()

if(_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK)
  set(_MYSTRAN_BLAS_LAPACK_MODE "SYSTEM")
else()
  set(_MYSTRAN_BLAS_LAPACK_MODE "EMBEDDED")
  if(MYSTRAN_BLAS_LAPACK STREQUAL "AUTO")
    message(WARNING "No usable system BLAS+LAPACK found; using the slower embedded reference implementation. ${_MYSTRAN_STATIC_FAILURE}")
  endif()
endif()

# In EMBEDDED mode, build Reference-LAPACK (BLAS + LAPACK) from the
# submodule under Source/lapack. Configure it as a quiet, minimal,
# static-only sub-build before any add_subdirectory() that consumes it.
if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "EMBEDDED")
  if(NOT EXISTS "${MYSTRAN_LAPACK_DIR}/CMakeLists.txt")
    message(FATAL_ERROR
      "The Reference-LAPACK submodule was not downloaded. "
      "Run: git submodule update --init --recursive")
  endif()

  set(LAPACK_PATCHES_DIR "${SUBMODULES_DIR}/lapack_patches")
  message(STATUS "Applying patches to Reference-LAPACK...")
  file(GLOB_RECURSE LAPACK_PATCH_FILES RELATIVE "${LAPACK_PATCHES_DIR}" "${LAPACK_PATCHES_DIR}/*")

  foreach(file IN LISTS LAPACK_PATCH_FILES)
    set(src "${LAPACK_PATCHES_DIR}/${file}")
    set(dst "${MYSTRAN_LAPACK_DIR}/${file}")

    get_filename_component(dst_dir "${dst}" DIRECTORY)
    file(MAKE_DIRECTORY "${dst_dir}")

    message(STATUS "  Patching: ${file}")
    file(COPY "${src}" DESTINATION "${dst_dir}")
  endforeach()

  message(STATUS "Reference-LAPACK patched.")

  # Only build what MYSTRAN actually uses: double-precision real BLAS
  # and LAPACK. Everything else off.
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
  set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
  set(BUILD_DEPRECATED OFF CACHE BOOL "" FORCE)
  set(BUILD_SINGLE OFF CACHE BOOL "" FORCE)
  set(BUILD_DOUBLE ON CACHE BOOL "" FORCE)
  set(BUILD_COMPLEX OFF CACHE BOOL "" FORCE)
  set(BUILD_COMPLEX16 OFF CACHE BOOL "" FORCE)
  set(LAPACKE OFF CACHE BOOL "" FORCE)
  set(CBLAS OFF CACHE BOOL "" FORCE)
  set(USE_OPTIMIZED_BLAS OFF CACHE BOOL "" FORCE)
  set(USE_OPTIMIZED_LAPACK OFF CACHE BOOL "" FORCE)

  # Do not let prior provider discovery bypass the embedded build on reconfigure.
  set(BLAS_LIBRARIES "")
  set(LAPACK_LIBRARIES "")
  set(BLAS_FOUND FALSE)
  set(LATESTLAPACK_FOUND FALSE)
  add_subdirectory("${MYSTRAN_LAPACK_DIR}" "${PROJECT_BINARY_DIR}/lapack" EXCLUDE_FROM_ALL)

  set(BLAS_LIBRARIES "blas")
  set(LAPACK_LIBRARIES "lapack")
  set(BLAS_LIBRARIES "blas" CACHE STRING "" FORCE)
  set(LAPACK_LIBRARIES "lapack" CACHE STRING "" FORCE)
endif()

# Forward the resolution to SuperLU / SuperLU_MT subprojects. They read
# `enable_internal_blaslib`, `TPL_ENABLE_INTERNAL_BLASLIB`, and
# `TPL_BLAS_LIBRARIES` to decide whether to build their bundled CBLAS.
if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "SYSTEM")
  set(TPL_BLAS_LIBRARIES "${BLAS_LIBRARIES}"
    CACHE STRING "Set from MYSTRAN BLAS resolution." FORCE)
  set(enable_internal_blaslib OFF
    CACHE BOOL "Use system BLAS for SuperLU" FORCE)
  set(TPL_ENABLE_INTERNAL_BLASLIB OFF
    CACHE BOOL "Use system BLAS for SuperLU" FORCE)
  message(STATUS
    "MYSTRAN BLAS+LAPACK mode: SYSTEM (BLAS=${BLAS_LIBRARIES}, LAPACK=${LAPACK_LIBRARIES})")
else()
  # Embedded mode: SuperLU links the Reference-LAPACK `blas` target
  # (Fortran BLAS only). SuperLU's bundled CBLAS shim is no longer
  # needed because Reference-LAPACK's blas archive provides every BLAS
  # symbol SuperLU references.
  set(enable_internal_blaslib OFF
    CACHE BOOL "Use embedded Reference-LAPACK BLAS for SuperLU" FORCE)
  set(TPL_ENABLE_INTERNAL_BLASLIB OFF
    CACHE BOOL "Use embedded Reference-LAPACK BLAS for SuperLU" FORCE)
  set(TPL_BLAS_LIBRARIES "blas"
    CACHE STRING "Set from MYSTRAN BLAS resolution." FORCE)
  message(STATUS
    "MYSTRAN BLAS+LAPACK mode: EMBEDDED (Reference-LAPACK submodule)")
endif()
set(_MYSTRAN_FORWARDED_TPL_BLAS "${TPL_BLAS_LIBRARIES}" CACHE INTERNAL "BLAS libraries forwarded to SuperLU" FORCE)

option(MYSTRAN_ENABLE_LDLT "Build the optional symmetric LDLT solver" ON)

if(WIN32 AND (USE_SUPERLU_MT OR MYSTRAN_ENABLE_LDLT))
  # Prefer the static OpenMP runtime for portable Windows binaries.
  set(CMAKE_FIND_LIBRARY_SUFFIXES_BACKUP ${CMAKE_FIND_LIBRARY_SUFFIXES})
  set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
  set(OpenMP_C_FLAGS "-fopenmp" CACHE STRING "" FORCE)
  set(OpenMP_C_LIB_NAMES "gomp" CACHE STRING "" FORCE)
  execute_process(
    COMMAND "${CMAKE_C_COMPILER}" -print-file-name=libgomp.a
    RESULT_VARIABLE _MYSTRAN_GOMP_RESULT
    OUTPUT_VARIABLE _MYSTRAN_GOMP_ARCHIVE
    ERROR_VARIABLE _MYSTRAN_GOMP_ERROR
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  file(TO_CMAKE_PATH "${_MYSTRAN_GOMP_ARCHIVE}" _MYSTRAN_GOMP_ARCHIVE)
  if(NOT "${_MYSTRAN_GOMP_RESULT}" STREQUAL "0" OR
     NOT IS_ABSOLUTE "${_MYSTRAN_GOMP_ARCHIVE}" OR
     NOT EXISTS "${_MYSTRAN_GOMP_ARCHIVE}" OR
     IS_DIRECTORY "${_MYSTRAN_GOMP_ARCHIVE}")
    message(FATAL_ERROR
      "Could not locate the static OpenMP runtime libgomp.a using ${CMAKE_C_COMPILER}. "
      "Compiler result: ${_MYSTRAN_GOMP_RESULT}; output: ${_MYSTRAN_GOMP_ARCHIVE}; "
      "error: ${_MYSTRAN_GOMP_ERROR}")
  endif()
  set(OpenMP_gomp_LIBRARY "${_MYSTRAN_GOMP_ARCHIVE}" CACHE FILEPATH "" FORCE)
  if(USE_SUPERLU_MT)
    find_package(OpenMP REQUIRED)
  else()
    find_package(OpenMP REQUIRED COMPONENTS C)
  endif()
  set(CMAKE_FIND_LIBRARY_SUFFIXES ${CMAKE_FIND_LIBRARY_SUFFIXES_BACKUP})
endif()

# Keep SuperLU's optional programs and documentation out of the build.
set(enable_examples OFF CACHE BOOL "Build SuperLU examples" FORCE)
set(enable_tests OFF CACHE BOOL "Build SuperLU tests" FORCE)
set(enable_doc OFF CACHE BOOL "Build SuperLU documentation" FORCE)

if(USE_SUPERLU_MT)
  message(STATUS "Will link against faster SuperLU_MT.")
  set(PLAT "_OPENMP" CACHE STRING "threading flavor _PTHREAD/_OPENMP" FORCE)
  message(STATUS "Applying patches to SuperLU_MT...")
  file(GLOB_RECURSE PATCH_FILES RELATIVE "${SUPERLU_MT_PATCHES_DIR}" "${SUPERLU_MT_PATCHES_DIR}/*")

  foreach(file IN LISTS PATCH_FILES)
    set(src "${SUPERLU_MT_PATCHES_DIR}/${file}")
    set(dst "${SUPERLU_MT_DIR}/${file}")

    # ensure the destination directory exists
    get_filename_component(dst_dir "${dst}" DIRECTORY)
    file(MAKE_DIRECTORY "${dst_dir}")

    # print the file being copied
    message(STATUS "  Patching: ${file}")

    # copy the file
    configure_file("${src}" "${dst}" COPYONLY)
  endforeach()

  message(STATUS "SuperLU_MT patched.")

  if(NOT EXISTS "${SUPERLU_MT_DIR}/CMakeLists.txt")
    message(
      FATAL_ERROR
      "The SuperLU_MT submodule was not downloaded. You have to do it manually!"
    )
  endif()

  add_subdirectory("${SUPERLU_MT_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/submodules/superlu_mt")
  set(_SLU_TARGET "superlu_mt${PLAT}")
  if(TPL_ENABLE_METISLIB)
    add_dependencies(${_SLU_TARGET} metis GKlib)
  endif()

  set(SLU_DRIVER "${SUPERLU_MT_DIR}/SRC/c_fortran_pdgssv.c")
else()
  message(STATUS "Will link against regular SuperLU.")

  if(NOT EXISTS "${SUPERLU_DIR}/CMakeLists.txt")
    message(
      FATAL_ERROR
      "The SuperLU submodule was not downloaded. You have to do it manually!"
    )
  endif()

  if(MYSTRAN_ILP64)
    set(XSDK_INDEX_SIZE 64)
  endif()
  include_directories("${SUPERLU_DIR}/SRC")
  set(_SUPERLU_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}/submodules/superlu")
  add_subdirectory("${SUPERLU_DIR}" "${_SUPERLU_BINARY_DIR}")
  set(_SLU_TARGET superlu)
  if(MYSTRAN_ILP64)
    target_compile_options(superlu PRIVATE -include "${_SUPERLU_BINARY_DIR}/SRC/superlu_config.h"
      -Werror=incompatible-pointer-types -Werror=implicit-function-declaration)
  endif()

  if(TPL_ENABLE_METISLIB)
    add_dependencies(superlu metis GKlib)
  endif()

  set(SLU_DRIVER "${SUPERLU_DIR}/FORTRAN/c_fortran_dgssv.c")
endif()

# set some extra vars for MSYS builds to make the binary portable
if(WIN32)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static -static-libgcc -static-libstdc++")
endif()

# collect all fortran source files
file(GLOB_RECURSE ALL_FORTRAN_FILES
  "${CMAKE_SOURCE_DIR}/*.f"
  "${CMAKE_SOURCE_DIR}/*.F"
  "${CMAKE_SOURCE_DIR}/*.f03"
  "${CMAKE_SOURCE_DIR}/*.F03"
)

# prepare the main executable, linked against the specifics and the m
# it appears utils used to be a module, but that is no longer the case?
# file(GLOB UTIL_FILES "${CMAKE_SOURCE_DIR}/UTIL/*.f*")
# file(GLOB MAIN_FILES "${CMAKE_SOURCE_DIR}/MAIN/*.[fF]*")
add_executable(
  mystran
  ${ALL_FORTRAN_FILES}
  ${SLU_DRIVER}
  "${CMAKE_SOURCE_DIR}/UTIL/smp_utils.c"
  "${CMAKE_SOURCE_DIR}/UTIL/process_resources.c"
)
# Lower-case .f03 sources also contain directives; Ninja preprocesses them anyway, Makefiles would not.
set_target_properties(mystran PROPERTIES Fortran_PREPROCESS ON)

if(MYSTRAN_ILP64)
  target_compile_definitions(mystran PRIVATE MYSTRAN_ILP64)
  if(NOT USE_SUPERLU_MT)
    set(_SLU_DRIVER_OPTIONS "$<$<COMPILE_LANGUAGE:C>:-include;${_SUPERLU_BINARY_DIR}/SRC/superlu_config.h>")
    target_compile_options(mystran PRIVATE ${_SLU_DRIVER_OPTIONS})
  endif()
  if(TPL_ENABLE_METISLIB)
    target_include_directories(mystran PRIVATE "${TPL_METIS_INCLUDE_DIRS}")
  endif()
endif()

# determine which superlu variant to link against
target_link_libraries(mystran ${_SLU_TARGET})
if(USE_SUPERLU_MT)
  target_compile_definitions(mystran PRIVATE USE_SUPERLU_MT)

  if(TPL_ENABLE_METISLIB)
    target_compile_definitions(mystran PRIVATE HAVE_METIS)
  endif()
endif()

# Link LAPACK first, then BLAS: LAPACK depends on BLAS so the linker
# must see BLAS symbols last when resolving LAPACK references.
target_link_libraries(mystran ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})

set_target_properties(
  mystran PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}
)

if(WIN32)
  target_sources(mystran PRIVATE mystran.rc)
  target_link_libraries(mystran psapi)
endif()

# -----------------------------------------------------------------------
# Static library tracking
#
# For every library that is statically linked into mystran we:
# 1. Record a compile-time preprocessor symbol (_STATIC_<NAME>)
# 2. Record a human-readable filename for the status message
#
# After populating the lists we apply the definitions, print a summary,
# and warn for any symbol not referenced in STARTUP_SPECIALS.F03.
# -----------------------------------------------------------------------
set(_MYSTRAN_STATIC_DEFS "")
set(_MYSTRAN_STATIC_NAMES "")

if(USE_SUPERLU_MT)
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_SUPERLU_MT)

  if(WIN32)
    list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_WINPTHREAD)
    list(APPEND _MYSTRAN_STATIC_NAMES libwinpthread.a)
  else()
    list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_PTHREAD)

    # no name because it's part of glibc
  endif()

  if(PLAT STREQUAL "_OPENMP")
    list(APPEND _MYSTRAN_STATIC_NAMES libsuperlu_mt_OPENMP.a)

    if(WIN32)
      # On Windows the gomp runtime is force-linked as a static archive
      list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_GOMP)
      list(APPEND _MYSTRAN_STATIC_NAMES libgomp.a)
    endif()
  elseif(PLAT STREQUAL "_PTHREAD")
    list(APPEND _MYSTRAN_STATIC_NAMES libsuperlu_mt_PTHREAD.a)
  endif()
else()
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_SUPERLU)
  list(APPEND _MYSTRAN_STATIC_NAMES libsuperlu.a)
endif()

if(TPL_ENABLE_METISLIB)
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_METIS)
  list(APPEND _MYSTRAN_STATIC_NAMES libmetis.a)
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_GKLIB)
  list(APPEND _MYSTRAN_STATIC_NAMES libGKlib.a)

  if(NOT WIN32)
    list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_REGEX)

    # only on linux because on windows we build embedded gkegex.
    # no name because it's part of glibc.
  endif()
endif()

# LDLT and static OpenBLAS can require the GNU OpenMP and pthread runtimes.
if(WIN32 AND (MYSTRAN_ENABLE_LDLT OR
              (_MYSTRAN_HAVE_SYSTEM_BLAS_LAPACK AND _MYSTRAN_BLAS_NEEDS_OPENMP)))
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_GOMP _STATIC_WINPTHREAD)
  list(APPEND _MYSTRAN_STATIC_NAMES libgomp.a libwinpthread.a)
  list(REMOVE_DUPLICATES _MYSTRAN_STATIC_DEFS)
  list(REMOVE_DUPLICATES _MYSTRAN_STATIC_NAMES)
endif()

# BLAS/LAPACK provider tracking.
#
# EMBEDDED: the Reference-LAPACK submodule provides static libblas.a
# and liblapack.a archives, and its own LICENSE is bundled.
# SYSTEM:   we statically link a system BLAS+LAPACK. We try to detect
# the vendor (OpenBLAS, MKL, BLIS, ATLAS, Apple Accelerate,
# Arm Performance Libraries) from BLAS_LIBRARIES/LAPACK_LIBRARIES
# so the corresponding license text from dependencies_licenses/ can
# be embedded in the binary. If detection fails OR the license
# file is missing, we WARN the user that the resulting binary
# may not be legally redistributable.
set(_SYS_BLAS_TAG "")
set(_SYS_BLAS_LIBNAME "")
set(_SYS_BLAS_DESC "")
set(_SYS_BLAS_LICENSE_PATH "")

if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "EMBEDDED")
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_BLAS)
  list(APPEND _MYSTRAN_STATIC_NAMES libblas.a)
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_LAPACK)
  list(APPEND _MYSTRAN_STATIC_NAMES liblapack.a)
else()
  # Resolve aliases before identifying the BLAS: generic libblas symlinks
  # can point to an optimized provider rather than the reference library.
  foreach(_kind BLAS LAPACK)
    set(_SYS_${_kind}_SIG "${${_kind}_LIBRARIES}")
    foreach(_lib IN LISTS ${_kind}_LIBRARIES)
      if(IS_ABSOLUTE "${_lib}" AND EXISTS "${_lib}")
        get_filename_component(_real_lib "${_lib}" REALPATH)
        string(APPEND _SYS_${_kind}_SIG ";${_real_lib}")
      endif()
    endforeach()
    string(TOLOWER "${_SYS_${_kind}_SIG}" _SYS_${_kind}_SIG)
  endforeach()

  if(_SYS_BLAS_SIG MATCHES "openblas")
    set(_SYS_BLAS_TAG "OPENBLAS")
    set(_SYS_BLAS_LIBNAME "OpenBLAS")
    set(_SYS_BLAS_DESC "system BLAS+LAPACK")
    set(_SYS_BLAS_LICENSE_PATH "dependencies_licenses/openblas.txt")
  elseif(_SYS_BLAS_SIG MATCHES "mkl")
    set(_SYS_BLAS_TAG "MKL")
    set(_SYS_BLAS_LIBNAME "Intel MKL")
    set(_SYS_BLAS_DESC "system BLAS+LAPACK")
    set(_SYS_BLAS_LICENSE_PATH "dependencies_licenses/mkl.txt")
  elseif(_SYS_BLAS_SIG MATCHES "blis")
    set(_SYS_BLAS_TAG "BLIS")
    set(_SYS_BLAS_LIBNAME "BLIS")
    set(_SYS_BLAS_DESC "system BLAS")
    set(_SYS_BLAS_LICENSE_PATH "dependencies_licenses/blis.txt")
  elseif(_SYS_BLAS_SIG MATCHES "atlas")
    set(_SYS_BLAS_TAG "ATLAS")
    set(_SYS_BLAS_LIBNAME "ATLAS")
    set(_SYS_BLAS_DESC "system BLAS+LAPACK")
    set(_SYS_BLAS_LICENSE_PATH "dependencies_licenses/atlas.txt")
  elseif(_SYS_BLAS_SIG MATCHES "netlib|reference|refblas|[/\\\\]blas[/\\\\]libblas")
    set(_SYS_BLAS_TAG "REFBLAS")
    set(_SYS_BLAS_LIBNAME "Netlib BLAS")
    set(_SYS_BLAS_DESC "system reference BLAS")
    set(_SYS_BLAS_LICENSE_PATH "dependencies_licenses/netlib-blas-lapack.txt")
  endif()

  if(_SYS_BLAS_TAG STREQUAL "")
    message(WARNING
      "Could not identify the system BLAS/LAPACK vendor from "
      "BLAS_LIBRARIES='${BLAS_LIBRARIES}', LAPACK_LIBRARIES='${LAPACK_LIBRARIES}'.\n"
      "  No license text will be embedded for the BLAS/LAPACK provider, "
      "which may make the resulting binary legally undistributable.\n"
      "  Add a matching entry to the system-BLAS detection block in "
      "CMakeLists.txt and drop the license file under dependencies_licenses/.")
  else()
    list(APPEND _MYSTRAN_STATIC_DEFS "_STATIC_${_SYS_BLAS_TAG}")
    list(APPEND _MYSTRAN_STATIC_NAMES "${_SYS_BLAS_LIBNAME}")

    if(NOT EXISTS "${PROJECT_SOURCE_DIR}/${_SYS_BLAS_LICENSE_PATH}")
      message(WARNING
        "System BLAS/LAPACK detected as ${_SYS_BLAS_LIBNAME}, but the "
        "expected license file is missing:\n"
        "  ${PROJECT_SOURCE_DIR}/${_SYS_BLAS_LICENSE_PATH}\n"
        "  The binary will be built without an embedded license for "
        "${_SYS_BLAS_LIBNAME}, which may make it legally undistributable.")
    endif()
  endif()
endif()

set(_MYSTRAN_SLOW_BLAS FALSE)
if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "EMBEDDED")
  set(_MYSTRAN_SLOW_BLAS TRUE)
  message(WARNING "Using embedded reference BLAS/LAPACK; a tuned provider such as OpenBLAS is recommended for performance.")
elseif(_SYS_BLAS_TAG STREQUAL "REFBLAS")
  set(_MYSTRAN_SLOW_BLAS TRUE)
  message(WARNING "Using reference BLAS; a tuned provider such as OpenBLAS is recommended for performance.")
endif()
if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "SYSTEM" AND
   _SYS_LAPACK_SIG MATCHES "netlib|reference|[/\\\\]lapack[/\\\\]liblapack")
  message(WARNING "Using reference LAPACK; a tuned LAPACK provider is recommended for performance.")
endif()

set(_MYSTRAN_MATMUL_FLAGS "")
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  if(_MYSTRAN_SLOW_BLAS)
    list(APPEND _MYSTRAN_MATMUL_FLAGS -fno-external-blas -finline-matmul-limit=16)
  else()
    list(APPEND _MYSTRAN_MATMUL_FLAGS -fexternal-blas -finline-matmul-limit=16 -fblas-matmul-limit=16)
  endif()
  foreach(_flag IN LISTS _MYSTRAN_MATMUL_FLAGS)
    target_compile_options(mystran PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${_flag}>")
  endforeach()
  message(STATUS "MYSTRAN GNU Fortran MATMUL flags: ${_MYSTRAN_MATMUL_FLAGS}")
endif()

# Use the same provider selection for licensing and runtime thread control.
if(_SYS_BLAS_TAG MATCHES "^(OPENBLAS|MKL|BLIS)$")
  if(_SYS_BLAS_TAG STREQUAL "OPENBLAS")
    set(_BLAS_THREAD_HEADER cblas.h)
    set(_BLAS_THREAD_SETTER openblas_set_num_threads)
  elseif(_SYS_BLAS_TAG STREQUAL "MKL")
    set(_BLAS_THREAD_HEADER mkl.h)
    set(_BLAS_THREAD_SETTER mkl_set_num_threads)
  else()
    set(_BLAS_THREAD_HEADER blis.h)
    set(_BLAS_THREAD_SETTER bli_thread_set_num_threads)
  endif()
  find_path(MYSTRAN_${_SYS_BLAS_TAG}_INCLUDE_DIR ${_BLAS_THREAD_HEADER}
    HINTS ${BLAS_INCLUDE_DIRS} ENV MKLROOT
    PATH_SUFFIXES include openblas blis include/openblas include/blis)
  if(NOT MYSTRAN_${_SYS_BLAS_TAG}_INCLUDE_DIR)
    message(FATAL_ERROR
      "*ERROR 97012: ${_SYS_BLAS_LIBNAME} runtime thread control requires ${_BLAS_THREAD_HEADER}. "
      "Set MYSTRAN_${_SYS_BLAS_TAG}_INCLUDE_DIR to the selected provider's headers.")
  endif()
  include(CheckCSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_INCLUDES "${MYSTRAN_${_SYS_BLAS_TAG}_INCLUDE_DIR}")
  set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
  unset(_MYSTRAN_BLAS_THREAD_CONTROL CACHE)
  check_c_source_compiles(
    "#include <${_BLAS_THREAD_HEADER}>
     int main(void) { ${_BLAS_THREAD_SETTER}(1); return 0; }"
    _MYSTRAN_BLAS_THREAD_CONTROL)
  cmake_pop_check_state()
  if(NOT _MYSTRAN_BLAS_THREAD_CONTROL)
    message(FATAL_ERROR
      "*ERROR 97013: ${_SYS_BLAS_LIBNAME} headers and linked libraries do not provide ${_BLAS_THREAD_SETTER}.")
  endif()
  target_include_directories(mystran PRIVATE "${MYSTRAN_${_SYS_BLAS_TAG}_INCLUDE_DIR}")
elseif(_SYS_BLAS_TAG STREQUAL "ATLAS")
  message(WARNING "ATLAS does not support runtime thread-count control; BLAS thread requests cannot be applied.")
elseif(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "SYSTEM" AND _SYS_BLAS_TAG STREQUAL "")
  message(WARNING "Unidentified BLAS provider: runtime BLAS thread-count control is unavailable.")
endif()

# On Windows the -static linker flag pulls in Fortran and C runtimes too
if(WIN32)
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_GFORTRAN)
  list(APPEND _MYSTRAN_STATIC_NAMES libgfortran.a)
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_GCC)
  list(APPEND _MYSTRAN_STATIC_NAMES libgcc.a)
endif()

set(MYSTRAN_LDLT_CBLAS "AUTO" CACHE STRING "LDLT CBLAS kernels: AUTO, ON or OFF")
set_property(CACHE MYSTRAN_LDLT_CBLAS PROPERTY STRINGS AUTO ON OFF)
if(NOT MYSTRAN_LDLT_CBLAS MATCHES "^(AUTO|ON|OFF)$")
  message(FATAL_ERROR "MYSTRAN_LDLT_CBLAS must be AUTO, ON or OFF.")
endif()

set(_LDLT_DIR "${CMAKE_SOURCE_DIR}/Modules/LDLT")
add_library(mystran_ldlt STATIC "${_LDLT_DIR}/ldlt_bridge.c")
set_target_properties(mystran_ldlt PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON)
target_include_directories(mystran_ldlt PUBLIC "${_LDLT_DIR}" "${_LDLT_DIR}/include")
if(MYSTRAN_ILP64)
  target_compile_definitions(mystran_ldlt PUBLIC MYSTRAN_ILP64)
endif()
target_link_libraries(mystran mystran_ldlt)

if(MYSTRAN_ENABLE_LDLT)
  find_package(OpenMP REQUIRED COMPONENTS C)
  if(NOT EXISTS "${_LDLT_DIR}/include/ldlt/ldlt.h")
    message(FATAL_ERROR "The in-tree LDLT solver sources are missing.")
  endif()
  foreach(_file util.c perm.c etree.c symbolic.c ordering.c factor.c factor_kernels.c factor_pivot.c solve.c io_mm.c)
    target_sources(mystran_ldlt PRIVATE "${_LDLT_DIR}/src/${_file}")
  endforeach()
  target_include_directories(mystran_ldlt PRIVATE "${_LDLT_DIR}/src")
  target_compile_definitions(mystran_ldlt PRIVATE MYSTRAN_HAVE_LDLT LDLT_HAVE_OPENMP=1)
  target_link_libraries(mystran_ldlt PRIVATE OpenMP::OpenMP_C)
  if(NOT WIN32)
    target_compile_definitions(mystran_ldlt PRIVATE LDLT_USE_POSIX_SIGNALS=1 _POSIX_C_SOURCE=200809L)
  endif()
  if(TPL_ENABLE_METISLIB)
    target_compile_definitions(mystran_ldlt PRIVATE LDLT_HAVE_METIS=1)
    target_include_directories(mystran_ldlt PRIVATE ${TPL_METIS_INCLUDE_DIRS})
    target_link_libraries(mystran_ldlt PRIVATE metis GKlib)
  endif()

  set(_LDLT_USE_CBLAS FALSE)
  if(MYSTRAN_LDLT_CBLAS STREQUAL "ON" AND NOT _MYSTRAN_BLAS_LAPACK_MODE STREQUAL "SYSTEM")
    message(FATAL_ERROR "MYSTRAN_LDLT_CBLAS=ON requires system BLAS; use AUTO or OFF with embedded BLAS.")
  endif()
  if(NOT MYSTRAN_LDLT_CBLAS STREQUAL "OFF" AND _MYSTRAN_BLAS_LAPACK_MODE STREQUAL "SYSTEM")
    find_path(MYSTRAN_LDLT_CBLAS_INCLUDE_DIR cblas.h PATH_SUFFIXES openblas)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
    unset(_LDLT_HAS_CBLAS CACHE)
    unset(_LDLT_HAS_LAPACK CACHE)
    check_function_exists(cblas_dgemm _LDLT_HAS_CBLAS)
    check_function_exists(dpotrf_ _LDLT_HAS_LAPACK)
    cmake_pop_check_state()
    if(MYSTRAN_LDLT_CBLAS_INCLUDE_DIR AND _LDLT_HAS_CBLAS)
      if(MYSTRAN_LDLT_CBLAS STREQUAL "ON" OR _SYS_BLAS_TAG STREQUAL "OPENBLAS")
        set(_LDLT_USE_CBLAS TRUE)
      endif()
    elseif(MYSTRAN_LDLT_CBLAS STREQUAL "ON")
      message(FATAL_ERROR "LDLT CBLAS requires cblas.h and cblas_dgemm in the selected BLAS library.")
    endif()
  endif()
  if(_LDLT_USE_CBLAS)
    target_compile_definitions(mystran_ldlt PRIVATE LDLT_USE_SYSTEM_BLAS=1)
    target_include_directories(mystran_ldlt PRIVATE "${MYSTRAN_LDLT_CBLAS_INCLUDE_DIR}")
    target_link_libraries(mystran_ldlt PRIVATE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
    if(_LDLT_HAS_LAPACK)
      target_compile_definitions(mystran_ldlt PRIVATE LDLT_HAVE_LAPACK=1)
    endif()
    if(_SYS_BLAS_TAG STREQUAL "OPENBLAS")
      target_compile_definitions(mystran_ldlt PRIVATE LDLT_HAVE_OPENBLAS=1)
    endif()
    message(STATUS "LDLT solver: CBLAS from ${BLAS_LIBRARIES}")
  else()
    target_sources(mystran_ldlt PRIVATE "${_LDLT_DIR}/src/blas_ref.c")
    target_compile_definitions(mystran_ldlt PRIVATE LDLT_USE_SYSTEM_BLAS=0)
    message(STATUS "LDLT solver: reference kernels (use system OpenBLAS for large models)")
  endif()
  list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_LDLT)
  list(APPEND _MYSTRAN_STATIC_NAMES libmystran_ldlt.a)

endif()

# Apply preprocessor definitions to the mystran compilation
foreach(_def IN LISTS _MYSTRAN_STATIC_DEFS)
  target_compile_definitions(mystran PRIVATE ${_def})
endforeach()

# Print a human-readable summary at configure time
list(JOIN _MYSTRAN_STATIC_NAMES ", " _STATIC_NAMES_STR)
message(STATUS "Static libraries linked in: ${_STATIC_NAMES_STR}")

# ARPACK is always embedded under Source/Modules/ARPACK.
list(APPEND _MYSTRAN_STATIC_DEFS _STATIC_ARPACK)

# -----------------------------------------------------------------------
# License file associations
#
# Map each _STATIC_<NAME> suffix to a license file path (relative to
# PROJECT_SOURCE_DIR).  CMake will:
# - define  _STATIC_<NAME>_LICENSE  for the Fortran preprocessor
# - generate a SUBROUTINE PRINT_LICENSE_<NAME>(IUNIT) that writes the
# license text line-by-line to whatever unit number is passed in
#
# Add new entries here whenever a new statically-linked library is added.
# -----------------------------------------------------------------------
set(_MYSTRAN_LICENSE_MAP
  "SUPERLU:submodules/superlu/License.txt:SuperLU:sparse solver"
  "SUPERLU_MT:submodules/superlu_mt/License.txt:SuperLU_MT:multi-threaded sparse solver"
  "LDLT:Source/Modules/LDLT/LICENSE:LDLT:symmetric sparse solver"
  "METIS:submodules/metis/LICENSE:METIS:graph partitioner for SuperLU"
  "GKLIB:submodules/GKlib/LICENSE.txt:GKlib:utility library for METIS"
  "ARPACK:dependencies_licenses/arpack.txt:ARPACK:Lanczos eigensolver"
  "GOMP:dependencies_licenses/gpl-3.0-with-gcc-exception.txt:libgomp:GNU OpenMP runtime"
  "GFORTRAN:dependencies_licenses/gpl-3.0-with-gcc-exception.txt:libgfortran:GNU Fortran runtime"
  "GCC:dependencies_licenses/gpl-3.0-with-gcc-exception.txt:libgcc:GNU C runtime"
  "WINPTHREAD:dependencies_licenses/libwinpthread.txt:libwinpthread:Windows POSIX threads"
  "PTHREAD:dependencies_licenses/lgpl-2.1.txt:libpthread:POSIX threads, used by SuperLU_MT"
  "REGEX:dependencies_licenses/lgpl-2.1.txt:libregex:POSIX regexes, used by GKlib"
)

# BLAS/LAPACK license entry depends on which provider was selected.
# EMBEDDED -> Reference-LAPACK submodule ships its own LICENSE.
# SYSTEM   -> use the detected vendor's license file, if known.
if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "EMBEDDED")
  list(APPEND _MYSTRAN_LICENSE_MAP
    "BLAS:submodules/lapack/LICENSE:BLAS:Reference-LAPACK submodule (embedded BLAS)"
    "LAPACK:submodules/lapack/LICENSE:LAPACK:Reference-LAPACK submodule (embedded LAPACK)"
  )
elseif(NOT _SYS_BLAS_TAG STREQUAL "")
  list(APPEND _MYSTRAN_LICENSE_MAP
    "${_SYS_BLAS_TAG}:${_SYS_BLAS_LICENSE_PATH}:${_SYS_BLAS_LIBNAME}:${_SYS_BLAS_DESC}"
  )
endif()

# Generate STATIC_LICENSES_GENERATED.F03 in the build directory
set(_GEN_LIC_FILE "${CMAKE_SOURCE_DIR}/INCLUDE/STATIC_LICENSES_GENERATED.F03.inc")
set(_GEN_LIC_CONTENT "! AUTO-GENERATED by CMakeLists.txt -- DO NOT EDIT\n")
set(_MYSTRAN_LICENSED_NAMES "")

# ---- MYSTRAN's own license (always emitted, no #ifdef guard) ----
set(_MYSTRAN_OWN_LICENSE "${PROJECT_SOURCE_DIR}/LICENSE.txt")

if(EXISTS "${_MYSTRAN_OWN_LICENSE}")
  file(STRINGS "${_MYSTRAN_OWN_LICENSE}" _mlic_lines NEWLINE_CONSUME)
  string(REPLACE "\n" ";" _mlic_lines "${_mlic_lines}")
  string(APPEND _GEN_LIC_CONTENT
    "\nSUBROUTINE PRINT_LICENSE_MYSTRAN(IUNIT)\n"
    "  IMPLICIT NONE\n"
    "  INTEGER, INTENT(IN) :: IUNIT\n"
  )

  foreach(_line IN LISTS _mlic_lines)
    string(REPLACE "'" "''" _line_esc "${_line}")
    string(REPLACE "\\" "\\\\" _line_esc "${_line_esc}")
    string(APPEND _GEN_LIC_CONTENT
      "  WRITE(IUNIT,'(A)') '${_line_esc}'\n"
    )
  endforeach()

  string(APPEND _GEN_LIC_CONTENT
    "END SUBROUTINE PRINT_LICENSE_MYSTRAN\n"
  )
else()
  message(WARNING "MYSTRAN license file not found: ${_MYSTRAN_OWN_LICENSE}")
endif()

foreach(_entry IN LISTS _MYSTRAN_LICENSE_MAP)
  string(REPLACE ":" ";" _pair "${_entry}")
  list(GET _pair 0 _lname)
  list(GET _pair 1 _lpath)
  list(LENGTH _pair _pair_len)

  if(_pair_len GREATER 2)
    list(GET _pair 2 _llibname)
  else()
    set(_llibname "${_lname}")
  endif()

  if(_pair_len GREATER 3)
    list(GET _pair 3 _ldesc)
  else()
    set(_ldesc "")
  endif()

  set(_MYSTRAN_LIBNAME_${_lname} "${_llibname}")
  set(_MYSTRAN_DESC_${_lname} "${_ldesc}")
  set(_lfile "${PROJECT_SOURCE_DIR}/${_lpath}")

  if(EXISTS "${_lfile}")
    # Read the license file line by line
    file(STRINGS "${_lfile}" _lic_lines NEWLINE_CONSUME)

    # file(STRINGS) may return the whole file as one item when using
    # NEWLINE_CONSUME; split on actual newlines ourselves
    string(REPLACE "\n" ";" _lic_lines "${_lic_lines}")

    string(APPEND _GEN_LIC_CONTENT
      "\nSUBROUTINE PRINT_LICENSE_${_lname}(IUNIT)\n"
      "  IMPLICIT NONE\n"
      "  INTEGER, INTENT(IN) :: IUNIT\n"
    )

    foreach(_line IN LISTS _lic_lines)
      # Escape Fortran string delimiters: ' -> ''
      string(REPLACE "'" "''" _line_esc "${_line}")

      # Escape backslashes that CMake would otherwise swallow
      string(REPLACE "\\" "\\\\" _line_esc "${_line_esc}")
      string(APPEND _GEN_LIC_CONTENT
        "  WRITE(IUNIT,'(A)') '${_line_esc}'\n"
      )
    endforeach()

    string(APPEND _GEN_LIC_CONTENT
      "END SUBROUTINE PRINT_LICENSE_${_lname}\n"
    )

    list(APPEND _MYSTRAN_LICENSED_NAMES "${_lname}")
  else()
    message(WARNING
      "License file for _STATIC_${_lname} not found: ${_lfile}\n"
      "  '_STATIC_${_lname}_LICENSE' will NOT be defined."
    )
  endif()
endforeach()

# Append PRINT_ALL_LICENSES: MYSTRAN first, then delegates to each PRINT_LICENSE_* under its #ifdef guard
string(APPEND _GEN_LIC_CONTENT
  "\nSUBROUTINE PRINT_ALL_LICENSES(IUNIT)\n"
  "  IMPLICIT NONE\n"
  "  INTEGER, INTENT(IN) :: IUNIT\n"

  # "  WRITE(IUNIT,'(A)') '========================================================'\n"
  # "  WRITE(IUNIT,'(A)') ' MYSTRAN '\n"
  "  WRITE(IUNIT,'(A)') '========================================================'\n"
  "  CALL PRINT_LICENSE_MYSTRAN(IUNIT)\n"
  "  WRITE(IUNIT,'(A)') ' '\n"
)

foreach(_lname IN LISTS _MYSTRAN_LICENSED_NAMES)
  set(_llibname "${_MYSTRAN_LIBNAME_${_lname}}")
  set(_ldesc "${_MYSTRAN_DESC_${_lname}}")
  string(APPEND _GEN_LIC_CONTENT
    "#ifdef _STATIC_${_lname}\n"
    "  WRITE(IUNIT,'(A)') '========================================================'\n"
    "  WRITE(IUNIT,'(A)') ' ${_llibname} -- ${_ldesc}'\n"
    "  WRITE(IUNIT,'(A)') '========================================================'\n"
    "  CALL PRINT_LICENSE_${_lname}(IUNIT)\n"
    "  WRITE(IUNIT,'(A)') ' '\n"
    "#endif\n"
  )
endforeach()

string(APPEND _GEN_LIC_CONTENT
  "END SUBROUTINE PRINT_ALL_LICENSES\n"
)

file(WRITE "${_GEN_LIC_FILE}" "${_GEN_LIC_CONTENT}")
message(STATUS "Generated license subroutines: ${_GEN_LIC_FILE}")

# Warn if any statically-linked library lacks a license mapping.
# Runtime and utility libs with no separate OSS license file are exempt.
set(_LICENSE_EXEMPT_LIBS)

foreach(_def IN LISTS _MYSTRAN_STATIC_DEFS)
  string(REPLACE "_STATIC_" "" _lname "${_def}")

  if(NOT _lname IN_LIST _MYSTRAN_LICENSED_NAMES)
    if(NOT _lname IN_LIST _LICENSE_EXEMPT_LIBS)
      message(WARNING
        "No license file is mapped for '${_def}'. "
        "Add an entry to _MYSTRAN_LICENSE_MAP in CMakeLists.txt."
      )
    endif()
  endif()
endforeach()

if(CMAKE_COMPILER_IS_GNUCC)
  set(CMAKE_Fortran_FLAGS "-Wall -Wextra \
    -Wno-unused-variable -Wno-unused-label -Wno-unused-parameter -Wno-tabs \
    -Wno-compare-reals -Wno-character-truncation -Wno-unused-dummy-argument \
    -Wmaybe-uninitialized -Wrealloc-lhs \
    -ffree-line-length-none -fno-diagnostics-show-caret")
  set(CMAKE_Fortran_FLAGS_DEBUG
    "-g -O0 -fbacktrace \
    -fno-inline -fno-ipa-sra -fno-ipa-cp -fno-optimize-sibling-calls")
  set(CMAKE_Fortran_FLAGS_DETERMINISTIC
    "-O0 -g \
     -fno-fast-math \
     -ffp-contract=off \
     -fno-unsafe-math-optimizations \
     -fno-associative-math \
     -fno-reciprocal-math \
     -frounding-math"
  )
  set(CMAKE_C_FLAGS_DETERMINISTIC
    "-O0 -g \
     -fno-fast-math \
     -ffp-contract=off \
     -frounding-math"
  )
  set(CMAKE_CXX_FLAGS_DETERMINISTIC
    "${CMAKE_C_FLAGS_DETERMINISTIC}"
  )
  set(CMAKE_PROFILING_FLAGS "-O2 -g -fno-inline -fno-omit-frame-pointer -fno-inline-functions")
  set(CMAKE_C_FLAGS_PROFILING "${CMAKE_PROFILING_FLAGS}")
  set(CMAKE_CXX_FLAGS_PROFILING "${CMAKE_PROFILING_FLAGS}")
  set(CMAKE_Fortran_FLAGS_PROFILING "${CMAKE_PROFILING_FLAGS}")
  set(CMAKE_EXE_LINKER_FLAGS_PROFILING "")
  set(CMAKE_SHARED_LINKER_FLAGS_PROFILING "")
endif()

# -----------------------------------------------------------------------
# Build metadata generated file
#
# Generates BUILD_INFO_GENERATED.F03.inc with:
# PRINT_BUILD_CONSTANTS(IUNIT) - timestamp, compiler, flags, solver info
# PRINT_STATIC_LIB_LIST(IUNIT) - names of all statically linked libraries
# -----------------------------------------------------------------------

# Build timestamp captured at configure time (local clock)
string(TIMESTAMP _BUILD_TIMESTAMP "%Y-%m-%d %H:%M:%S UTC" UTC)

set(_BUILD_TYPE_DISPLAY "${CMAKE_BUILD_TYPE}")

if(NOT _BUILD_TYPE_DISPLAY)
  set(_BUILD_TYPE_DISPLAY "(not specified)")
endif()

# Effective Fortran flags = base flags + build-type-specific flags
string(TOUPPER "${CMAKE_BUILD_TYPE}" _BT_UPPER)
set(_FC_FLAGS "${CMAKE_Fortran_FLAGS}")

if(_BT_UPPER AND DEFINED CMAKE_Fortran_FLAGS_${_BT_UPPER})
  string(APPEND _FC_FLAGS " ${CMAKE_Fortran_FLAGS_${_BT_UPPER}}")
endif()

string(JOIN " " _MYSTRAN_CPU_FLAGS_DISPLAY ${_MYSTRAN_CPU_FLAGS})
string(JOIN " " _MYSTRAN_MATMUL_FLAGS_DISPLAY ${_MYSTRAN_MATMUL_FLAGS})
string(APPEND _FC_FLAGS " ${_MYSTRAN_CPU_FLAGS_DISPLAY} ${_MYSTRAN_MATMUL_FLAGS_DISPLAY}")

string(REPLACE "\n" " " _FC_FLAGS "${_FC_FLAGS}")
string(REGEX REPLACE " +" " " _FC_FLAGS "${_FC_FLAGS}")
string(STRIP "${_FC_FLAGS}" _FC_FLAGS)
string(REPLACE "'" "''" _FC_FLAGS "${_FC_FLAGS}")

# Effective C flags
set(_CC_FLAGS "${CMAKE_C_FLAGS}")

if(_BT_UPPER AND DEFINED CMAKE_C_FLAGS_${_BT_UPPER})
  string(APPEND _CC_FLAGS " ${CMAKE_C_FLAGS_${_BT_UPPER}}")
endif()

string(APPEND _CC_FLAGS " ${_MYSTRAN_CPU_FLAGS_DISPLAY}")

string(REPLACE "\n" " " _CC_FLAGS "${_CC_FLAGS}")
string(REGEX REPLACE " +" " " _CC_FLAGS "${_CC_FLAGS}")
string(STRIP "${_CC_FLAGS}" _CC_FLAGS)
string(REPLACE "'" "''" _CC_FLAGS "${_CC_FLAGS}")

# Compiler identity strings
set(_FC_DISPLAY "${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION}")
set(_CC_DISPLAY "${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}")
string(REPLACE "'" "''" _FC_PATH "${CMAKE_Fortran_COMPILER}")
string(REPLACE "'" "''" _CC_PATH "${CMAKE_C_COMPILER}")

# Sparse solver variant
if(USE_SUPERLU_MT)
  if(PLAT STREQUAL "_OPENMP")
    set(_SLU_VARIANT "SuperLU_MT (OpenMP)")
  else()
    set(_SLU_VARIANT "SuperLU_MT (pthreads)")
  endif()
else()
  set(_SLU_VARIANT "SuperLU (single-threaded)")
endif()

# BLAS / LAPACK source
if(_MYSTRAN_BLAS_LAPACK_MODE STREQUAL "SYSTEM")
  set(_BLAS_INFO "System: ${BLAS_LIBRARIES}")
  set(_LAPACK_INFO "System: ${LAPACK_LIBRARIES}")
else()
  set(_BLAS_INFO "Embedded Reference-LAPACK submodule (libblas.a)")
  set(_LAPACK_INFO "Embedded Reference-LAPACK submodule (liblapack.a)")
endif()

string(REPLACE "'" "''" _BLAS_INFO "${_BLAS_INFO}")
string(REPLACE "'" "''" _LAPACK_INFO "${_LAPACK_INFO}")

# METIS
if(TPL_ENABLE_METISLIB)
  set(_METIS_INFO "Enabled")
else()
  set(_METIS_INFO "Disabled")
endif()

set(_GEN_BLD_FILE "${CMAKE_SOURCE_DIR}/INCLUDE/BUILD_INFO_GENERATED.F03.inc")
set(_GEN_BLD_CONTENT "! AUTO-GENERATED by CMakeLists.txt -- DO NOT EDIT\n")

# PRINT_BUILD_CONSTANTS subroutine
string(APPEND _GEN_BLD_CONTENT
  "\nSUBROUTINE PRINT_BUILD_CONSTANTS(IUNIT)\n"
  "  IMPLICIT NONE\n"
  "  INTEGER, INTENT(IN) :: IUNIT\n"
  "  WRITE(IUNIT,'(A)') ' '\n"
  "  WRITE(IUNIT,'(A)') ' Build information:'\n"
  "  WRITE(IUNIT,'(A)') ' ------------------'\n"
  "  WRITE(IUNIT,'(A)') '  Build date (UTC)    : ${_BUILD_TIMESTAMP}'\n"
  "  WRITE(IUNIT,'(A)') '  CMake build type    : ${_BUILD_TYPE_DISPLAY}'\n"
  "  WRITE(IUNIT,'(A)') ' '\n"
  "  WRITE(IUNIT,'(A)') '  Fortran compiler    : ${_FC_DISPLAY}'\n"
  "  WRITE(IUNIT,'(A)') '  Fortran path        : ${_FC_PATH}'\n"
  "  WRITE(IUNIT,'(A)') '  Fortran flags       : ${_FC_FLAGS}'\n"
  "  WRITE(IUNIT,'(A)') ' '\n"
  "  WRITE(IUNIT,'(A)') '  C compiler          : ${_CC_DISPLAY}'\n"
  "  WRITE(IUNIT,'(A)') '  C compiler path     : ${_CC_PATH}'\n"
  "  WRITE(IUNIT,'(A)') '  C flags             : ${_CC_FLAGS}'\n"
  "  WRITE(IUNIT,'(A)') ' '\n"
  "  WRITE(IUNIT,'(A)') '  Sparse solver       : ${_SLU_VARIANT}'\n"
  "  WRITE(IUNIT,'(A)') '  BLAS                : ${_BLAS_INFO}'\n"
  "  WRITE(IUNIT,'(A)') '  LAPACK              : ${_LAPACK_INFO}'\n"
  "  WRITE(IUNIT,'(A)') '  METIS partitioner   : ${_METIS_INFO}'\n"
  "END SUBROUTINE PRINT_BUILD_CONSTANTS\n"
)

# PRINT_STATIC_LIB_LIST subroutine
string(APPEND _GEN_BLD_CONTENT
  "\nSUBROUTINE PRINT_STATIC_LIB_LIST(IUNIT)\n"
  "  IMPLICIT NONE\n"
  "  INTEGER, INTENT(IN) :: IUNIT\n"
  "  WRITE(IUNIT,'(A)') ' Static libraries compiled into this MYSTRAN binary:'\n"
  "  WRITE(IUNIT,'(A)') ' ----------------------------------------------------'\n"
)

foreach(_def IN LISTS _MYSTRAN_STATIC_DEFS)
  string(REPLACE "_STATIC_" "" _suffix "${_def}")
  set(_libname "${_MYSTRAN_LIBNAME_${_suffix}}")
  set(_desc "${_MYSTRAN_DESC_${_suffix}}")

  if(NOT _libname)
    set(_libname "${_def}")
    set(_desc "(no description)")
  endif()

  string(REPLACE "'" "''" _libname_esc "${_libname}")
  string(REPLACE "'" "''" _desc_esc "${_desc}")

  string(APPEND _GEN_BLD_CONTENT
    "  WRITE(IUNIT,'(3X,A,T20,A)') '${_libname_esc}', '(${_desc_esc})'\n"
  )
endforeach()

string(APPEND _GEN_BLD_CONTENT
  "  WRITE(IUNIT,'(A)') ' '\n"
  "END SUBROUTINE PRINT_STATIC_LIB_LIST\n"
)

file(WRITE "${_GEN_BLD_FILE}" "${_GEN_BLD_CONTENT}")
message(STATUS "Generated build-info subroutines: ${_GEN_BLD_FILE}")

# issue a couple messages about compilation
include(ProcessorCount)
ProcessorCount(NCPU)
message(STATUS "You can now compile MYSTRAN with `cmake --build .`")

if(NOT NCPU EQUAL 0)
  message(STATUS "Compile faster by passing the -j${NCPU} flag.")
endif()
