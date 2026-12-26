
file(GLOB sources CONFIGURE_DEPENDS "*.c")
file(GLOB headers CONFIGURE_DEPENDS "*.h")
list(REMOVE_ITEM sources "${CMAKE_CURRENT_SOURCE_DIR}/c_fortran_pdgssv.c")
set(_slu_mt_src_dir "${CMAKE_CURRENT_SOURCE_DIR}")

if(MYSTRAN_ILP64)
  find_package(Git REQUIRED)
  set(_slu_mt_src_dir "${CMAKE_CURRENT_BINARY_DIR}/wide-src")
  set(_wide_patch "${CMAKE_CURRENT_SOURCE_DIR}/ilp64.patch")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_wide_patch}")
  foreach(_file IN LISTS sources headers)
    get_filename_component(_name "${_file}" NAME)
    configure_file("${_file}" "${_slu_mt_src_dir}/${_name}" COPYONLY)
  endforeach()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env "GIT_CEILING_DIRECTORIES=${CMAKE_CURRENT_BINARY_DIR}"
            "${GIT_EXECUTABLE}" apply "${_wide_patch}"
    WORKING_DIRECTORY "${_slu_mt_src_dir}"
    RESULT_VARIABLE _wide_patch_status)
  if(NOT _wide_patch_status EQUAL 0)
    message(FATAL_ERROR "Could not apply the SuperLU_MT ILP64 patch to the pinned submodule sources.")
  endif()
  list(TRANSFORM sources REPLACE "^.*/" "${_slu_mt_src_dir}/")
  list(TRANSFORM headers REPLACE "^.*/" "${_slu_mt_src_dir}/")
endif()

add_library(superlu_mt${PLAT} ${sources})
set_target_properties(superlu_mt${PLAT} PROPERTIES POSITION_INDEPENDENT_CODE ON)

set_property(TARGET superlu_mt${PLAT} PROPERTY C_STANDARD 99)

if(HAVE_LIB_M)
  target_link_libraries(superlu_mt${PLAT} PRIVATE m)
endif()

target_link_libraries(superlu_mt${PLAT} PRIVATE ${BLAS_LIB})
target_compile_definitions(superlu_mt${PLAT} PRIVATE Add_)

if(PLAT STREQUAL "_PTHREAD")
  target_compile_definitions(superlu_mt${PLAT} PUBLIC __PTHREAD)
  target_link_libraries(superlu_mt${PLAT} PRIVATE ${CMAKE_THREAD_LIBS_INIT})
elseif(PLAT STREQUAL "_OPENMP")
  target_compile_definitions(superlu_mt${PLAT} PUBLIC __OPENMP)
  target_link_libraries(superlu_mt${PLAT} PRIVATE OpenMP::OpenMP_C)
endif()

if(MYSTRAN_ILP64)
  target_compile_definitions(superlu_mt${PLAT} PUBLIC _LONGINT)
  # Dense BLAS arguments remain int with _LONGINT, so the ordinary LP64 BLAS
  # is used directly; fail the build if an int_t is passed to an int prototype.
  target_compile_options(superlu_mt${PLAT} PRIVATE
    -Werror=incompatible-pointer-types -Werror=implicit-function-declaration)
endif()

if(HAVE_METIS)
  target_compile_definitions(superlu_mt${PLAT} PRIVATE HAVE_METIS)
  target_link_libraries(superlu_mt${PLAT} PRIVATE ${METIS_LIB})
endif()

target_include_directories(superlu_mt${PLAT} PUBLIC "$<BUILD_INTERFACE:${_slu_mt_src_dir}>" $<INSTALL_INTERFACE:include>)
install(TARGETS superlu_mt${PLAT} DESTINATION ${CMAKE_INSTALL_LIBDIR})

install(FILES ${headers} DESTINATION ${SUPERLUMT_INSTALL_INCLUDEDIR})
