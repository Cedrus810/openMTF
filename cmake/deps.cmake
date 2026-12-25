# Third-party dependencies (D3): downloaded as pinned tarballs into the build tree, nothing installed system-wide.
# If OPENMTF_DEPS_DIR is set, tarballs are taken from that directory instead of the network (same SHA256 check).
include(FetchContent)
set(OPENMTF_DEPS_DIR "" CACHE PATH "Directory holding pre-downloaded dependency tarballs (optional)")

function(openmtf_dep_url out remote file)
  if(OPENMTF_DEPS_DIR AND EXISTS "${OPENMTF_DEPS_DIR}/${file}")
    set(${out} "${OPENMTF_DEPS_DIR}/${file}" PARENT_SCOPE)
  else()
    set(${out} "${remote}" PARENT_SCOPE)
  endif()
endfunction()

# ---- Eigen 3.4.0 (header only; its own CMakeLists is not run) ----
openmtf_dep_url(_eigen_url "https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz" "eigen-3.4.0.tar.gz")
FetchContent_Declare(eigen
  URL "${_eigen_url}"
  URL_HASH SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
  SOURCE_SUBDIR _openmtf_none_)
FetchContent_MakeAvailable(eigen)
add_library(openmtf_eigen INTERFACE)
target_include_directories(openmtf_eigen SYSTEM INTERFACE "${eigen_SOURCE_DIR}")
target_compile_definitions(openmtf_eigen INTERFACE EIGEN_MPL2_ONLY)

# ---- Catch2 3.7.1 (tests only) ----
if(OPENMTF_BUILD_TESTS)
  openmtf_dep_url(_catch_url "https://github.com/catchorg/Catch2/archive/refs/tags/v3.7.1.tar.gz" "v3.7.1.tar.gz")
  FetchContent_Declare(Catch2
    URL "${_catch_url}"
    URL_HASH SHA256=c991b247a1a0d7bb9c39aa35faf0fe9e19764213f28ffba3109388e62ee0269c)
  FetchContent_MakeAvailable(Catch2)
endif()

# ---- libcint 6.1.2 (one-electron integrals; static, C only) ----
openmtf_dep_url(_cint_url "https://github.com/sunqm/libcint/archive/refs/tags/v6.1.2.tar.gz" "v6.1.2.tar.gz")
FetchContent_Declare(cint
  URL "${_cint_url}"
  URL_HASH SHA256=8287e1eaf2b8c8e19eb7a8ea92fd73898f0884023c503b84624610400adb25c4)
set(WITH_FORTRAN OFF CACHE BOOL "" FORCE)
set(WITH_CINT2_INTERFACE OFF CACHE BOOL "" FORCE)
set(ENABLE_TEST OFF CACHE BOOL "" FORCE)
set(ENABLE_EXAMPLE OFF CACHE BOOL "" FORCE)
set(_openmtf_shared_save ${BUILD_SHARED_LIBS})
set(BUILD_SHARED_LIBS OFF)
# libcint bakes CMAKE_INSTALL_PREFIX into absolute install destinations. Keep its
# optional dependency install inside the build tree; openMTF links it statically.
set(_openmtf_prefix_save ${CMAKE_INSTALL_PREFIX})
set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}/_deps/cint-install")
FetchContent_MakeAvailable(cint)
set(CMAKE_INSTALL_PREFIX ${_openmtf_prefix_save})
set(BUILD_SHARED_LIBS ${_openmtf_shared_save})
# libcint uses pre-C23 "unspecified arguments" function pointers; GCC >= 15 defaults to C23, so pin gnu11 for it
set_target_properties(cint PROPERTIES POSITION_INDEPENDENT_CODE ON C_STANDARD 11 C_EXTENSIONS ON)
add_library(openmtf_cint INTERFACE)
target_include_directories(openmtf_cint SYSTEM INTERFACE "${cint_SOURCE_DIR}/include" "${cint_BINARY_DIR}/include")
target_link_libraries(openmtf_cint INTERFACE cint m)

# ---- pybind11 3.0.1 (Python bindings; module is built into the build tree, nothing is installed) ----
if(OPENMTF_BUILD_PYTHON)
  openmtf_dep_url(_pyb_url "https://github.com/pybind/pybind11/archive/refs/tags/v3.0.1.tar.gz" "v3.0.1.tar.gz")
  FetchContent_Declare(pybind11
    URL "${_pyb_url}"
    URL_HASH SHA256=741633da746b7c738bb71f1854f957b9da660bcd2dce68d71949037f0969d0ca)
  FetchContent_MakeAvailable(pybind11)
endif()
