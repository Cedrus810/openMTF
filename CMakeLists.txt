# openMTF — C++20 rewrite of Multiwfn 2026.11.29 (Tian Lu).
# Cite: T. Lu, F. Chen, J. Comput. Chem. 33, 580-592 (2012); T. Lu, J. Chem. Phys. 161, 082503 (2024).
#
# Build out of tree:
#   cmake -S <repo> -B build -DCMAKE_BUILD_TYPE=Release \
#         [-DOPENMTF_DEPS_DIR=<deps-dir>]
#   cmake --build build -j 16
cmake_minimum_required(VERSION 3.24)
project(openMTF VERSION 0.1.0 LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(OPENMTF_BUILD_TESTS "Build Catch2 unit tests" ON)
option(OPENMTF_BUILD_PYTHON "Build the pybind11 module (uses the Python found by pybind11)" ON)

find_package(OpenMP REQUIRED COMPONENTS CXX)
find_package(LAPACK REQUIRED)
# The sources call the LAPACKE C interface (liblapacke), which LAPACK::LAPACK does not always provide.
# Link liblapacke when it exists; where LAPACK is OpenBLAS the LAPACKE symbols come with it and there may be no
# separate liblapacke (e.g. the 181 workstation).
find_library(LAPACKE_LIBRARY NAMES lapacke)
if(NOT LAPACKE_LIBRARY)
  set(LAPACKE_LIBRARY "")
  message(STATUS "liblapacke not found: relying on LAPACK (${LAPACK_LIBRARIES}) for the LAPACKE symbols")
endif()

include(GNUInstallDirs)
include(cmake/deps.cmake)

add_subdirectory(cpp)
add_subdirectory(apps/openmtf)
if(OPENMTF_BUILD_PYTHON)
  add_subdirectory(python)
endif()
if(OPENMTF_BUILD_TESTS)
  enable_testing()
  find_package(Python3 COMPONENTS Interpreter)
  add_subdirectory(tests)
endif()

install(TARGETS openmtf RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT openmtf)
install(FILES LICENSE UPSTREAM.md NOTICE
        DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/doc/openmtf COMPONENT openmtf)
