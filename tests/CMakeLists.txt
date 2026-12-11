add_executable(openmtf_tests
  test_tables.cpp
  test_fortran_io.cpp
  test_wfn.cpp
  test_density.cpp
  test_result.cpp
  test_point_report.cpp
  test_grids.cpp
  test_integrals.cpp
  test_matrix_analysis.cpp
  test_nbo.cpp
  test_gridproc.cpp
  test_weak.cpp
  test_fuzzy.cpp
  test_topology.cpp
  test_basin.cpp
  test_surface.cpp
  test_geometry.cpp)
target_link_libraries(openmtf_tests PRIVATE openmtf_core Catch2::Catch2WithMain)
target_include_directories(openmtf_tests PRIVATE ${PROJECT_SOURCE_DIR}/cpp/src)
target_compile_definitions(openmtf_tests PRIVATE OPENMTF_TEST_TMPDIR="${CMAKE_CURRENT_BINARY_DIR}"
  OPENMTF_EXAMPLES_DIR="${PROJECT_SOURCE_DIR}/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples")
include(Catch)
catch_discover_tests(openmtf_tests)
