add_executable(openmtf_tests
  test_tables.cpp
  test_fortran_io.cpp
  test_wfn.cpp
  test_density.cpp
  test_integrals.cpp)
target_link_libraries(openmtf_tests PRIVATE openmtf_core Catch2::Catch2WithMain)
target_include_directories(openmtf_tests PRIVATE ${PROJECT_SOURCE_DIR}/cpp/src)
target_compile_definitions(openmtf_tests PRIVATE OPENMTF_TEST_TMPDIR="${CMAKE_CURRENT_BINARY_DIR}")
include(Catch)
catch_discover_tests(openmtf_tests)
