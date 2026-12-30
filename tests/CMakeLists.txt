add_executable(openmtf_tests
  test_tables.cpp
  test_fortran_io.cpp
  test_wfn.cpp
  test_density.cpp
  test_result.cpp
  test_point_report.cpp
  test_userfunc.cpp
  test_dftxc.cpp
  test_grids.cpp
  test_integrals.cpp
  test_matrix_analysis.cpp
  test_nbo.cpp
  test_excitation.cpp
  test_excitation_analysis.cpp
  test_excitation_metrics.cpp
  test_excitation_states.cpp
  test_hole_electron.cpp
  test_excitation_tools.cpp
  test_spectrum.cpp
  test_dos.cpp
  test_polar.cpp
  test_gridproc.cpp
  test_weak.cpp
  test_fuzzy.cpp
  test_topology.cpp
  test_basin.cpp
  test_surface.cpp
  test_geometry.cpp
  test_modwfn.cpp)
target_link_libraries(openmtf_tests PRIVATE openmtf_core Catch2::Catch2WithMain)
target_include_directories(openmtf_tests PRIVATE ${PROJECT_SOURCE_DIR}/cpp/src)
target_compile_definitions(openmtf_tests PRIVATE OPENMTF_TEST_TMPDIR="${CMAKE_CURRENT_BINARY_DIR}"
  OPENMTF_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data"
  OPENMTF_EXAMPLES_DIR="${PROJECT_SOURCE_DIR}/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples")
include(Catch)
catch_discover_tests(openmtf_tests)

if(Python3_Interpreter_FOUND)
  set(OPENMTF_CTEST_PYTHONPATH "${CMAKE_BINARY_DIR}/python")
  set(OPENMTF_CTEST_CLI "$<TARGET_FILE:openmtf>")
  set(OPENMTF_CTEST_WFN "${PROJECT_SOURCE_DIR}/tests/data/minimal.wfn")

  if(OPENMTF_BUILD_PYTHON)
    add_test(NAME python.api COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_python_api.py")
    add_test(NAME python.ci_smoke COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_ci_smoke.py")
    # openmtf.viz (P7); the Matplotlib/VTK parts are skipped when those are not installed
    add_test(NAME python.viz COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_viz.py")
  endif()
  add_test(NAME ci.tools COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_ci_tools.py")
  add_test(NAME parity.guards COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_parity_guards.py")
  add_test(NAME parity.rules COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_parity_rules.py")
  add_test(NAME parity.text COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_parity_text.py")
  add_test(NAME parity.p6_rules COMMAND ${Python3_EXECUTABLE} -I "${CMAKE_CURRENT_SOURCE_DIR}/test_p6_rules.py")
  if(OPENMTF_BUILD_PYTHON)
    set_tests_properties(python.api PROPERTIES
      ENVIRONMENT "OPENMTF_PYTHONPATH=${OPENMTF_CTEST_PYTHONPATH};OPENMTF_CLI=${OPENMTF_CTEST_CLI}"
      LABELS "python")
    set_tests_properties(python.viz PROPERTIES
      ENVIRONMENT "OPENMTF_PYTHONPATH=${OPENMTF_CTEST_PYTHONPATH}"
      LABELS "python")
    set_tests_properties(python.ci_smoke PROPERTIES
      ENVIRONMENT "OPENMTF_PYTHONPATH=${OPENMTF_CTEST_PYTHONPATH};OPENMTF_CLI=${OPENMTF_CTEST_CLI};OPENMTF_TEST_WFN=${OPENMTF_CTEST_WFN}"
      LABELS "python")
  endif()
  set_tests_properties(ci.tools PROPERTIES LABELS "python")
  set_tests_properties(parity.guards parity.rules parity.text parity.p6_rules PROPERTIES LABELS "parity")
endif()
