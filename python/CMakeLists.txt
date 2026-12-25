# Module goes to <build>/python/openmtf/_core*.so next to a copy of __init__.py; use with
#   PYTHONPATH=<build>/python python3 -c "import openmtf"
pybind11_add_module(_core bindings.cpp)
target_link_libraries(_core PRIVATE openmtf_core)
set_target_properties(_core PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python/openmtf")
configure_file(openmtf/__init__.py "${CMAKE_BINARY_DIR}/python/openmtf/__init__.py" COPYONLY)
# openmtf.viz (P7): pure Python, copied next to the module; re-copied when a file changes
file(GLOB OPENMTF_VIZ_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/openmtf/viz/*.py")
foreach(src IN LISTS OPENMTF_VIZ_SOURCES)
  get_filename_component(name "${src}" NAME)
  configure_file("${src}" "${CMAKE_BINARY_DIR}/python/openmtf/viz/${name}" COPYONLY)
endforeach()

# Python wheel/component install. With `cmake --install --prefix <site-packages>`
# this creates <site-packages>/openmtf; scikit-build-core installs it at the wheel root.
install(TARGETS _core LIBRARY DESTINATION openmtf COMPONENT python)
install(FILES "${CMAKE_BINARY_DIR}/python/openmtf/__init__.py" DESTINATION openmtf COMPONENT python)
foreach(src IN LISTS OPENMTF_VIZ_SOURCES)
  install(FILES "${src}" DESTINATION openmtf/viz COMPONENT python)
endforeach()
