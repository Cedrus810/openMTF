# Module goes to <build>/python/openmtf/_core*.so next to a copy of __init__.py; use with
#   PYTHONPATH=<build>/python python3 -c "import openmtf"
pybind11_add_module(_core bindings.cpp)
target_link_libraries(_core PRIVATE openmtf_core)
set_target_properties(_core PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python/openmtf")
configure_file(openmtf/__init__.py "${CMAKE_BINARY_DIR}/python/openmtf/__init__.py" COPYONLY)
