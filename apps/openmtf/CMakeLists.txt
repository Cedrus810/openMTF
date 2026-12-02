add_executable(openmtf main.cpp)
target_link_libraries(openmtf PRIVATE openmtf_core)
target_compile_options(openmtf PRIVATE -Wall -Wextra)
target_include_directories(openmtf PRIVATE ${PROJECT_SOURCE_DIR}/cpp/src)  # internal fortran_fmt.hpp
