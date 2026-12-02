add_executable(openmtf main.cpp)
target_link_libraries(openmtf PRIVATE openmtf_core)
target_compile_options(openmtf PRIVATE -Wall -Wextra)
