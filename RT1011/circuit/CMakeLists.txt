# circuit compute module
add_library(cao2_circuit STATIC src/circuit.cpp)
target_include_directories(cao2_circuit PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_circuit PRIVATE -Wall -Wextra)
