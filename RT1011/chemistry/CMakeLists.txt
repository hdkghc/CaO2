# chemistry compute module
add_library(cao2_chemistry STATIC src/chemistry.cpp)
target_include_directories(cao2_chemistry PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_chemistry PRIVATE -Wall -Wextra)
