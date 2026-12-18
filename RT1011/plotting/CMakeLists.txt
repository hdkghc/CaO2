# plotting compute module
add_library(cao2_plotting STATIC src/plotting.cpp)
target_include_directories(cao2_plotting PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_plotting PRIVATE -Wall -Wextra)
