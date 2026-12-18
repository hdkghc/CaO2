# statistics compute module
add_library(cao2_statistics STATIC src/statistics.cpp)
target_include_directories(cao2_statistics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_statistics PRIVATE -Wall -Wextra)
