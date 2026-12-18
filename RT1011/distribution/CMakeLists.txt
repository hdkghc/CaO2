# distribution compute module
add_library(cao2_distribution STATIC src/distribution.cpp)
target_include_directories(cao2_distribution PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_distribution PRIVATE -Wall -Wextra)
