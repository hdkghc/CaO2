# distribution compute module — pdf/cdf/quantile and random sampling
add_library(cao2_distribution STATIC src/distribution.cpp)
target_include_directories(cao2_distribution PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_distribution PRIVATE -Wall -Wextra)

if(CAO2_BUILD_CAS_TESTS AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_distribution.cpp)
    add_executable(test_distribution tests/test_distribution.cpp)
    target_link_libraries(test_distribution PRIVATE cao2_distribution)
    target_compile_options(test_distribution PRIVATE -Wall -Wextra)
    add_test(NAME test_distribution COMMAND test_distribution)
endif()
