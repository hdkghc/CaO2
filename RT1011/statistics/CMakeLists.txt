# statistics compute module — descriptive statistics, regression, histograms
add_library(cao2_statistics STATIC src/statistics.cpp)
target_include_directories(cao2_statistics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cao2_statistics PUBLIC cao2_distribution)
target_compile_options(cao2_statistics PRIVATE -Wall -Wextra)

if(CAO2_BUILD_CAS_TESTS AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_statistics.cpp)
    add_executable(test_statistics tests/test_statistics.cpp)
    target_link_libraries(test_statistics PRIVATE cao2_statistics)
    target_compile_options(test_statistics PRIVATE -Wall -Wextra)
    add_test(NAME test_statistics COMMAND test_statistics)
endif()
