# plotting compute module — expression evaluation, sampling, view layout
add_library(cao2_plotting STATIC src/plotting.cpp)
target_include_directories(cao2_plotting PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_plotting PRIVATE -Wall -Wextra)

if(CAO2_BUILD_CAS_TESTS AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_plotting.cpp)
    add_executable(test_plotting tests/test_plotting.cpp)
    target_link_libraries(test_plotting PRIVATE cao2_plotting)
    target_compile_options(test_plotting PRIVATE -Wall -Wextra)
    add_test(NAME test_plotting COMMAND test_plotting)
endif()
