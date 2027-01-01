# circuit compute module — analog circuit simulation (MNA + SPICE netlist)
add_library(cao2_circuit STATIC
    src/circuit.cpp
    src/spice.cpp)
target_include_directories(cao2_circuit PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_circuit PRIVATE -Wall -Wextra)

# interactive host CLI (Linux terminal) for manual exploration
add_executable(cao2-circuit-cli tools/circuit_cli.cpp)
target_link_libraries(cao2-circuit-cli PRIVATE cao2_circuit)
target_compile_options(cao2-circuit-cli PRIVATE -Wall -Wextra)

# host-side test suites (registered with the top-level ctest runner)
if(CAO2_BUILD_CAS_TESTS)
    foreach(test_name test_circuit_analog test_circuit_spice test_circuit_devices test_circuit_realtime)
        if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/${test_name}.cpp)
            add_executable(${test_name} tests/${test_name}.cpp)
            target_link_libraries(${test_name} PRIVATE cao2_circuit)
            target_compile_options(${test_name} PRIVATE -Wall -Wextra)
            add_test(NAME ${test_name} COMMAND ${test_name})
        endif()
    endforeach()
    if(UNIX)
        add_test(NAME test_circuit_cli
                 COMMAND sh -c "printf 'example 1\\nop\\nexport op ${CMAKE_CURRENT_BINARY_DIR}/cli_op.csv\\nquit\\n' | '$<TARGET_FILE:cao2-circuit-cli>' | grep -q 'DC' && test -s '${CMAKE_CURRENT_BINARY_DIR}/cli_op.csv'")
    endif()
endif()
