# CaO2 ASM VM
add_library(cao2_vm STATIC src/vm.cpp)
target_include_directories(cao2_vm PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_vm PRIVATE -Wall -Wextra)

# VM self-test / demo host binary
add_executable(vm-demo src/demo.cpp)
target_link_libraries(vm-demo PRIVATE cao2_vm)
