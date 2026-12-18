# CaO2 SDK compiler + end-to-end demo
add_library(cao2_sdk STATIC src/compiler.cpp)
target_include_directories(cao2_sdk PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cao2_sdk PUBLIC cao2_vm)
target_compile_options(cao2_sdk PRIVATE -Wall -Wextra)

add_executable(sdk-demo src/demo.cpp)
target_link_libraries(sdk-demo PRIVATE cao2_sdk)
