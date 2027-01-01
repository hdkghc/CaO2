# CaO2 GTK calculator simulator
find_package(PkgConfig REQUIRED)
pkg_check_modules(GTK3 REQUIRED gtk+-3.0)

# GTK-free backend logic (also exercised by host tests and `--selftest`)
add_library(cao2_gui_backend STATIC src/backend.cpp src/schematic.cpp src/digital_schematic.cpp)
target_include_directories(cao2_gui_backend PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/RT1011/cas/include)
target_link_libraries(cao2_gui_backend PUBLIC
    cascore cao2_circuit cao2_statistics cao2_distribution cao2_plotting cao2_digital)
target_compile_options(cao2_gui_backend PRIVATE -Wall -Wextra)

add_executable(cao2-gtk-sim src/main.cpp src/schematic_view.cpp src/digital_view.cpp)
target_include_directories(cao2-gtk-sim PRIVATE
    ${GTK3_INCLUDE_DIRS}
    ${CMAKE_SOURCE_DIR}/RT1011/cas/include)
target_link_libraries(cao2-gtk-sim PRIVATE cao2_gui_backend ${GTK3_LIBRARIES})
target_link_directories(cao2-gtk-sim PRIVATE ${GTK3_LIBRARY_DIRS})
target_compile_options(cao2-gtk-sim PRIVATE ${GTK3_CFLAGS_OTHER} -Wall -Wextra)

if(CAO2_BUILD_CAS_TESTS)
    add_executable(test_gui_backend tests/test_gui_backend.cpp)
    target_link_libraries(test_gui_backend PRIVATE cao2_gui_backend)
    target_compile_options(test_gui_backend PRIVATE -Wall -Wextra)
    add_test(NAME test_gui_backend COMMAND test_gui_backend)
    add_executable(test_gui_schematic tests/test_gui_schematic.cpp)
    target_link_libraries(test_gui_schematic PRIVATE cao2_gui_backend)
    target_compile_options(test_gui_schematic PRIVATE -Wall -Wextra)
    add_test(NAME test_gui_schematic COMMAND test_gui_schematic)
    add_executable(test_gui_digital tests/test_gui_digital.cpp)
    target_link_libraries(test_gui_digital PRIVATE cao2_gui_backend)
    target_compile_options(test_gui_digital PRIVATE -Wall -Wextra)
    add_test(NAME test_gui_digital COMMAND test_gui_digital)
    add_test(NAME test_gui_selftest COMMAND cao2-gtk-sim --selftest)
endif()
