# CaO2 GTK calculator simulator
find_package(PkgConfig REQUIRED)
pkg_check_modules(GTK3 REQUIRED gtk+-3.0)

add_executable(cao2-gtk-sim src/main.cpp)
target_include_directories(cao2-gtk-sim PRIVATE
    ${GTK3_INCLUDE_DIRS}
    ${CMAKE_SOURCE_DIR}/RT1011/cas/include)
target_link_libraries(cao2-gtk-sim PRIVATE cascore ${GTK3_LIBRARIES})
target_link_directories(cao2-gtk-sim PRIVATE ${GTK3_LIBRARY_DIRS})
target_compile_options(cao2-gtk-sim PRIVATE ${GTK3_CFLAGS_OTHER})
