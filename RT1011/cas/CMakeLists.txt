# ============================================================
# CaO2 / RT1011 — CAS compute core
# ------------------------------------------------------------
# Pure C++17 symbolic engine that runs on the MIMXRT1011 compute
# core of the CaO2 dual-core calculator. Host tests live here too;
# set CAS_BUILD_TESTS=OFF when vendoring into the firmware build.
# ============================================================
cmake_minimum_required(VERSION 3.13)
project(cao2_rt1011_cas C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(CAS_BUILD_TESTS "Build host-side CAS test suites" ON)

# ------------------------------------------------------------
# Core library — every translation unit under src/ is part of the
# engine, so new modules are picked up without editing this file.
# ------------------------------------------------------------
file(GLOB CAS_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)
add_library(cascore STATIC ${CAS_SOURCES})
target_include_directories(cascore PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cascore PRIVATE -Wall -Wextra)

# Pool-size tunables for the RT1011 target; documented here so the
# firmware build can override them from the command line.
#   -DCAS_POOL_SIZE=8192   (8192 AST nodes ~1 MB, routed to PSRAM)
if(NOT DEFINED CAS_POOL_SIZE)
    set(CAS_POOL_SIZE 4096)
endif()
target_compile_definitions(cascore PUBLIC CAS_POOL_SIZE=${CAS_POOL_SIZE})

# ------------------------------------------------------------
# Host tests
# ------------------------------------------------------------
if(CAS_BUILD_TESTS)
    enable_testing()

    # Pool introspection helper for the leak diagnostics.
    add_library(caspooltools STATIC tests/_leakdump.cpp)
    target_link_libraries(caspooltools PRIVATE cascore)

    file(GLOB CAS_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_*.cpp)
    foreach(test_src ${CAS_TESTS})
        get_filename_component(t ${test_src} NAME_WE)
        add_executable(${t} ${test_src})
        target_link_libraries(${t} PRIVATE cascore)
        if(t STREQUAL "test_leaktmp")
            target_link_libraries(${t} PRIVATE caspooltools)
        endif()
        add_test(NAME ${t} COMMAND ${t})
    endforeach()
endif()

# ============================================================
# RT1011 cross-build notes (arm-none-eabi-gcc):
#   cmake -DCMAKE_TOOLCHAIN_FILE=<sdk>/armgcc.cmake \
#         -DCAS_BUILD_TESTS=OFF -DCAS_POOL_SIZE=8192 ..
#   Route the pool backing store to the 8 MB PSRAM heap with
#   ExptreePool::setBacking() before the first g_pool() use, or by
#   overriding global operator new.
# ============================================================
