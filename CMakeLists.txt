# ============================================================
# CaO2 — dual-core CAS calculator (top level)
# ------------------------------------------------------------
# Three build directions, each gated by an option so a bare
# `cmake ..` only builds the host-testable compute core.
#   - CAO2_BUILD_CAS_TESTS  (default ON)  host CAS test suites
#   - CAO2_BUILD_GTK_SIM    (default OFF) GTK calculator simulator
#   - CAO2_BUILD_FIRMWARE   (default OFF) RT1011 + GD32 firmware
#   - CAO2_BUILD_SDK        (default OFF) SDK compiler + VM
# ============================================================
cmake_minimum_required(VERSION 3.13)
project(cao2 C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(CAO2_BUILD_CAS_TESTS "Build host-side CAS test suites" ON)
option(CAO2_BUILD_GTK_SIM   "Build GTK calculator simulator" OFF)
option(CAO2_BUILD_FIRMWARE  "Build RT1011 + GD32 firmware" OFF)
option(CAO2_BUILD_SDK       "Build SDK compiler and VM" OFF)

# register sub-directory tests with the top-level ctest runner
if(CAO2_BUILD_CAS_TESTS)
    enable_testing()
endif()

# all compute modules live under RT1011 (the compute core)
add_subdirectory(RT1011)

if(CAO2_BUILD_GTK_SIM)
    add_subdirectory(frontends/gtk-simulator)
endif()
if(CAO2_BUILD_FIRMWARE)
    add_subdirectory(frontends/firmware)
endif()
if(CAO2_BUILD_SDK)
    add_subdirectory(vm)
    add_subdirectory(sdk)
endif()
