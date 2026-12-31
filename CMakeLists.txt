# ============================================================
# CaO2 — dual-core CAS calculator (top level)
# ------------------------------------------------------------
# Build directions, each gated by an option so a bare `cmake ..`
# only builds the host-testable compute core.
#   - CAO2_BUILD_CAS_TESTS  (default ON)  host CAS test suites
#   - CAO2_BUILD_GTK_SIM    (default OFF) GTK calculator simulator
#   - CAO2_BUILD_FIRMWARE   (default OFF) RT1011 + GD32 firmware
#   - CAO2_BUILD_VM_TOOLS   (default OFF) host tools for GD32 ASM VM
#
# NOTE: the SDK (sdk/) is interface-only and has NO build target by
# design — it cannot be linked. The ASM VM lives in GD32/vm/.
# ============================================================
cmake_minimum_required(VERSION 3.13)
project(cao2 C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Default to an optimised build when no build type is given: the compute
# modules are numerical and run 5-10x faster at -O3 than unoptimised.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(CAO2_ENABLE_LTO "Enable interprocedural optimisation (LTO)" OFF)
if(CAO2_ENABLE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT CAO2_IPO_OK OUTPUT CAO2_IPO_MSG)
    if(CAO2_IPO_OK)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
    else()
        message(WARNING "LTO not supported: ${CAO2_IPO_MSG}")
    endif()
endif()

option(CAO2_BUILD_CAS_TESTS "Build host-side CAS test suites" ON)
option(CAO2_BUILD_GTK_SIM   "Build GTK calculator simulator" OFF)
option(CAO2_BUILD_FIRMWARE  "Build RT1011 + GD32 firmware" OFF)
option(CAO2_BUILD_VM_TOOLS  "Build host tools for the GD32 ASM VM" OFF)

# register sub-directory tests with the top-level ctest runner
if(CAO2_BUILD_CAS_TESTS)
    enable_testing()
endif()

# all compute modules live under RT1011 (the compute core)
add_subdirectory(RT1011)

if(CAO2_BUILD_GTK_SIM)
    add_subdirectory(frontends/gtk-simulator)
endif()
if(CAO2_BUILD_FIRMWARE OR CAO2_BUILD_VM_TOOLS)
    # VM is a GD32 component; built for firmware or for host verification
    add_subdirectory(GD32/vm)
endif()
if(CAO2_BUILD_FIRMWARE)
    add_subdirectory(frontends/firmware)
endif()
