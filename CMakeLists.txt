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
