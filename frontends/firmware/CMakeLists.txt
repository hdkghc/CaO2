# CaO2 dual-core firmware (RT1011 + GD32)
# ------------------------------------------------------------
# Real builds require the MCUXpresso SDK (RT1011) and GD32 SDK
# with their toolchain files. This file defines the target layout;
# point CMAKE_TOOLCHAIN_FILE at the matching SDK toolchain.
#
#   cmake -DCAO2_BUILD_FIRMWARE=ON \
#         -DCMAKE_TOOLCHAIN_FILE=<rt1011-sdk>/armgcc.cmake ..
#
# Firmware consumes the platform-independent compute libraries
# from RT1011/ (cascore, cao2_*), never the host tests.
cmake_minimum_required(VERSION 3.13)

# Each core is a separate executable linked against the compute core.
add_subdirectory(rt1011)
add_subdirectory(gd32)
