# RT1011 compute-core firmware skeleton
# Requires MCUXpresso SDK + startup/linker files to produce a flashable image.
add_library(cao2-fw-rt1011-stub INTERFACE)
target_link_libraries(cao2-fw-rt1011-stub INTERFACE cascore
    cao2_statistics cao2_distribution cao2_chemistry cao2_plotting cao2_circuit)
# TODO: add_executable(cao2-rt1011.elf main.cpp board.c ...) with SDK toolchain
