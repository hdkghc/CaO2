# GD32 control-core firmware skeleton
# Requires the GD32 SDK (CMSIS + standard peripheral lib) + toolchain file.
# The ASM translation engine (VM) is a GD32 component and is linked here.
add_library(cao2-fw-gd32-stub INTERFACE)
target_link_libraries(cao2-fw-gd32-stub INTERFACE cao2_vm)
# TODO: add_executable(cao2-gd32.elf main.cpp tft.c keypad.c exmc.c ...) with SDK
#       — main loop feeds ASM programs to cao2::vm::execute()
