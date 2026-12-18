# ============================================================
# GD32 ASM translation engine (VM)
# ------------------------------------------------------------
# The VM that translates/executes CaO2 ASM lives in the GD32
# control core. The two host binaries here are build/verification
# tools only (they exercise the same VM source on the host).
#
# NOTE: the ARM Thumb-2 translator for arm-none-eabi-g++ -S output
# is specified in ARM_VM_SPEC.md; its implementation is left to the
# team. Do not add a library target until that implementation exists.
# ============================================================

# core interpreter (custom stack ASM) — linked into the GD32 firmware
add_library(cao2_vm STATIC src/vm.cpp)
target_include_directories(cao2_vm PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(cao2_vm PRIVATE -Wall -Wextra)

# host tool: compile SDK program source -> ASM text
add_executable(sdk2asm tools/sdk2asm.cpp)
target_compile_options(sdk2asm PRIVATE -Wall -Wextra)

# host verification: assemble + run a small ASM program
add_executable(vm-demo src/demo.cpp)
target_link_libraries(vm-demo PRIVATE cao2_vm)
