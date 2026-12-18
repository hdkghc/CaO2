# GD32 ASM 翻译执行器（VM）

**本目录属于 GD32 控制核**：复杂程序编译成 ASM 后，由这里的 VM 翻译执行。

## 执行模型

- 简单计算：类 Maxima 表达式 → `RT1011/cas` 的 Parser→simplify（不走这里）
- 复杂程序：调用 `sdk/` 的硬件接口 → **`arm-none-eabi-g++ -S` 编译成 ARM Thumb-2 asm** →
  本目录的翻译执行器解释执行 → `bl cao2_*` 分派到 SDK 硬件接口实现。
  - 规格（团队实现指令）：[ARM_VM_SPEC.md](ARM_VM_SPEC.md)
  - SDK 是纯接口、不可链接（`../../sdk/`）；宿主函数由翻译器在 `bl` 时解析

## 组成

| 文件 | 作用 | 状态 |
|---|---|---|
| `ARM_VM_SPEC.md` | **g++→asm→翻译执行 主路径规格**（团队实现指令） | 规格已写 |
| `ASM_SPEC.md` | 自定义栈式 ASM（轻量路径）+ `CALL func_id` 分派表 | 已实现 |
| `include/cao2/vm/vm.hpp` | 栈式 VM 汇编器与 API | 已实现 |
| `src/vm.cpp` | 栈式 VM 汇编器+解释器（栈深64/槽32） | 已实现 |
| `src/demo.cpp` | 栈式 VM host 验证（`3+4=7`） | 已实现 |
| `tools/sdk2asm.cpp` | 轻量路径：表达式→栈式 ASM 文本 | 已实现 |
| `arm_vm.cpp/.hpp` | ARM Thumb-2 翻译执行器 | **待团队实现**（按 ARM_VM_SPEC.md） |

## 构建与运行（host 验证）

```bash
cmake -DCAO2_BUILD_VM_TOOLS=ON ..
cmake --build . -j1 --target vm-demo sdk2asm
./GD32/vm/vm-demo                 # 输出 VM result: 7
./GD32/vm/sdk2asm "1+2*3"         # 输出 ASM 文本
```

固件方向 `CAO2_BUILD_FIRMWARE=ON` 时，`cao2_vm` 自动链接进 GD32 固件，
主循环把 ASM 程序喂给 `cao2::vm::execute()`。

## 状态
- 栈式 VM 轻量路径：已实现可运行
- ARM Thumb-2 主路径：**规格已写（ARM_VM_SPEC.md），实现交团队**
- 待团队实现：arm_vm.cpp/.hpp、bl 分派到 SDK 硬件接口、__aeabi_* 软浮点辅助、固件主循环

版权：GPLv3，hdkghc
