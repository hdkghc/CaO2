# GD32 ASM 翻译执行器（VM）

**本目录属于 GD32 控制核**：复杂程序编译成 ASM 后，由这里的 VM 翻译执行。

## 执行模型

- 简单计算：类 Maxima 表达式 → `RT1011/cas` 的 Parser→simplify（不走这里）
- 复杂程序：程序调用 `sdk/` 声明的宿主函数 → 编译成 ASM → **本 VM 翻译执行**
  - SDK 是纯接口、不可链接（`../sdk/` 相对此处的路径是 `../../sdk/`）
  - SDK 宿主调用在 VM 的 `CALL func_id` 时由 GD32 解析

## 组成

| 文件 | 作用 |
|---|---|
| `ASM_SPEC.md` | 栈式 ASM 指令集规范（草案 v0.1）+ `CALL func_id` 分派表 |
| `include/cao2/vm/vm.hpp` | 汇编器与 VM API |
| `src/vm.cpp` | 汇编器 + 解释器（栈深 64、槽 32，固定容量，适配 MCU） |
| `src/demo.cpp` | host 验证程序（`3+4=7`） |
| `tools/sdk2asm.cpp` | GD32 侧 host 工具：SDK 表达式 → ASM 文本 |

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
- 阶段：骨架（指令集 + 汇编器 + 解释器可运行）
- 待补：标签/绝对跳转解析、完整 CALL 函数表对接各计算模块与 SDK 宿主函数

版权：GPLv3，hdkghc
