# ASM 虚拟机（翻译执行）

复杂程序路径的核心：SDK 源码 → 编译器 → ASM → **VM 翻译执行**。

简单计算（类 Maxima 表达式）不走这里，直接由 `RT1011/cas` 的 Parser→simplify 求值。

## 组成
- `ASM_SPEC.md` — 栈式 ASM 指令集规范（草案 v0.1）
- `include/cao2/vm/vm.hpp` — 汇编器与 VM API
- `src/vm.cpp` — 汇编器 + 解释器（栈深 64、槽 32，固定容量，适配 MCU）
- `src/demo.cpp` — 可运行的自测程序（`3+4=7`）

## 构建与运行
```bash
cmake -DCAO2_BUILD_SDK=ON ..
cmake --build . -j1 --target vm-demo
./vm/vm-demo     # 输出 VM result: 7
```

## 状态
- 阶段：骨架（指令集 + 汇编器 + 解释器可运行）
- 待补：标签/绝对跳转解析、完整 CALL 函数表对接各计算模块、SDK 编译器产物接入

版权：GPLv3，hdkghc
