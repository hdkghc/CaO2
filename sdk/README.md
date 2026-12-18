# 复杂程序 SDK

复杂程序路径：**SDK 源码 → 编译器 → ASM → VM 翻译执行**（见 `../vm/`）。

简单计算不经 SDK：类 Maxima 表达式直接走 `RT1011/cas` 的 Parser→simplify。

## 组成
- `include/cao2/sdk/sdk.hpp` — SDK API
- `src/compiler.cpp` — 表达式编译器骨架（递归下降 → 后序 ASM）
- `src/demo.cpp` — 端到端演示：`1+2*3` → ASM → VM → 7

## 构建与运行
```bash
cmake -DCAO2_BUILD_SDK=ON ..
cmake --build . -j1 --target sdk-demo
./sdk/sdk-demo
```

## 状态
- 阶段：骨架（算术表达式可编译并在 VM 上执行）
- 待补：变量/函数/控制流、SDK 完整语法、与硬件描述文件（ADC/IIC）的绑定

版权：GPLv3，hdkghc
