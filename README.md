# CaO2 — 双核全功能 CAS 图形计算器

CaO2 (Calcium Dioxide) 是一台双核异构架构的高性能图形计算器：把**人机交互**与**符号计算**在物理层面彻底隔离。

- **控制核**：GD32F303VGT6 — UI 渲染、键盘扫描、传感器、外设、电源管理。
- **计算核**：MIMXRT1011 — AST 解析与符号计算，专职数学运算。
- **目标**：Maxima 级全功能 CAS，真正跑在目标硬件上。

## 目录导航

| 路径 | 内容 |
|---|---|
| [AGENTS.md](AGENTS.md) | **开发指令**：架构、状态、约定、构建、下一步优先级（先读这个） |
| [hardware/](hardware/README.md) | KiCad 硬件工程：原理图、引脚映射、PCB 设计规范 |
| [RT1011/](RT1011/README.md) | 计算核总览 |
| [RT1011/cas/](RT1011/cas/README.md) | CAS 符号计算引擎手册（C++17，14 个测试套件） |
| [GD32/](GD32/README.md) | 控制核固件（待开发） |

## 快速开始（CAS 引擎）

```bash
cd RT1011/cas && mkdir build && cd build
cmake .. && cmake --build . -j1 && ctest --output-on-failure
```

固件集成用 `-DCAS_BUILD_TESTS=OFF -DCAS_POOL_SIZE=8192`，详见 [AGENTS.md](AGENTS.md)。

## 版权

Copyright (C) 2026 hdkghc — GPLv3，所有源文件保留原始版权头。
