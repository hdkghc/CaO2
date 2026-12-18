# CaO2 — 双核全功能 CAS 图形计算器

CaO2 (Calcium Dioxide) 是双核异构架构的高性能图形计算器：把**人机交互**与**符号计算**在物理层面隔离。

- **控制核**：GD32F303VGT6 — UI 渲染、键盘扫描、传感器、外设、电源管理。
- **计算核**：MIMXRT1011 — AST 解析与全部计算模块。
- **目标**：Maxima 级 CAS + 实机计算器该有的功能（科学/统计/分布/化学/绘图/电路…），跑在目标硬件上。

## 目录导航

| 路径 | 内容 |
|---|---|
| [AGENTS.md](AGENTS.md) | **开发指令**：架构、状态、约定、构建、优先级（先读这个） |
| [hardware/](hardware/README.md) | KiCad 硬件工程：原理图、引脚映射、PCB 规范 |
| [RT1011/](RT1011/README.md) | 计算核：所有计算模块 |
| [RT1011/cas/](RT1011/cas/README.md) | CAS 符号计算引擎（14 个测试套件） |
| [GD32/](GD32/README.md) | 控制核固件（待开发） |
| [vm/](vm/README.md) | ASM 指令集 + 栈式 VM（翻译执行） |
| [sdk/](sdk/README.md) | 复杂程序 SDK：源码 → ASM 编译器 |
| [spec/](spec/README.md) | 扩展 ADC/IIC 描述规范（用户提供中） |
| [frontends/gtk-simulator/](frontends/gtk-simulator/README.md) | GTK 图形化模拟器 |
| [frontends/firmware/](frontends/firmware/) | 双核烧录固件 + 交互式烧录 |

## 三个编译方向

```bash
mkdir build && cd build
cmake ..                                        # 默认：计算核心 + 14 主机测试
cmake -DCAO2_BUILD_GTK_SIM=ON ..                 # GTK 图形化模拟器
cmake -DCAO2_BUILD_FIRMWARE=ON ..                # RT1011 + GD32 固件（需 SDK）
cmake -DCAO2_BUILD_SDK=ON ..                     # SDK 编译器 + VM
```

详见 [AGENTS.md](AGENTS.md) 第 5 节。

## 两种程序执行模型

- **简单计算**：类 Maxima 表达式 → CAS Parser→simplify（硬件侧直接组装 AST）
- **复杂程序**：SDK 源码 → 编译器 → ASM → VM 翻译执行

## 版权

Copyright (C) 2026 hdkghc — GPLv3，所有源文件保留原始版权头。
