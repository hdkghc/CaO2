# CaO2 — 双核全功能 CAS 图形计算器

CaO2 (Calcium Dioxide) 是双核异构架构的高性能图形计算器：把**人机交互**与**符号计算**在物理层面隔离。

- **控制核**：GD32F303VGT6 — UI 渲染、键盘扫描、传感器、外设、电源管理。
- **计算核**：MIMXRT1011 — AST 解析与全部计算模块。
- **目标**：Maxima 级 CAS + 实机计算器该有的功能（科学/统计/分布/绘图/电路…），跑在目标硬件上。

## 目录导航

| 路径 | 内容 |
|---|---|
| [AGENTS.md](AGENTS.md) | **开发指令**：架构、状态、约定、构建、优先级（先读这个） |
| [hardware/](hardware/README.md) | KiCad 硬件工程：原理图、引脚映射、PCB 规范 |
| [RT1011/](RT1011/README.md) | 计算核：所有计算模块 |
| [RT1011/cas/](RT1011/cas/README.md) | CAS 符号计算引擎（19 个测试套件） |
| [RT1011/statistics/](RT1011/statistics/README.md) | 统计：描述统计/分位数/回归/直方图（1 个测试套件） |
| [RT1011/distribution/](RT1011/distribution/README.md) | 概率分布：pdf/cdf/分位数 + 采样（1 个测试套件） |
| [RT1011/plotting/](RT1011/plotting/README.md) | 绘图：表达式求值/函数/参数/极坐标采样 + 刻度/像素映射（1 个测试套件） |
| [RT1011/circuit/](RT1011/circuit/README.md) | 模拟电路：公式 + MNA + SPICE 网表 + BJT/MOSFET/JFET/开关/运放 + 实时增量步进 + 交互 CLI（5 个测试） |
| [RT1011/digital/](RT1011/digital/README.md) | 基础数字电路：门/加法器/MUX/触发器/QM 最小化 + 组件级仿真器 DigitalSim（1 个测试套件） |
| [GD32/](GD32/README.md) | 控制核固件（待开发） |
| [GD32/vm/](GD32/vm/README.md) | GD32 侧 ASM 翻译执行器（VM）+ 指令集规范 |
| [sdk/](sdk/README.md) | 复杂程序 SDK：**仅接口契约，不实现/不可链接** |
| [spec/](spec/README.md) | 扩展 ADC/IIC 描述规范（用户提供中） |
| [frontends/gtk-simulator/](frontends/gtk-simulator/README.md) | GTK 图形化模拟器 |
| [frontends/firmware/](frontends/firmware/) | 双核烧录固件 + 交互式烧录 |

## 快速构建

```bash
./build.sh                 # 交互菜单：配置/构建/连续测试/全新目录构建/运行 CLI 与 GUI
./build.sh all             # 构建 + 5 轮 ctest
./build.sh fresh           # 全新目录构建 + 5 轮 ctest
./build.sh --help          # 全部子命令与环境变量
```

也可直接使用 CMake：

```bash
mkdir build && cd build
cmake ..                                        # 默认：计算核心 + 28 主机测试（GTK 开启后 32）
cmake -DCAO2_BUILD_GTK_SIM=ON ..                 # GTK 图形化模拟器
cmake -DCAO2_BUILD_FIRMWARE=ON ..                # RT1011 + GD32 固件（需各自 SDK）
cmake -DCAO2_BUILD_VM_TOOLS=ON ..                 # GD32 ASM VM 的 host 验证工具
```

详见 [AGENTS.md](AGENTS.md) 第 5 节。

## 两种程序执行模型

- **简单计算**：类 Maxima 表达式 → CAS Parser→simplify（硬件侧直接组装 AST）
- **复杂程序**：调用 SDK 接口（仅声明）→ 编译成 ASM → **GD32 固件里的 VM 翻译执行**
  - SDK 不提供实现、不可链接；宿主函数由 GD32 侧 VM 在 `CALL` 时解析

## 版权

Copyright (C) 2026 hdkghc — GPLv3，所有源文件保留原始版权头。
