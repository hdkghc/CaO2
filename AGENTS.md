# CaO2 项目指令 (AGENTS.md)

> 本文件是 CaO2 仓库的**开发指令**，供 AI 助手与开发者遵循。动手前先读它。
> 硬件见 [hardware/README.md](hardware/README.md)，计算核见 [RT1011/README.md](RT1011/README.md)，
> CAS 手册见 [RT1011/cas/README.md](RT1011/cas/README.md)。

## 0. 项目目标

完成一台 **RT1011 + GD32F303 双核的全功能 CAS 计算器**：符号计算能力对齐 Maxima，
同时具备实机计算器该有的功能（科学计算、统计、分布、绘图、电路模拟等），
真正跑在目标硬件上。功能"现有的要有，没有的也尽量有"，用户会持续补充。

## 1. 架构（动手前必须理解）

| 角色 | 芯片 | 职责 |
|---|---|---|
| 控制核 | GD32F303VGT6 | UI 渲染、键盘扫描、传感器、外设、电源管理 |
| 计算核 | MIMXRT1011 | AST 解析与全部计算模块，专职数学运算 |

**双核通信**（硬件已定义，软件协议待建）：
- EXMC(GD32) ↔ FlexIO(RT1011)：20 线 = 16 数据 + 3 控制 + 1 地址，吞吐 AST
- SPI0：4 线，短指令与心跳；双向硬中断 INTGD / INTMX

**RT1011 存储**：W25Q128JVS 16MB QSPI Flash（代码 XIP）、APS6404L 8MB QSPI PSRAM（无 DQS）。
**片内 SRAM 仅 128KB**：留给栈/DMA/显示缓冲，不放 AST 节点池。

## 2. 仓库结构

```
CaO2/
├── AGENTS.md / README.md     指令与门面
├── CMakeLists.txt            顶层构建：4 个 option 控制编译方向
├── RT1011/                   计算核（所有计算模块，平台无关 C++）
│   ├── cas/                  CAS 符号计算引擎（cascore + 19 测试）
│   ├── statistics/           统计（描述统计/分位数/回归/直方图/箱线图/相关矩阵/假设检验/置信区间，1 测试）
│   ├── distribution/         概率分布（22 族 pdf/cdf/分位数/矩 + 统一分派 + 采样 + 参数估计，1 测试）
│   ├── plotting/             绘图（表达式求值/采样/刻度/像素映射/数值微积分/求根/SVG，1 测试）
│   ├── circuit/              电路模拟（MNA + SPICE 网表 + BJT/MOSFET/JFET/开关/运放 + PWL/EXP + 实时步进 TransientSession + CLI，5 测试）
│   └── digital/              基础数字电路（门/算术/编码/计数器/触发器/QM/门级网表仿真 + 组件级三值逻辑仿真器 DigitalSim，1 测试）
├── GD32/                     控制核
│   └── vm/                   ASM 指令集 + 栈式 VM（翻译执行，GD32 固件组件）
├── sdk/                      复杂程序 SDK：**仅接口契约，无实现、不可链接**
├── spec/                     扩展 ADC/IIC 描述规范（用户后续提供）
├── frontends/
│   ├── gtk-simulator/        GTK 图形化模拟器（编译方向 1）
│   └── firmware/             双核烧录固件（编译方向 2）
│       ├── rt1011/  gd32/  flash-tool/
└── hardware/                 KiCad 硬件工程
```

## 3. 当前状态（诚实标注）

| 模块 | 状态 | 说明 |
|---|---|---|
| hardware | 原理图层完成 | KiCad 10；PCB 布局与 EXMC 布线进行中 |
| RT1011/cas | 可用，测试全过 | 19/19 套件 |
| RT1011/circuit | 可用，测试全过 | 5/5 套件：公式 + MNA DC/AC/暂态/戴维南 + SPICE 网表（R/C/L/V/I/E/G/F/H/D/Q/M/J/S/O，`.op/.dc/.ac/.tran`）+ 全量 V/I/P 信息 + 实时增量步进 `TransientSession`（逐拍推进/运行中改元件/复位）+ Linux 交互 CLI `cao2-circuit-cli` |
| RT1011/digital | 可用，测试全过 | 1/1 套件：逻辑门/真值表、加法器、MUX/DEMUX/译码、锁存/触发器、QM 最小化 + 组件级事件驱动仿真器 `DigitalSim`（三值逻辑、单位延迟门、开关/时钟源、上升沿 D 触发器、LED，tick/settle/定时） |
| RT1011/statistics | 可用，测试全过 | 1/1 套件：均值/方差/分位数/IQR/偏度峰度、协方差/相关系数/Spearman、线性/多项式/指数/幂回归、直方图/频数表、滑动平均/秩/Z 分数 |
| RT1011/distribution | 可用，测试全过 | 1/1 套件：正态/均匀/指数/二项/泊松/几何/负二项/超几何/伽马/卡方/t/F/对数正态/Logistic/Beta 的 pdf/pmf/cdf/分位数 + 固定种子采样 |
| RT1011/plotting | 可用，测试全过 | 1/1 套件：自包含表达式编译器（隐式乘法/常用函数）、函数/参数/极坐标采样、NaN 断点、autoFit、nice 刻度、像素映射 |
| GTK 模拟器 | 可运行 | 八页签：CAS / 绘图(Cairo+SVG导出) / 电路 SPICE（批量网表 + 实时步进波形：播放/暂停/继续/单步/重置/倍速/通道切换/运行中调参 R·C·L·直流源并标记改动时刻） / 电路图（Falstad 风格交互式原理图编辑 + 实时动画：网格画布/元件库/画线/拖拽/旋转/删除/示例 RC·CMOS 门混合·BJT 门混合；门芯片与模拟元件同图：非/与/或/与非/或非/异或/同或门及 5 种时序 IC（SR 锁存器/D 锁存器/D 触发器/JK 触发器/T 触发器，矩形 IC 符号、时钟三角标记、Q̄ 上划线）可添加/拖拽/删除，每门可选理想门（Vdd/Vth/Ron/Roff）/CMOS 级（Vto/Kp，默认 kp=10m）/BJT 级（Rb/Rc/β）并选中调参，展开为开关/MOS/BJT 子电路与模拟器件混合瞬态求解；时序 IC 由对应模型的门子电路组合（SR 交叉耦合或非、D 锁存器=INV+4 NAND、D 触发器=主从 D 锁存器+47pF 存储电容、JK=D 逻辑+主从、T=JK(J=K=T)），1MΩ 偏置定义上电 Q=1；示例含 D 触发器混合，门按输出电平着色；导线按节点电压着色、节点电压标签、元件/门端子与导线橙色电流点；选中显示 V/I/P，运行中改值立即生效，循环播放） / 数字电路（KiCad Eeschema 风格：元件库放置影子 + R 旋转、点击起终点折线画线（T 形结点/交叉不连通）、拖拽/删除、点击开关切 0/1；三值逻辑事件驱动仿真（`DigitalSim`，1 红/0 蓝/悬空灰），晶体时钟/D 触发器/单位延迟、LED 点亮、底部时序图；运行/暂停/单拍/重置/速度/示例半加器与二分频） / 统计 / 概率分布 / 数字逻辑；`--selftest` 无头自检；`--capture PNG [--tab N] [--live-seconds S] [--demo N] [--step N] [--tune i:v] [--gate i:model] [--gate-param name=value] [--channel N] [--speed N]` 离屏截图（Wayland 实测通过，`--tab 3` 电路图、`--tab 4` 数字电路） |
| 固件（RT1011/GD32） | 骨架 | 需各自 SDK + 启动代码；flash-tool 待实现 |
| GD32/vm（栈式路径） | 已实现 | 自定义栈式 ASM，`1+2*3 → ASM → VM → 7` 已验证 |
| GD32/vm（ARM 路径） | **规格已写，待团队实现** | `ARM_VM_SPEC.md`：g++→Thumb-2 asm→翻译执行 |
| sdk | 接口契约 | 仅头文件、不可链接；`bl cao2_*` 由 ARM 翻译器分派 |
| spec ADC/IIC | 占位 | 等用户提供规范 |
| 双核通信协议 | 未定义 | AST 序列化/分帧/握手/中断语义待设计 |

## 4. 开发约定（硬性规则）

1. **版权**：C++17；所有源文件保留 GPLv3 版权头，作者 hdkghc。
2. **内存优先于时间**：目标 128KB SRAM + 8MB PSRAM，先降内存/分配再谈速度。
3. **AST 所有权**：严格单树所有权，变换一律 clone，`freeTree` 递归归还；禁止节点共享。
4. **双执行模型**：
   - 简单计算：类 Maxima 表达式 → CAS Parser→simplify（主路径，硬件侧直接组装 AST）
   - 复杂程序：C/C++ 调用 SDK 硬件接口 → **`arm-none-eabi-g++ -S -O0 -mcpu=cortex-m7 -mthumb`
     编译成 ARM Thumb-2 asm** → **GD32 固件里的翻译执行器执行**（规格 `GD32/vm/ARM_VM_SPEC.md`）
   - SDK（`sdk/`）**只给接口不给实现、不可链接**：全是 `extern "C"` 声明（保证 asm 符号名干净），
     `bl cao2_*` 由翻译器分派到 GD32 侧硬件实现。不要给 SDK 加 .cpp 或库目标。
   - 翻译执行器的实现由团队按规格完成（本仓库只写规格，不放实现）。
   不要把文本 parser 当主入口；不要在 parser 别名上做无意义工作。
5. **图用稠密矩阵存储**（`vector<vector<Rational>>`），不要用 AST 节点模拟图。
6. **计算模块平台无关**：放 `RT1011/` 各子目录，GTK 与固件共用同一套代码。
7. **池大小**：`CAS_POOL_SIZE` 编译期可配（默认 4096，固件 8192）；经 `ExptreePool::setBacking()` 路由 PSRAM。
8. **测试门槛**：修改后必须顶层全新构建 + `ctest` 全过（当前 32/32：CAS 19 + circuit 5 + digital 1 + statistics 1 + distribution 1 + plotting 1 + GUI 后端 1 + GUI 电路图 1 + GUI 数字电路 1 + GUI 自检 1），`test_memory` 池归零；不达标不提交。
9. **提交纪律**：`build*` 目录已被 .gitignore 忽略，不提交构建产物；
   `hardware/CaO2/` 下 `Flori-KiCad-Library/`、`devices/`、`fp-lib-table` 是既有未跟踪文件，与软件无关，勿动。
10. **先读再改**：改模块前先读其头文件契约与现有测试。

## 5. 构建与测试（3 个方向）

```bash
./build.sh                 # 交互菜单；./build.sh all = 构建 + 5 轮测试；fresh = 全新目录
mkdir build && cd build
cmake ..                                   # 默认：计算核心 + 28 主机测试（GTK 开启后 32）
cmake --build . -j1 && ctest --output-on-failure

# 方向 1：GTK 图形化模拟器
cmake -DCAO2_BUILD_GTK_SIM=ON .. && cmake --build . -j1 --target cao2-gtk-sim

# 方向 2：双核固件（需 SDK toolchain）
cmake -DCAO2_BUILD_FIRMWARE=ON -DCAO2_BUILD_CAS_TESTS=OFF -DCAS_POOL_SIZE=8192 .. \
      -DCMAKE_TOOLCHAIN_FILE=<sdk>/armgcc.cmake

# 方向 3（附加）：GD32 ASM VM 的 host 验证工具（SDK 本身不可构建）
cmake -DCAO2_BUILD_VM_TOOLS=ON .. && cmake --build . -j1 --target vm-demo sdk2asm
./GD32/vm/vm-demo              # VM result: 7
./GD32/vm/sdk2asm "1+2*3"      # 输出 ASM
```

## 6. 下一步优先级

**P0 — 让双核跑起来**
- GD32 固件：时钟、EXMC、SPI0、中断、TFT/键盘驱动；RT1011 裸机启动 + PSRAM 绑定
- 双核通信协议：AST 序列化/分帧/握手/超时重传/中断语义
- 交互式烧录工具（`frontends/firmware/flash-tool/`）
- **ARM 翻译执行器（团队）**：按 `GD32/vm/ARM_VM_SPEC.md` 实现 g++→Thumb-2 asm→执行，
  `bl cao2_*` 分派到 SDK 硬件接口；SDK 接口在 GD32 侧填入真实实现

**P1 — 补齐计算器功能**（用户持续补充）
- statistics / distribution / plotting 已从骨架补全为完整模块（描述统计+回归+直方图；
  15 类分布 pdf/cdf/分位数 + 采样；自包含表达式求值 + 函数/参数/极坐标采样 + 刻度 + 像素映射）。
  circuit 后续扩展（`.subckt`、传输线/耦合电感等）、digital 门级网表仿真；
  化学模块已按用户要求移除（原目录与引用一并删除）
- CAS 对齐 LMCAS：Sylvester 结式、Gröbner 基、Hensel 提升、Berlekamp、区间算术、
  假设系统、不等式求解、复分析/留数、向量微积分、矩阵分解、数值积分、级数引擎

**P2 — 体验层**：LaTeX 输出、精度/舍入、GTK UI 皮肤复刻真机按键

**P3 — 技术债**：`BigInt::divmod` >64bit 分母溢出（Newton 曾因此段错，已暂移除）；
三角/双曲化简进阶

## 7. 决策记录

- 项目从 `~/project/cas` 迁入 `RT1011/cas`（提交 `c2a47e1`）；旧目录已删除。
- 计算部分按功能拆为多模块，全部放 `RT1011/` 下作为平台无关代码（本轮）。
- 化学模块移除（用户要求），模块列表与构建引用同步清理。
- 编译提供 GTK 模拟器、双核固件两方向；GD32 ASM VM 的 host 工具为附加路径（本轮）。
- 默认构建类型 Release（未指定 `CMAKE_BUILD_TYPE` 时）；可选 `-DCAO2_ENABLE_LTO=ON` 开启 LTO。
- 性能基线（主机，5 万点二极管 `.dc` 扫描）：RSS 24.7 MB → 20.2 MB，耗时 3.72 s → 0.42 s；29 套测试 2.44 s → 0.65 s。空间手段：`ElementState` 端子电流改内联定长（消除每点每器件堆分配）、plotting 表达式节点 32→24 B、电路稠密矩阵改扁平单分配；时间手段：默认 -O3、牛顿求解去行向量分配、`.dc` 原地扫描。
- **SDK 只给接口、不给实现、不可链接**；ASM 翻译执行放在 GD32 固件（GD32/vm/），
  由 VM 在 `CALL func_id` 时解析 SDK 宿主函数（用户澄清）。
- ODE 求解期间用 `PreserveDiffGuard` 保护 diff 节点，分离顶层求值与化简符号。
- 目标芯片与引脚映射以 `hardware/README.md` 为准。
