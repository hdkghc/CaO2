# CaO2 项目指令 (AGENTS.md)

> 本文件是 CaO2 仓库的**开发指令**，供 AI 助手与开发者遵循。
> 硬件细节见 [hardware/README.md](hardware/README.md)，
> 计算核总览见 [RT1011/README.md](RT1011/README.md)，
> CAS 引擎手册见 [RT1011/cas/README.md](RT1011/cas/README.md)。

## 0. 项目目标

完成一台 **RT1011 + GD32F303 双核的全功能 CAS 计算器**：把符号计算能力做到
Maxima 级，同时真正跑在目标硬件上（MIMXRT1011 计算核 + GD32F303 控制核）。
"全功能"指覆盖Maxima 的核心能力（代数、微积分、方程、矩阵、数论、图论、
极限、ODE、级数、假设系统等），而非仅文本 parser。

## 1. 架构（动手前必须理解）

| 角色 | 芯片 | 职责 |
|---|---|---|
| 控制核 | GD32F303VGT6 | UI 渲染、键盘扫描、传感器、外设、电源管理 |
| 计算核 | MIMXRT1011 | AST 解析与符号计算，专职数学运算 |

**双核通信**（硬件已定义，软件协议待建）：
- 高速并口 EXMC(GD32) ↔ FlexIO(RT1011)：20 线 = 16 数据 + 3 控制 + 1 地址，用于吞吐 AST
- SPI0：4 线，短指令与心跳
- 双向硬中断 INTGD / INTMX

**RT1011 存储**：W25Q128JVS 16MB QSPI Flash（代码 XIP）、APS6404L 8MB QSPI PSRAM（无 DQS，速率受限）。
**片内 SRAM 仅 128KB**：留给栈/DMA/显示缓冲，不要放 AST 节点池。

## 2. 仓库结构

```
CaO2/
├── AGENTS.md              本文件：开发指令
├── README.md              项目门面与导航
├── hardware/              KiCad 硬件工程（原理图完成，PCB 布局进行中）
│   └── CaO2/              主工程 + 各子图（Power/GD32/RT1011/Keypad...）
├── RT1011/                计算核
│   ├── README.md          计算核总览
│   └── cas/               CAS 符号计算引擎（C++17 静态库 + 主机测试）
│       ├── CMakeLists.txt
│       ├── include/cas/   公共头文件
│       ├── src/           实现
│       └── tests/         14 个 ctest 套件
└── GD32/                  控制核固件（目前仅 README.md，待开发）
```

## 3. 当前状态（诚实标注，避免误判进度）

| 模块 | 状态 | 说明 |
|---|---|---|
| hardware | 原理图层完成 | KiCad 10；PCB 布局与 EXMC 高速总线布线进行中 |
| RT1011/cas | 可用，测试全过 | 14/14 套件；主机侧构建验证通过 |
| GD32 固件 | **空白** | 仅 README.md，需从零搭建 |
| 双核通信协议 | **未定义** | AST 序列化/分帧/握手/中断语义需设计 |
| RT1011 板级集成 | **未做** | 节点池尚未绑定 PSRAM 分配器；无裸机启动代码 |

CAS 引擎已覆盖：BigInt/Rational、化简/展开、微分/积分、方程求解、复数、
向量/矩阵、图论（邻接矩阵）、数论、极限、ODE、Taylor、inf/NaN、Sturm 链/实根隔离。
详见 `RT1011/cas/README.md` 路线图。

## 4. 开发约定（硬性规则）

1. **版权**：C++17；所有源文件保留 GPLv3 版权头，作者 hdkghc。
2. **内存优先于时间**：目标 128KB SRAM + 8MB PSRAM。任何优化先降内存/分配，再谈速度。
3. **AST 所有权**：严格单树所有权，变换一律 clone，`freeTree` 递归归还；禁止节点共享。
4. **硬件侧直接组装 AST**：文本 parser 只是辅助/调试路径，不是主入口。不要在 parser 别名上做无意义工作。
5. **图用稠密矩阵存储**（`vector<vector<Rational>>`），不要用 AST 节点模拟图。
6. **池大小**：`CAS_POOL_SIZE` 编译期可配（默认 4096，固件用 8192）；节点池经 `ExptreePool::setBacking()` 路由到 PSRAM。
7. **测试门槛**：任何修改后必须全新构建并 `ctest` 全过（当前 14/14），且 `test_memory` 的池占用归零；不达标不提交。
8. **提交纪律**：`build/` 已被 .gitignore 忽略，不要提交构建产物；
   `hardware/CaO2/` 下 `Flori-KiCad-Library/`、`devices/`、`fp-lib-table` 是既有未跟踪文件，与软件任务无关，不要随意提交或删除。
9. **先读再改**：修改某模块前先读其头文件契约与现有测试，理解所有权约定后再动手。

## 5. 构建与测试

```bash
# CAS 引擎（主机）
cd RT1011/cas && mkdir build && cd build
cmake .. && cmake --build . -j1 && ctest --output-on-failure

# 固件集成配置（不编主机测试、放大节点池）
cmake -DCAS_BUILD_TESTS=OFF -DCAS_POOL_SIZE=8192 ..
```

## 6. 下一步优先级

**P0 — 让双核跑起来**
- GD32 固件骨架：时钟、EXMC、SPI0、中断、TFT/键盘驱动
- 双核通信协议：AST 序列化格式、分帧、握手、超时重传、INTGD/INTMX 语义
- RT1011 裸机集成：启动代码、PSRAM 分配器绑定、CAS 引擎接入

**P1 — LMCAS 功能对齐**（CAS 内核缺口）
- Sturm 已完成；还需：Sylvester 结式、Gröbner 基（多元消元）、Hensel 提升、
  Berlekamp 因式分解、区间算术、假设系统（context/inference/query）、
  不等式求解、复分析/留数、向量微积分、矩阵分解（LU/QR/Cholesky）、
  数值积分、级数引擎、matcher/transform_engine

**P2 — 体验层**
- LaTeX 输出（衔接 ClassWiz 字体渲染）、精度/舍入模式、用户可配置化简规则

**P3 — 已知技术债**
- `BigInt::divmod` 在 >64bit 分母边界有溢出 bug（Newton 迭代因此曾段错，已暂移除）；
  修好后可恢复数值求根
- 三角/双曲化简进阶（folding identities、毕达哥拉斯结构）

## 7. 决策记录

- 项目从 `~/project/cas` 迁入 `RT1011/cas`，旧目录已删除（提交 `c2a47e1`）。
- 目标芯片与总线引脚映射以 `hardware/README.md` 为准；软件约定不得与之冲突。
- 文本语法层做"顶层求值"与"化简时保留符号"分离：ODE 求解期间用 `PreserveDiffGuard` 保护 diff 节点。
