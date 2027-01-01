# RT1011 — 计算核 (Compute Core)

CaO2 双核图形计算器的**符号计算核**。MIMXRT1011 专职处理 AST 解析与数学运算，
与负责 UI/键盘的 GD32 控制核通过 EXMC↔FlexIO 高速并口交换 AST 数据。

硬件设计见 [`../hardware/README.md`](../hardware/README.md)，
原理图在 [`../hardware/CaO2/rt1011.kicad_sch`](../hardware/CaO2/rt1011.kicad_sch)。

## 目录结构

```
RT1011/
├── README.md  本文件：计算核总览
├── cas/         CAS 符号计算引擎（详见 cas/README.md）
│   ├── CMakeLists.txt
│   ├── include/cas/   公共头文件
│   ├── src/           引擎实现
│   └── tests/         主机侧测试套件（ctest）
├── statistics/  统计（描述统计/回归/直方图，详见 statistics/README.md）
├── distribution/ 概率分布（pdf/cdf/分位数 + 采样，详见 distribution/README.md）
├── plotting/    绘图（表达式求值/采样/刻度/像素映射，详见 plotting/README.md）
├── circuit/     模拟电路模块（公式 + MNA + SPICE 网表 + 全器件 + CLI，详见 circuit/README.md）
└── digital/     基础数字电路模块（门/加法器/触发器/QM 最小化，详见 digital/README.md）
```

## 硬件约束（来自硬件设计）

| 资源 | 规格 | 软件含义 |
|---|---|---|
| 程序存储 | W25Q128JVS 16MB QSPI | 代码 XIP，热点函数可复制到 32KB ITCM |
| 运行内存 | APS6404L 8MB QSPI PSRAM | AST 节点池、BigInt 工作区放这里（无 DQS，速率受限） |
| 片内 SRAM | 128KB | 栈、DMA、显示缓冲；不要放节点池 |
| 双核总线 | EXMC ↔ FlexIO，20 线 | 16 位数据 + 3 控制 + 1 地址，吞吐 AST |

## 快速开始

```bash
cd cas
mkdir build && cd build
cmake .. && cmake --build . -j1 && ctest
```

主机侧 32 个测试套件（CAS 19 + circuit 5 + digital 1 + statistics 1 + distribution 1 + plotting 1 + GUI 后端 1 + GUI 电路图 1 + GUI 数字电路 1 + GUI 自检 1，需 `-DCAO2_BUILD_GTK_SIM=ON`）覆盖大整数、化简、微积分、方程、矩阵、图论、数论、
极限、ODE、内存守护、SPICE 电路仿真、二极管非线性、基础数字电路、统计回归、概率分布与绘图采样等；目标平台部署说明见 `cas/README.md`。

## 设计约定

- C++17，GPLv3，所有源文件保留原始版权头（作者 hdkghc）。
- 内存优先于时间优化：目标 128KB SRAM + 8MB PSRAM。
- AST 节点用固定池（`CAS_POOL_SIZE`），耗尽回退到 PSRAM 堆；
  初始化时通过 `ExptreePool::setBacking()` 绑定板级分配器。
- 文本 parser 只是辅助路径；硬件侧直接组装 AST 调用引擎 API。
