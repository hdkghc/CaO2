# CaO2 / RT1011 — CAS 符号计算引擎

> 本目录是 [CaO2 双核图形计算器](../../README.md) 的**计算核（RT1011）**软件部分，
> 硬件设计见 [hardware](../../hardware/README.md)，计算核总览见 [RT1011](../README.md)。

基于 calculator 项目 CAS 内核的全面改进版，目标是逐步达到 Maxima 级的符号计算能力，
同时保持可在 MIMXRT1011 + 128KB SRAM + 8MB PSRAM 上运行。

Copyright (C) 2026 hdkghc — GPLv3，所有文件保留原始版权头。

## 相比 calculator CAS 的核心改进

| 模块 | 原设计 | 本设计 |
|---|---|---|
| BigInt | BCD（每字节 2 位十进制），除法靠移位+反复减法，O(q·n²) | **32-bit 二进制 limb**（Knuth D 除法 / Hacker's Delight divmnu），乘法 schoolbook，GCD 用快速欧几里得 |
| 节点池 | 64 节点静态池 | **4096 节点可配置池**（编译期 `CAS_POOL_SIZE`），耗尽后自动堆回退；池底层数据块经 `ExptreePool::setBacking()` 可整体路由到 **PSRAM** |
| 所有权 | 节点可同时出现在多棵树（double-free 风险） | **严格单树所有权**：变换一律 clone（池分配廉价），`freeTree` 递归归还 |
| 表达式 | `/` 直接保留、NEG 语义含糊 | `a/b → a·b⁻¹` 归一化，乘除统一收集系数/指数，负指数自动落分母 |
| 化简 | 规则分散 | 遍历次序固定的后序化简：常数折叠 → 同类项合并 → 指数合并 → 恒等式 → 平方因子提取（`sqrt(999) → 3*sqrt(111)`） |
| 项排序 | 无 | **x 的次数降序 + 字典序**（Maxima 风格 `x^3/3+3*x^2/2+x`） |
| 展平 | 递归 | **迭代式展平**（10 万项的链不爆栈）；展开逐因子合并，中间项数保持多项式级 |
| 功能 | 化简/展开 | + 微分、符号积分（部分分式/换元/分部）、方程求解、多项式 GCD |

## 目录结构

```
cas/
  CMakeLists.txt      构建脚本（自动发现 src/ 与 tests/；可关测试用于固件集成）
  include/cas/
    bigint.hpp        二进制 limb 大整数（含 inf/NaN 计算器语义）
    rational.hpp      精确有理数
    exptree.hpp       AST 节点 + 节点池
    parser.hpp        中缀递归下降解析器（隐式乘法、小数→精确分数）
    printer.hpp       优先级感知的 infix 打印
    simplify.hpp      化简驱动
    expand.hpp        多项式展开
    poly.hpp          稠密多项式：四则/GCD/导数/整系数化/线性方程组
    calculus.hpp      微分 + 积分引擎
    solver.hpp        方程求解
    matrix.hpp        向量/矩阵求值
    complex.hpp       复数与混合类型提升
    graph.hpp         图论（邻接矩阵存储）
    numbertheory.hpp  数论
    limit.hpp         极限
    analysis.hpp      Sturm 链 / 实根隔离
    ode.hpp           常微分方程
    eval.hpp          变量替换 / Taylor
    evalfunc.hpp      顶层计算器函数接线
    trig.hpp          三角精确值
  src/                对应实现（新增模块自动纳入构建）
  tests/              14 个主机侧测试套件（ctest）
```

## 当前已验证能力

- 解析/打印往返，隐式乘法（`2x` → `2*x`），`0.5 → 1/2`
- 化简：`x²/x → x`、`2x+3x → 5*x`、`sin(0) → 0`、`sqrt(999) → 3*sqrt(111)`、`sqrt(2)^2 → 2`
- 展开：`(x+1)^20` 一线成功（二项式系数正确）
- 微分：乘除/链式法则/`e^x`、`ln`、`sqrt`、`atan` 等
- 积分：多项式、线性替换（`sin(2x)`）、u-换元（`x*exp(x^2)`）、分部（`x*ln(x)`、`x*exp(x)`、`x*sin(x)`）、
  **有理函数部分分式（含重根）**、`1/(x^2+1) → atan(x)`
- 求解：线性、二次（有理根 + 根式根）、三次/四次有理根定理
- 大数：`500^500`（1350 位）精确输出、大数 GCD
- 压力：10 万项链式求和化简稳定（池耗尽→PSRAM 堆回退）

## 构建

```bash
# 主机（14 个测试套件）
cd cas && mkdir build && cd build
cmake .. && cmake --build . -j1 && ctest

# RT1011 固件集成 (arm-none-eabi-gcc + MCUXpresso SDK)
#   cmake -DCMAKE_TOOLCHAIN_FILE=<sdk>/tools/cmake_toolchain_files/armgcc.cmake \
#         -DCAS_BUILD_TESTS=OFF -DCAS_POOL_SIZE=8192 ..
#   CAS_POOL_SIZE=8192 约 1MB，放 PSRAM；主机默认 4096
```

## MCU 内存画像（优化后）

| 项目 | 优化前 | 优化后 |
|---|---|---|
| 节点池启动堆分配 | 4097 次 | **0 次** |
| `(x+1)^20` 求值堆分配 | 4166 次 | **25 次** |
| `expand((x+y)^12)` 堆分配 | 16478 次 | **5513 次**（单项式快速路径） |
| `sizeof(BigInt)` | 32 B | 32 B（但小值不再碰堆） |
| `sizeof(Exptree)` | 128 B | 128 B（4096 节点 = 512 KB，放 PSRAM） |

关键改动：
- **BigInt 小值内联**：limb 前两位放在对象内（≤64 bit 不碰堆），超出才落堆。
  节点池预建 4096 个节点时，每个节点原本都要一次堆分配（`Rational()` 的
  `BigInt(1)`），现在为零。
- **化简器结构化哈希**：like-term 合并的 key 从 `printTree` 字符串改为
  `treeHash`（64 位 FNV 风格）+ `sameTree` 校验，省掉每项一次字符串分配。
- **所有权审计**：`substVar` 的替换节点、`integrateTerm` 的只读入参、
  负指数规则里的 exp 节点——三处曾泄漏，已修并由 `test_memory` 常驻守护。

## RT1011 + 8MB PSRAM 部署方案

1. **代码**：XIP 于外部 QSPI Flash（当前 calculator 固件 .text 336KB，本库核心约 100~200KB，
   余量充足）；热点函数可复制到 ITCM（`m_qacode` 32KB）。
2. **堆**：重写 newlib `_sbrk` 将 malloc 堆整体放到 PSRAM（FlexSPI 映射区），或
   `ExptreePool::setBacking(psram_malloc, psram_free)` 只让节点池走 PSRAM。
   BigInt 的 `std::vector` 同样落在 PSRAM 堆。
3. **预算**（8MB PSRAM）：
   - 节点池 8192 节点 ≈ 1MB
   - BigInt 工作区：多项式 GCD/部分分式峰值 < 100KB
   - 余量 6MB+ 可支撑后续模块（Gröbner、矩阵引擎）
4. **片内 128KB SRAM**：留给栈（建议 16KB，化简递归深度可控）、DMA、显示缓冲。

## 通往 Maxima 全功能的路线图

- [x] 精确有理数算术、化简、展开
- [x] 微分
- [x] 积分：多项式 / 有理函数 / 表驱动 / 换元 / 分部
- [x] 线性/二次/有理根方程
- [x] 复数与混合类型提升链（实→虚→矢→矩）：`complex(re,im)`、字面量 `i`、
      conj/realpart/imagpart/abs、复数四则与整数幂、`complex(0,1)→i`；
      混合运算自动提升：实+复→复、复×矢→按元素、实+矩→广播、矢+矩→按行广播
- [x] 向量/矩阵：list 字面量、`matrix(...)`、`det`（Bareiss）、`invert`（Gauss-Jordan）、
      `transpose`、`adjoint`、`rank`、`ident`、`dot`（内积/矩阵乘）、`cross`、`norm`、
      `angle`、2x2 `eigenvals`（根式/复数根）；标量×矩阵、矩阵+矩阵按元素求值
- [x] 二次不可约因子的一般部分分式（`1/(x^2+2x+5)`、混合线性+二次极点、重根×二次）
- [x] Sturm 链 / 实根隔离：`sturm(p,x)`、`realroots(p,x[,digits])`（精确有理区间）
- [ ] 多项式：Sylvester 结式、factor 高次不可约
- [ ] 三角/双曲化简引擎进阶（folding identities、Fourier 结构、毕达哥拉斯恒等式）
- [x] 特征值（2x2/3x3：Faddeev–LeVerrier 特征多项式 + 整数根扫描 + 二次公式）与 eigenvecs（有理特征值零空间基）
- [x] 三角精确值：pi 十二分格表（sin/cos/tan）+ 奇偶对称折叠
- [x] Taylor/Maclaurin：taylor(f,x,a,n)（重复求导 + 精确求值）
- [x] 无穷与 NaN：`inf`/`-inf`/`nan`/`%inf` 字面量，1/0→inf、inf-inf→nan、
      inf*0→nan、inf^0→1；打印为 `inf`/`-inf`/`nan`
- [x] 极限：`lim(f,x,a)`、`lim(f,x,a,"+"/"-")` 单侧、`lim(f,x,inf)`/`-inf`；
      有理函数按因子定理展开（0/0 约分、极点阶数判定、奇偶阶双侧不存在→nan）、
      指数/对数/幂函数的渐近、L'Hôpital 兜底
- [x] 数论：isprime（Miller-Rabin）、factor（试除+Pollard rho）、gcd/lcm、
      modinv、modpow、totient、mobius、divisors、divisorsum、legendre、jacobi、
      fibonacci、lucas、nextprime、prevprime、primroot、binomial、iroots

- [x] ODE：一阶线性（积分因子）/可分离（隐式通解），二阶常系数（特征方程 +
      待定系数特解：多项式/指数/三角/共振提升）；`dsolve(eq, y, x)`
- [x] 图论（邻接矩阵表示，顶点 0 基）：`graph(n,edges,weights?)` 构图（多重边
      累加）、`graphBfs`/`graphDfs`、`graphComponents`、`graphDegrees`、
      `graphDijkstra`/`graphFloyd`/`graphDiameter`、`graphMst`/`graphMstWeight`
      （Kruskal）、`graphSpanTrees`（Kirchhoff 矩阵树）、`laplacian`、
      `graphIsTree`、`graphBipartite`（二染色）；染色问题：`graphColor`（贪心）、
      `graphChromatic`（精确色数，回溯）、`graphChromPoly`（色多项式，
      Whitney 子集展开）、`graphEdgeColor`（贪心边染色）
- [ ] 多变量：Gröbner 基（Buchberger，字典序消元）
- [ ] 显示层：LaTeX 输出（衔接 ClassWiz 字体渲染）
