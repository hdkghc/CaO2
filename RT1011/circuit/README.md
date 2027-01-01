# circuit 模块

**模拟电路**仿真模块：闭式公式 + 改进节点法（MNA）网络求解器 + **SPICE 风格网表**（`.op` / `.dc` / `.ac` / `.tran`）+ 交互式终端 CLI。纯 C++17，平台无关，GTK 模拟器与 RT1011 固件共用。基础数字电路已拆分为独立模块 [`../digital`](../digital/README.md)。

## 接口

- `include/cao2/circuit/circuit.hpp` — 公式、元件/网表结构、MNA 求解器与详细结果类型（命名空间 `cao2::circuit`）
- `include/cao2/circuit/spice.hpp` — SPICE 网表解析与运行（命名空间 `cao2::circuit::spice`）
- `tools/circuit_cli.cpp` — Linux 终端交互程序 `cao2-circuit-cli`

## 支持的器件

| 类型 | SPICE 卡 | `.model` | 说明 |
| --- | --- | --- | --- |
| 电阻 | `Rname n1 n2 R` | — | 线性 |
| 电容 | `Cname n1 n2 C` | — | DC 开路；AC `jωC`；暂态伴随模型 |
| 电感 | `Lname n1 n2 L` | — | DC 短路；AC `jωL`；暂态伴随模型 |
| 独立电压源 | `Vname n+ n- [DC] v [AC mag [phase]] [SIN(..)] [PULSE(..)]` | — | 支持 DC/AC/SIN/PULSE |
| 独立电流源 | `Iname n+ n- ...` | — | 同上 |
| VCVS / VCCS | `Ename` / `Gname` | — | 压控电压/电流源 |
| CCCS / CCVS | `Fname` / `Hname` | — | 流控源，控制源可为前向引用 |
| 二极管 | `Dname n+ n- [model]` | `d(is=.. n=..)` | Shockley，牛顿法 |
| BJT | `Qname c b e [model]` | `npn/pnp(is=.. bf=.. br=..)` | Ebers-Moll 注入模型 |
| MOSFET | `Mname d g s [bulk] model` | `nmos/pmos(vto=.. kp=.. lambda=..)` | Level-1（Shockley 沟道） |
| JFET | `Jname d g s model` | `njf/pjf(vto=.. beta=.. lambda=..)` | Shockley 结型场效应 |
| 压控开关 | `Sname n+ n- nc+ nc- model` | `sw(ron=.. roff=.. vth=.. hys=..)` | 阈值 + 可选迟滞，迭代求解状态 |
| 理想运放 | `Oname out+ out- in+ in- [gain]` | — | 高增益线性模型（默认 1e6，无饱和限幅） |

暂未实现：传输线 `T`、耦合电感/变压器 `K`、子电路 `.subckt/X`、行为源 `B`、Gummel-Poon/BSIM 高级模型、器件噪声与温度扫描。

## 求解器与完整信息输出

**求解器**

- `dcAnalyze(elements, nodeCount)` → `DcAnalysis{ok, nodeVoltages, elements}`
- `acAnalyze(elements, nodeCount, freq)` → `AcAnalysis{ok, nodeVoltages, elements}`；`acAnalyzeFromOp` 可指定 DC 工作点
- `transientSolve(elements, nodeCount, dt, steps, method)` → `TransientResult{ok, time, nodeVoltages, elementVoltages, elementCurrents}`
- `TransientSession` — 实时增量步进（见下）
- 兼容简写：`dcSolve` / `acSolve` 仍返回节点电压向量
- `thevenin(elements, nodeCount, outA, outB)` — 戴维南等效（独立源置零，保留受控源）

DC 与 AC 的每个器件都给出 `ElementState` / `AcElementState`：

- `voltage`：`V(nodeA) - V(nodeB)`
- `current`：流入 nodeA 的电流（吸收功率参考方向；电压源输出时 `current` 为负）
- `power`：吸收功率（DC 为实数，AC 为复功率 `V·conj(I)`）
- `terminalCurrents`：各端子电流：BJT 为 `[Ic, Ib, Ie]`，MOSFET/JFET 为 `[Id, Ig, Is]`，两端器件为 `[IA, IB]`

瞬态结果按时间步记录所有节点电压、器件电压与器件电流（`[element][time index]`）。

**实时增量步进（`TransientSession`）**

批量 `transientSolve` 之外，`TransientSession` 把暂态求解拆成逐拍推进，供交互式/实时使用（GTK 实时波形、固件侧动态电路模拟）：

- `configure(elements, nodeCount, dt, method)` / 构造配置，`valid()`、`dt()`、`step()`、`time()`；`reset()` 回到 t=0 零状态（保留当前元件与配置）
- `advance()` 推进一步：成功返回 true，`nodeVoltages()` / `elementStates()` 为当前步全部节点电压与器件 V/I/P/端子电流；电路奇异无解时返回 false 且**保持上一有效步**的状态
- `setElementValue(index, value)` 运行中改 R/C/L/源值；`setElement(index, e)` 整体替换元件（换波形等）。非法索引/非法值（如 `R<=0`）被拒绝且不改状态；改变元件类型会清零该器件的伴随历史
- 同步结果与 `transientSolve` 一致（相同元件、`dt`、积分方法、步号逐点相等）；`transientSolve` 本身即由该会话驱动
- 后端封装 `cao2::gui::CircuitLive`（GTK 模拟器）在其上实现 `.tran` 通道轨迹记录、实时倍速推进与状态摘要；`CircuitLive::setElementValue` / `elementState` 支持按网表元件序号在运行中改值并读取最近一步 V/I/P（GTK 电路图页的点击调参即走此接口）
- `spice::parseSpiceNumber(token, out)` 解析带工程后缀的单个数值（如 `4.7k`、`1u`、`2.2meg`，允许尾随单位字母；非法或非有限返回 false 且不修改 `out`），供界面输入框与网表共用

非线性器件（二极管/BJT/MOSFET/JFET）统一用带限步的阻尼牛顿法求解；开关状态在迭代中根据控制电压翻转；AC 分析在工作点对非线性器件做小信号线性化。

**约定与公式**

- 电压源 `V(a)-V(b)=value`；电流源向 nodeA 注入 `value`、从 nodeB 流出
- VCVS / 运放：`V(a)-V(b) = value*(V(ctrlA)-V(ctrlB))`
- VCCS：`a→b` 电流 `= gm*(V(ctrlA)-V(ctrlB))`；CCCS/CCVS 由 `ctrlElem` 索引控制
- 二极管/BJT/MOSFET/JFET 端子：见上表（`nodeA/nodeB/nodeC`）
- 开关：`V(ctrlA)-V(ctrlB) > vth` 时闭合（`hys > 0` 时带迟滞）
- 闭合公式：串并联等效、分压/分流、RC/RL 解析暂态、容抗/感抗/复阻抗、谐振频率、Q/阻尼比、截止频率；新增 `bjtCollectorCurrent`、`mosfetDrainCurrent`、`jfetDrainCurrent`

## SPICE 网表

```
* RC 低通滤波
V1 in 0 DC 5 AC 1
R1 in out 1k
C1 out 0 1u
.op
.ac dec 10 10 10k
.tran 50u 5m
.end
```

- 大小写不敏感；`*` 整行注释、`;` 行内注释、`+` 续行；`0` / `gnd` 为地；工程后缀 `t g meg k m u n p f`（`1k=1e3`、`1meg=1e6`、`1m=1e-3`，尾部单位字母忽略）
- 分析指令：`.op`（默认）、`.dc src start stop step`、`.ac lin|dec|oct points fstart fstop`、`.tran step stop`
- `parseNetlist(text)` → `Netlist`（`ok`/`errorLine`/`error`、`nodes`、`elements`、`findNode`/`findElement`）
- `runNetlist(net)` / `runSpice(text)` → `SpiceResult`：`op` + `opElements`、`dc`（每点含 `elements`）、`ac`（每点含 `elements` 相量）、`tran`（含器件电压/电流）

## 交互式终端 CLI（Linux）

构建后运行：

```bash
./build/RT1011/circuit/cao2-circuit-cli
```

启动后输入 `help` 查看命令，`examples` 列出 9 个内置示例（RC 低通、BJT 共射、MOSFET 共源、二极管整流、RLC 谐振、开关、运放、JFET 等），`example 1` 载入即可用 `op` / `ac` / `tran` / `dc` 或 `run` 试算。

常用查询：

- `op` 打印全部节点电压与每个器件的 V/I/P/端子电流；`v [节点]`、`i <器件>`、`p <器件>`、`terms <器件>`、`kcl`
- `dc <源> <起> <止> <步>`；`dcelem <器件>` 查看扫值对应的 V/I/P
- `ac <lin|dec|oct> <点> <f1> <f2>`；`acnode <节点>`、`acelem <器件>`
- `tran <步长> <停止>`；`tnode <节点> [条数]`、`telem <器件> [条数]`
- `export [op|dc|ac|tran] <文件.csv>` 导出全部节点与器件数据（CSV）
- `load <文件>` / `paste` 载入自己的 SPICE 网表；`netlist` / `list` 查看摘要

## 构建与测试

```bash
cd CaO2 && cmake -S . -B build && cmake --build build -j
ctest --test-dir build --output-on-failure
```

- `tests/test_circuit_analog.cpp` — 公式、DC/AC/暂态 MNA、戴维南、受控源、二极管非线性与整流
- `tests/test_circuit_spice.cpp` — 网表解析/后缀/续行/错误行号、`.op/.dc/.ac/.tran`、SIN/PULSE、E/G/F/H、`.model` 与二极管
- `tests/test_circuit_devices.cpp` — 全量 V/I/P/端子电流信息、BJT/MOSFET/JFET/开关/运放、SPICE 新卡与模型校验
- `tests/test_circuit_realtime.cpp` — 增量步进 `TransientSession`：与批量结果逐点一致（RC/RL/二极管整流，梯形与后向欧拉）、运行中改值/换元件、复位、奇异电路保持上一有效步
- `test_circuit_cli` — 交互 CLI 冒烟测试（载入示例、op、导出 CSV）

## 状态

- 阶段：模拟器件（线性 + 非线性 + 开关 + 运放）、SPICE 网表、完整 V/I/P 信息输出、实时增量步进 `TransientSession` 与交互 CLI 已实现（5 个测试，随顶层 ctest 运行）
- 版权：GPLv3，hdkghc

## 波形扩展（v0.5）

- 独立源除 `SIN` / `PULSE` / `DC` / `AC` 外，新增 `PWL(t1 v1 t2 v2 ...)`（分段线性，端点外钳位）与 `EXP(v1 v2 td1 tau1 td2 tau2)`；`sourceValueAt(element, t)` 公开供外部查询。
- 解析时 PWL 点对按时间升序排序，少于两点或缺值对报带行号的错误。

## 性能（v0.5）

- `ElementState::terminalCurrents` 改为内联定长容器 `TerminalCurrents`（最多 3 端子），消除每个工作点/扫描点每个器件的堆分配。
- 稠密 MNA 矩阵改为行主序扁平存储 `DenseMatrix<T>`：每次求解一次分配，消除逐行 vector 分配。
- `.dc` 扫描原地修改受扫源，不再每点复制整个器件表。
- 5 万点二极管直流扫描：耗时 3.72 s → 0.42 s，峰值 RSS 24.7 MB → 20.2 MB（主机 Release 构建）。
