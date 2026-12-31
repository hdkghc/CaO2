# circuit 模块

**模拟电路**仿真模块：闭式公式 + 改进节点法（MNA）网络求解器 + **SPICE 风格网表**（`.op` / `.dc` / `.ac` / `.tran`，受控源与二极管）。纯 C++17，平台无关，GTK 模拟器与 RT1011 固件共用。基础数字电路已拆分为独立模块 [`../digital`](../digital/README.md)。

## 接口

- `include/cao2/circuit/circuit.hpp` — 公式、元件/网表结构与 MNA 求解器（命名空间 `cao2::circuit`）
- `include/cao2/circuit/spice.hpp` — SPICE 网表解析与运行（命名空间 `cao2::circuit::spice`）

## 模拟电路（circuit.hpp）

**闭式公式**

- 串并联等效：`seriesResistance` / `parallelResistance` / `seriesCapacitance` / `parallelCapacitance` / `seriesInductance` / `parallelInductance`
- 分压/分流/功率/有效值：`voltageDivider`、`currentDivider`、`dcPower`、`rmsFromPeak`
- 一阶暂态解析式：`rcStep`、`rcDischarge`、`rlStep`、`rlDecay`、`rcTimeConstant`、`rlTimeConstant`
- 交流/阻抗/RLC：`capacitiveReactance`、`inductiveReactance`、`impedance`、`impedancePhaseDeg`、`impedanceComplex`、`resonantFrequency`、`seriesRlcDampingRatio`、`seriesRlcQuality`、`parallelRlcQuality`、`cutoffFrequencyRC`、`cutoffFrequencyRL`
- 二极管：`diodeCurrent`、`diodeConductance`（Shockley 模型，Vt = 25.852 mV @300K）

**网络级求解器（改进节点法 MNA）**

节点 `1..nodeCount`，节点 `0` 为参考地。元件用工厂函数组装：`resistor`、`capacitor`、`inductor`、`voltageSource`、`currentSource`、`vcvs`、`vccs`、`cccs`、`ccvs`、`diode`。

- `dcSolve(elements, nodeCount)` — 直流工作点：电容开路、电感短路，支持独立源、E/G/F/H 四类受控源；二极管用阻尼牛顿法求解
- `acSolve(elements, nodeCount, freq)` — 正弦稳态相量（复数节点电压，支持源相位 `phaseDeg`）；二极管需先线性化（`acSolve` 不接受 `Diode` 元件）
- `transientSolve(elements, nodeCount, dt, steps, method)` — 线性/二极管电路暂态，零初始状态，后向欧拉/梯形法；独立源按 `Waveform`（`Dc` / `Sine` / `Pulse`）逐时步取值，二极管每步牛顿迭代
- `thevenin(elements, nodeCount, outA, outB)` — 戴维南等效（独立源置零，保留受控源）

约定：电压源 `V(a)-V(b)=value`；电流源向 nodeA 注入 `value`、从 nodeB 流出；VCVS `V(a)-V(b)=value*(V(ctrlA)-V(ctrlB))`；VCCS 电流 `a→b = value*(V(ctrlA)-V(ctrlB))`；CCCS/CCVS 由 `ctrlElem`（受控电压源在 `elements` 中的下标）的支路电流控制；二极管阳极为 `nodeA`、阴极为 `nodeB`，参数 `diodeIs`/`diodeN`。非法或奇异返回空向量 / `ok=false`。

## SPICE 风格网表（spice.hpp）

```
* RC 低通滤波
V1 in 0 DC 5
R1 in out 1k
C1 out 0 1u
.op
.end
```

- 大小写不敏感；`*` 整行注释、`;` 行内注释、`+` 续行；`0` / `gnd` 为地；工程后缀 `t g meg k m u n p f`（`1k=1e3`、`1meg=1e6`、`1m=1e-3`，尾部单位字母忽略）
- 元件卡：
  - `Rname n1 n2 value`、`Cname n1 n2 value`、`Lname n1 n2 value`
  - `Vname/I name n+ n- [DC] value [AC mag [phase]] [SIN(vo va freq)] [PULSE(v1 v2 td tr tf pw per)]`
  - `Ename n+ n- nc+ nc- gain`（VCVS）、`Gname n+ n- nc+ nc- gm`（VCCS）
  - `Fname n+ n- Vname gain`（CCCS）、`Hname n+ n- Vname rm`（CCVS，支持前向引用）
  - `Dname n+ n- [model]`（二极管）
- 模型：`.model name d(is=... n=...)`
- 分析指令：
  - `.op`（无任何分析指令时默认执行）
  - `.dc src start stop step`（扫描独立源 DC 值）
  - `.ac lin|dec|oct points fstart fstop`（频域扫描，二极管在 DC 工作点线性化）
  - `.tran step stop`（梯形法瞬态）
- 解析：`parseNetlist(text)` → `Netlist`（`ok`/`errorLine`/`error`、`nodes`、`elements`、`findNode`/`findElement`）
- 运行：`runNetlist(net)` / `runSpice(text)` → `SpiceResult`（`op`、`dc`、`ac`、`tran`）

## 构建与测试

顶层构建自动加入 `cao2_circuit` 与两个测试套件：

```bash
cd CaO2 && cmake -S . -B build && cmake --build build -j
ctest --test-dir build --output-on-failure
```

- `tests/test_circuit_analog.cpp` — 公式、DC/AC/暂态 MNA、戴维南、受控源、二极管非线性与整流
- `tests/test_circuit_spice.cpp` — 网表解析/后缀/续行/错误行号、`.op/.dc/.ac/.tran`、SIN/PULSE、E/G/F/H、`.model` 与二极管

## 状态

- 阶段：模拟 + SPICE 网表已实现（2 个主机测试套件，随顶层 ctest 运行）
- 版权：GPLv3，hdkghc
