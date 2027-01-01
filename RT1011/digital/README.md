# digital 模块

基础数字电路模块（独立于 circuit 模拟模块）：逻辑门、真值表、组合逻辑单元、锁存器/触发器、布尔最小化。纯 C++17，平台无关，GTK 模拟器与 RT1011 固件共用。

## 接口

`include/cao2/digital/digital.hpp` — 命名空间 `cao2::digital`

**逻辑门与真值表**

- `evalGate(Gate, inputs)`：AND / OR / NOT / NAND / NOR / XOR / XNOR，支持多输入
- `truthTable(Gate, inputCount)`：计数顺序、输入 MSB 在前，每行为 `[in0, ..., in(n-1), out]`

**组合单元**（位向量 MSB 在前）

- `halfAdder` / `fullAdder`：返回 `{sum, carry}`
- `addBinary(a, b, carryIn)`：多位二进制加法，结果宽 `max(|a|,|b|)+1`
- `mux(data, select)`、`demux(input, select)`、`decoder(value, bits)`

**时序单元**

- `srLatchNor(set, reset, prev)`：交叉耦合 NOR 锁存（S=R=1 时两输出为 0）
- `dLatch(d, enable, prev)`：门控 D 锁存
- `clockD` / `clockJK` / `clockT`：上升沿触发器（`FlipFlop{q, qbar, lastClock}`）

**布尔最小化**

- `minimizeSop(nVars, minterms, dontCares)`：Quine–McCluskey，1~8 变量
- `sopToString(terms, nVars)`：`A'B + AC` 形式；常量真为 `1`、假为 `0`

**算术与编码**

- `binaryToGray` / `grayToBinary`：二进制与格雷码互转（MSB 在前）
- `fullSubtractor`：`{difference, borrowOut}`；`subtractBinary`：`{借位, 差位...}`
- `multiplyBinary`：无符号乘法，位宽 `|a|+|b|`；`compareBinary`：`{大于, 等于, 小于}`
- `priorityEncoder`：`requests[0]` 优先级最高，返回 `[valid, 编码位...]`
- `bcdToSevenSeg` / `sevenSegToBcd`：七段数码管（共阴/共阳）

**计数器与移位寄存器**

- `clockShift(ShiftRegister, serialIn, clock)`：上升沿串入并出移位，MSB 先移出
- `clockCounter(Counter, clock, enable, reset)`：上升沿同步复位/使能二进制加计数，自动回绕
- `bitsToInt`：MSB 在前位向量转整数（取低 31 位）

**门级网表仿真 `LogicCircuit`**

- `addGate(type, inputs, output, delay)`：构建门级连接，支持传播延迟（0 延迟即时迭代）
- `setInput` / `settle()`（零延迟组合逻辑不动点）/ `step()`（按 tick 推进并派发事件）
- `netValue` / `netValues` / `hasPendingEvents` / `time` 查询完整节点状态

**组件级仿真器 `DigitalSim`**（`include/cao2/digital/simulator.hpp`，GTK 数字电路页使用）

- 三值逻辑（-1 悬空 / 0 / 1）：AND/NAND 0 支配、OR/NOR 1 支配、XOR/XNOR/NOT 传播未知；`evalLogicDevice` / `isLogicGate` 可单独调用
- 器件 `LogicDevice`：`Switch`（`setSource` 改值）、`Clock`（每 `halfPeriod` 拍翻转、起始低）、`Not/And/Or/Nand/Nor/Xor/Xnor`（>=1 拍传输延迟）、`DFlipFlop`（输入 `{D, CLK}`、输出 `{Q, ~Q}`，上升沿触发，上电 Q=0）、`Led`（纯指示）
- `addElement(LogicElementSpec)` 校验网络索引/引脚数/延迟/初值；`reset()` 全部网络置未知、驱动源与触发器初值并稳定；`tick()` 推进 1 拍（先更新时钟边沿再按时间/序号处理到期事件）；`settle(maxEvents)` 不推进时钟相位地排空事件队列（可检测振荡反馈，超限返回 false）
- `netValue` / `time` / `pendingEventCount` 查询状态

## 构建与测试

顶层构建自动加入 `cao2_digital` 与测试 `test_digital`：

```bash
cd CaO2 && cmake -S . -B build && cmake --build build -j
ctest --test-dir build --output-on-failure
```

## 状态

- 阶段：基础数字与组件级仿真器 `DigitalSim` 已实现（1 个主机测试套件，随顶层 ctest 运行）
- 版权：GPLv3，hdkghc
