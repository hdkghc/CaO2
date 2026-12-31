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

## 构建与测试

顶层构建自动加入 `cao2_digital` 与测试 `test_digital`：

```bash
cd CaO2 && cmake -S . -B build && cmake --build build -j
ctest --test-dir build --output-on-failure
```

## 状态

- 阶段：基础数字已实现（1 个主机测试套件，随顶层 ctest 运行）
- 版权：GPLv3，hdkghc
