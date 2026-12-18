# CaO2 自定义栈式 ASM 规范（草案 v0.1）

> 这是**轻量路径**：自定义栈式 ASM，便于极小解释器实现、便于从表达式直接生成。
> 真正的复杂程序走另一条主路径：调用 SDK 硬件接口 → `arm-none-eabi-g++ -S` 编译成
> **ARM Thumb-2 asm** → 由 GD32 的 ASM 翻译执行器执行，规格见 [ARM_VM_SPEC.md](ARM_VM_SPEC.md)。

本规范描述自定义栈式 ASM，由 GD32 上的 VM 翻译执行。

## 设计原则
- 定长指令：`opcode:uint8` + 可选立即数（小端）
- 操作数栈：深度上限 64（编译期可配）
- 无寄存器；局部变量用槽（slot）
- 计算核调用统一走 `CALL`，由 VM 分派到 CAS / 统计 / 分布 / 化学 / 绘图 / 电路模块

## 指令表

| Opcode | 名称 | 立即数 | 说明 |
|---|---|---|---|
| 0x00 | NOP | - | 空操作 |
| 0x01 | PUSH_IMM | double(8B) | 压入立即数 |
| 0x02 | LOAD | slot:uint8 | 读取局部变量槽 |
| 0x03 | STORE | slot:uint8 | 写回局部变量槽 |
| 0x04 | ADD | - | a+b |
| 0x05 | SUB | - | a-b |
| 0x06 | MUL | - | a*b |
| 0x07 | DIV | - | a/b |
| 0x08 | POW | - | a^b |
| 0x09 | NEG | - | -a |
| 0x0A | CALL | func_id:uint8 | 调用计算核函数（见下表） |
| 0x0B | JMP | addr:uint16 | 无条件跳转 |
| 0x0C | JZ | addr:uint16 | 栈顶为 0 时跳转 |
| 0x0D | HALT | - | 结束执行，栈顶为结果 |

## CALL 函数表（func_id）

| id | 函数 | 模块 |
|---|---|---|
| 0 | sin/cos/tan/exp/ln/sqrt | CAS |
| 1 | diff/integrate/solve/lim | CAS |
| 2 | mean/stddev/variance | statistics |
| 3 | normalCdf/binomialPmf | distribution |
| 4 | molarMass | chemistry |
| 5 | voltageDivider/impedance | circuit |

## 文本汇编格式（供汇编器解析）

每行一条指令，`;` 后为注释，标签用 `name:` 定义：

```
PUSH_IMM 3
PUSH_IMM 4
ADD
CALL 0        ; sin
HALT
```

## 执行模型
- 简单计算：类 Maxima 表达式直接走 CAS Parser→simplify（不经 ASM）
- 复杂程序：SDK 源码 → 编译器 → ASM 文本 → 汇编器 → 字节码 → VM 翻译执行
- VM 在主机（模拟器）与 RT1011（固件）上是同一套 C++ 实现

版权：GPLv3，hdkghc
