# CaO2 复杂程序 SDK（仅接口）

**本目录只提供接口契约，不提供任何实现，不可链接。**

## 设计

- 简单计算：类 Maxima 表达式 → CAS Parser→simplify（主路径，见 `../RT1011/cas/`）。
- 复杂程序：程序调用本 SDK 声明的宿主函数 → 用 `arm-none-eabi-g++ -S` 编译成 **ARM Thumb-2 asm**
  → **由 GD32 固件里的翻译执行器执行**（见 `../GD32/vm/ARM_VM_SPEC.md`）。
  SDK 函数全是 `extern "C"`，保证 asm 里符号名干净（`bl cao2_adc_read` 等），便于分派。

因此：
- `include/cao2/sdk/sdk.hpp` 里全是 `extern "C"` 声明，没有任何 `.cpp`、没有库目标。
- SDK 宿主调用（CAS 求值、显示、存储、ADC/IIC）由 GD32 侧 VM 在 `CALL func_id` 时解析。
- 试图把 SDK 链进主机可执行文件会失败——这是**故意的**，不是配置错误。

## 内容

| 文件 | 作用 |
|---|---|
| `include/cao2/sdk/sdk.hpp` | 宿主函数接口契约（计算/显示/存储/ADC/IIC） |
| `../GD32/vm/ASM_SPEC.md` | ASM 指令集与 `CALL func_id` 分派表 |
| `../GD32/vm/` | GD32 侧 ASM 翻译执行器（VM） |
| `../spec/` | ADC/IIC 描述文件规范（用户后续提供） |

## 状态
- 阶段：接口契约已定义
- 待补：func_id 与 SDK 宿主函数的完整映射、ADC/IIC 规范落地后的接口细化

版权：GPLv3，hdkghc
