# RT1011 固件骨架

计算核固件：运行 CAS 与各计算模块，通过 EXMC/FlexIO 与 GD32 交换 AST。

## 状态
- 计算逻辑层已就绪（链接 `RT1011/cas` + 各 cao2_* 模块）
- 待补：MCUXpresso SDK 启动代码、链接脚本、PSRAM 分配器绑定、FlexIO/EXMC 驱动、双核协议

## 部署要点
- 代码 XIP 于 W25Q128JVS 16MB QSPI Flash
- AST 节点池与各模块工作区放 APS6404L 8MB PSRAM（`ExptreePool::setBacking()`）
- 片内 128KB SRAM 只放栈/DMA/显示缓冲
- 编译：`-DCAO2_BUILD_FIRMWARE=ON -DCAS_POOL_SIZE=8192` + SDK toolchain

版权：GPLv3，hdkghc
