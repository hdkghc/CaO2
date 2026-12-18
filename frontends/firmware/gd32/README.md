# GD32F303 固件骨架

控制核固件：UI 渲染、键盘扫描、传感器、外设，通过 EXMC↔FlexIO 把表达式交给 RT1011 计算。

## 状态
- 骨架阶段，待补 SDK 启动代码
- 待驱动：TFT(ILI7796, SPI1)、7x7 键盘、I2C 传感器、EXMC 并口、SPI0 心跳

## 部署要点
- 8MHz 晶振；EXMC 数据线等长同层、下方完整地平面
- 编译：`-DCAO2_BUILD_FIRMWARE=ON` + GD32 SDK toolchain

版权：GPLv3，hdkghc
