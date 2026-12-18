# GTK 图形化模拟器

在主机上模拟 CaO2 计算器行为：输入类 Maxima 表达式，调用 RT1011 的 CAS 内核求值并显示结果。

## 构建

顶层开启选项：

```bash
cd <repo>/build
cmake -DCAO2_BUILD_GTK_SIM=ON ..
cmake --build . -j1 --target cao2-gtk-sim
./frontends/gtk-simulator/cao2-gtk-sim
```

依赖：GTK3（`pkg-config gtk+-3.0`，本机已验证 3.24.41）。

## 当前能力

- 文本表达式 → CAS Parser → simplify → printTree（简单计算走类 Maxima 路径）
- 复原表达式：`diff(x^3,x)`、`solve(x^2-5*x+6=0,x)`、`lim(sin(x)/x,x,0)` 等

## 待补充
- 计算器 UI 皮肤（复刻真机按键布局）、七段/点阵显示
- 调用统计/分布/化学/绘图/电路模块
- 复杂程序的 ASM 运行状态显示（见 `vm/`）
- 键盘/传感器输入的模拟

版权：GPLv3，hdkghc
