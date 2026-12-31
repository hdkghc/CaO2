# GTK 图形化模拟器

主机端 GTK3 图形界面，一个窗口集成 RT1011 全部计算模块。

## 构建与运行

```bash
cmake -S . -B build -DCAO2_BUILD_GTK_SIM=ON
cmake --build build -j --target cao2-gtk-sim
./build/frontends/gtk-simulator/cao2-gtk-sim
```

依赖：GTK3（`pkg-config gtk+-3.0`，已验证 3.24.41）。无显示环境可运行 `cao2-gtk-sim --selftest`（不初始化 GTK，直接校验各后端）。

## 功能页签

| 页签 | 说明 |
|---|---|
| 计算器 | CAS 表达式求值：`diff` / `integrate` / `solve` / `limit` / `factor` / `taylor` 等，回车或按钮求值，保留历史 |
| 绘图 | 输入 y=f(x) 与视口，Cairo 绘制网格/刻度/坐标轴；可选导数曲线、自动 y 轴；可导出 SVG |
| 电路 SPICE | 可编辑网表（9 个内置示例下拉载入），运行后输出节点电压、器件 V/I/P 与端子电流，DC/AC/暂态摘要 |
| 统计 | 逗号/空格分隔数据 → 样本数、均值、中位数、方差、分位数、偏度峰度、线性趋势、离群值 |
| 概率分布 | 22 种分布下拉选择 + 参数 + x/p → pdf、cdf、均值、方差、分位数、大样本抽样均值 |
| 数字逻辑 | 门类型/输入数生成真值表；变量数/最小项做 Quine–McCluskey 最小化 |

## 结构

- `src/backend.{hpp,cpp}` — 与 GTK 无关的后端逻辑（`cao2_gui_backend` 静态库），供界面与测试共用
- `src/main.cpp` — GTK3 界面（GtkNotebook 六个页签，Cairo 绘图）
- `tests/test_gui_backend.cpp` — 无头后端测试（ctest：`test_gui_backend`）
- `--selftest` — 端到端自检（ctest：`test_gui_selftest`）

版权：GPLv3，hdkghc
