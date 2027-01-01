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
| 电路 SPICE | 可编辑网表（9 个内置示例下拉载入）；“运行网表”输出节点电压、器件 V/I/P 与端子电流，DC/AC/暂态摘要；“实时运行/暂停/继续/单步/重置”按 `.tran` 逐拍推进并绘制实时波形（0.001x 慢放–1000x 倍速，通道可选 V(节点) / I(器件)）；“调参”下拉选 R/C/L 或直流源、输入新值点“应用”即可在运行中改参数（立即作用于后续时间步，波形上以琥珀色虚线和“调参”标出改动时刻，重置保留改后的值） |
| 电路图 | 交互式电路图编辑器 + 实时动画（Falstad/EveryCircuit 风格）：网格画布上添加电阻/电容/电感/电压源/电流源/二极管/接地，按“画线”在同行/列顶点间拖拽连线（非法连线红虚线提示），可点选、拖动、旋转、删除、清空或载入示例（RC 低通、CMOS 门混合、BJT 门混合、D 触发器混合）；电路图自动转 SPICE `.tran` 网表并实时求解。**逻辑门芯片与模拟元件画在同一张图上**：工具栏“门:”选门型（非/与/或/与非/或非/异或/同或，以及 5 种时序 IC：SR 锁存器/D 锁存器/D 触发器/JK 触发器/T 触发器）点“添加门”放置 2×2 网格块（引脚在网格顶点，可拖拽移动、删除；块内不能放元件、导线不能穿过块中心）。每个门芯片可选三种模型并现场调参（选中门后出现参数面板）：“理想门”（压控开关，参数 Vdd/Vth/Ron/Roff）、“CMOS 级”（电平 1 的 PMOS/NMOS，参数 Vto/Kp，体现导通电阻与负载下垂）、“BJT 级”（NPN 电阻-晶体管逻辑，参数 Rb/Rc/β，体现 Vce(sat)/基极电流）；门展开为子电路并与模拟元件混合瞬态求解，时序 IC 为矩形 IC 符号（时钟输入带三角标记，Q̄ 用上划线标注），同样可选三种模型；每个时序芯片由对应模型的门子电路组合而成（SR=交叉耦合或非、D 锁存器=反相器+4 与非、D 触发器=主从两个 D 锁存器+存储电容、JK=D 逻辑+主从 D 触发器、T=JK 且 J=K=T），输出带 1MΩ 偏置电阻定义上电态 Q=1；改门型/模型/参数立即重载生效。运行时导线按节点电压着色（正红/负蓝/0 灰）、节点旁标电压、元件与导线上有按电流方向移动的橙色电流点（门芯片内部端子电流也参与 KCL 估算）、门芯片按输出电平着色（高暖色/低蓝色）且状态栏显示选中门输出电平；选中元件显示其 V/I/P，输入新值点“应用”运行中立即生效（R/C/L 与直流源）并保留当前波形；支持开始/暂停/重置/速度档/循环播放，dt 与时长可改 |
| 数字电路 | KiCad Eeschema 风格的数字逻辑原理图编辑 + 实时仿真：左侧元件库（开关/时钟/与/或/非/与非/或非/异或/同或/D 触发器/LED），选中后鼠标处出现符号影子，点击放置、`R` 旋转、`Del` 删除、`Esc`/右键取消；画线（`W`）按 KiCad 方式“点击起点—移动预览—点击终点”生成水平/垂直折线并可连续折线，T 形连接自动画结点、交叉导线不连通；可点选/拖拽元件与导线；点击开关直接切换 0/1（运行中也可切）。仿真采用三值逻辑（1 红 / 0 蓝 / 悬空灰）与单位延迟事件驱动：导线与引脚按逻辑电平着色、LED 点亮/熄灭、自动时钟（半周期 2 拍）、上升沿 D 触发器（Q=0 上电）；底部时序图实时显示开关/时钟/D 触发器 Q/LED 波形；支持运行/暂停（1–50 拍/秒）、单拍、重置、示例（半加器、D 触发器二分频） |
| 统计 | 逗号/空格分隔数据 → 样本数、均值、中位数、方差、分位数、偏度峰度、线性趋势、离群值 |
| 概率分布 | 22 种分布下拉选择 + 参数 + x/p → pdf、cdf、均值、方差、分位数、大样本抽样均值 |
| 数字逻辑 | 门类型/输入数生成真值表；变量数/最小项做 Quine–McCluskey 最小化 |

## 结构

- `src/backend.{hpp,cpp}` — 与 GTK 无关的后端逻辑（`cao2_gui_backend` 静态库），供界面与测试共用（含 `CircuitLive` 实时仿真封装）
- `src/schematic.{hpp,cpp}` — 电路图数据模型（元件/导线/网格、连接性判定、`toNetlist()` 生成 SPICE 网表、`schematicWireCurrents()` 由 KCL 推算导线电流；门芯片 `SchematicGate` 展开为理想开关/CMOS/BJT 子电路，`demoMixSchematic()`/`demoSeqSchematic()` 提供混合/时序示例）
- `src/schematic_view.{hpp,cpp}` — 电路图页签（GTK3 + Cairo 自绘符号与门芯片、鼠标编辑含门芯片放置/拖拽/删除、门参数面板、实时动画与调参）
- `src/digital_schematic.{hpp,cpp}` — 数字逻辑原理图模型（符号/引脚/旋转、KiCad 式连接性：T 形连接、交叉不连通、重合引脚相连；`build()` 生成 `cao2::digital::DigitalSim` 并复位稳定）
- `src/digital_view.{hpp,cpp}` — 数字电路页签（GTK3 + Cairo：元件库、放置影子、点击折线画线、选中/拖拽/旋转/删除、按电平着色、时序图）
- `src/main.cpp` — GTK3 界面（GtkNotebook 八个页签，Cairo 绘图）
- `tests/test_gui_backend.cpp` — 无头后端测试（ctest：`test_gui_backend`）
- `tests/test_gui_schematic.cpp` — 电路图模型/网表/导线电流/门芯片（7 门 × 3 模型真值、非理想特性、几何与参数校验、混合示例与端子电流、5 种时序 IC 几何/命名/D 触发器时钟序列）测试（ctest：`test_gui_schematic`）
- `tests/test_gui_digital.cpp` — 数字原理图模型/连接性/仿真构建/示例测试（ctest：`test_gui_digital`）
- `--selftest` — 端到端自检（ctest：`test_gui_selftest`）

## 无人值守截图（Wayland 可用）

无 grim/scrot 等截图工具时，可让程序自己把界面离屏渲染成 PNG（GTK 控件的 Cairo 绘制，不需要门户授权）：

```bash
B=./build/frontends/gtk-simulator/cao2-gtk-sim
$B --tab 2 --capture circuit-idle.png                       # 电路页初始状态
$B --tab 2 --live-seconds 0.6 --channel 1 --capture a.png   # 实时推进 0.6 s（慢放）并暂停后截图
$B --tab 2 --live-seconds 0.6 --channel 1 --tune 0:500 \
   --live-seconds 0.5 --capture b.png                       # 中途把第 0 个可调元件改为 500
$B --tab 3 --live-seconds 0.8 --capture sch.png             # 电路图页：示例 RC 运行 0.8 s 后截图
$B --tab 3 --live-seconds 0.8 --tune 1:300 --capture sch2.png  # 运行中把 R1 改为 300 Ω
$B --tab 3 --demo 1 --step 150 --capture mix.png            # 电路图页：CMOS 门混合示例步进 150 步（U1 高/U2 低）
$B --tab 3 --demo 1 --step 150 --tune 0:5 --step 300 --capture mix2.png  # 把 V1 改 5V 再步进（U1 低/U2 高）
$B --tab 3 --demo 2 --step 150 --capture bjt.png            # 电路图页：BJT 门混合示例
$B --tab 3 --demo 1 --gate 0:1 --capture sel.png            # 选中第 0 个门并切到 CMOS 模型（显示参数面板）
$B --tab 3 --demo 1 --gate 1:0 --gate-param vdd=3.3 --capture gp.png  # 选中第 1 个门切理想模型并改 Vdd
$B --tab 4 --step 20 --capture dig.png                     # 数字电路页：半加器单拍 20 次
$B --tab 4 --tune 0:1 --step 20 --capture dig2.png         # 数字电路页：第 0 个开关置 1 再单拍
$B --tab 4 --demo 1 --step 30 --capture dig3.png           # 载入 D 触发器二分频，单拍 30 次（看时钟/Q 时序）
$B --tab 4 --demo 1 --speed 3 --live-seconds 1.6 --capture dig4.png  # 以 10 拍/秒运行后暂停
```

- `--capture <png>` 输出图片；`--tab N` 选页签（0 计算器 / 1 绘图 / 2 电路 SPICE / 3 电路图 / 4 数字电路 / 5 统计 / 6 概率分布 / 7 数字逻辑）
- `--live-seconds S` 让实时仿真按墙钟运行 S 秒后暂停（未加载会先“实时运行”，已暂停会“继续”）
- `--demo N` 载入第 N 个示例（电路图页：0 RC 低通 / 1 CMOS 门混合 / 2 BJT 门混合 / 3 D 触发器混合；数字电路页：0 半加器 / 1 D 触发器二分频）
- `--step N` 电路 SPICE 页步进 N 步；电路图页确定性步进 N 个时间步（不依赖墙钟）；数字电路页单拍 N 次（数字页的 `--step` 为正整数拍数）
- `--tune i:value` 通过界面同一路径改第 i 个可调元件：电路 SPICE 页为可调元件序号，电路图页为元件序号（R/C/L/直流源），数字电路页为第 i 个开关（value 非 0 即置 1）；`--gate i:model` 电路图页选中第 i 个门并切换模型（0 理想门 / 1 CMOS 级 / 2 BJT 级）；`--gate-param 名称=值` 通过门参数面板应用参数（vdd/vth/ron/roff/vto/kp/rb/rc/beta）；`--channel N`（电路 SPICE 页）/ `--speed N` 选通道与速率档（数字电路页：0=1、1=2、2=4、3=10、4=20、5=50 拍/秒）
- 注意：在 Wayland 下需有可用的 Wayland 会话（`WAYLAND_DISPLAY`）；截图只包含窗口内容区（不含标题栏）

版权：GPLv3，hdkghc
