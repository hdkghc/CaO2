# plotting 模块

绘图数据生成：自包含表达式求值、函数/参数/极坐标采样、视口拟合、坐标轴刻度与像素映射。
平台无关 C++17，不依赖 CAS 节点池；渲染仍在 GD32 侧完成。

## 功能

- `Expression`：递归下降编译器，把表达式编译为紧凑节点数组后反复求值
  - 运算：`+ - * / ^`、一元正负、隐式乘法（`2x`、`2(x+1)`、`x sin(x)`）
  - 常量：`pi`、`e`、`tau`；变量：`x`、`t`（`theta` 为 `t` 别名）
  - 函数：sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh exp ln log log10
    sqrt cbrt abs sign floor ceil round，二元 pow atan2 min max
  - 语法错误带位置提示：`error()`；`validateExpression` / `evaluate` 便捷接口
- 采样：
  - `sampleFunction(expr, viewport, samples)` — y=f(x)，无定义点保留 NaN y 供渲染断线
  - `sampleParametric(xExpr, yExpr, tmin, tmax, samples)` — 参数曲线
  - `samplePolar(rExpr, thetaMin, thetaMax, samples)` — 极坐标曲线
  - 统一返回 `Curve { points, ok, error }`
- 视口：`autoFit`（按数据包围盒 + 边距）、`autoFitY`（仅重设 y 范围）
- 坐标轴：`niceStep`（1/2/5×10^k）、`ticks`（覆盖 [lo, hi] 的刻度序列）
- 像素映射：`viewportToPixelX` / `viewportToPixelY` / `mapToPixels`
  （屏幕 y 向下翻转，非有限点标记 invalid，便于渲染器跳过）

- 数值微积分：`differentiate`（五点中心差分）、`integrate`（复合 Simpson，奇数区间自动补偶）、
  `findRoots`（变号括区 + 二分求精，|f| 检查剔除极点）、`intersections`（两曲线交点）
- 导数曲线：`sampleDerivative(expr, viewport, samples)` 与 `sampleFunction` 同网格
- SVG 导出：`renderSvg(curves, viewport, w, h, grid)` 生成独立 SVG（坐标轴/刻度/网格/
  调色板折线，NaN 断线，裁剪区），支持 `vector<vector<Point>>` 与 `vector<Curve>` 两种输入

## 测试

`tests/test_plotting.cpp`（ctest：`test_plotting`）覆盖表达式语法/优先级/函数/错误处理、
函数/参数/极坐标采样、视口拟合、刻度与像素映射。

## 接口

`include/cao2/plotting/plotting.hpp`

## 状态
- 阶段：可用（v0.2，测试全过）
- 版权：GPLv3，hdkghc
