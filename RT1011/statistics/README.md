# statistics 模块

描述统计、分位数、相关性与回归分析。平台无关 C++17，GTK 模拟器与 RT1011 固件共用。

## 功能

- 位置与离散：`sum` / `mean` / `median` / `weightedMean` / `geometricMean` / `harmonicMean` /
  `variance`（总体或样本）/ `stddev` / `meanAbsoluteDeviation`
- 汇总：`summarize` — count, sum, mean, variance, sampleVariance, stddev, sampleStddev,
  median, min, max, range, q1, q3, iqr, skewness, kurtosis（超额峰度）
- 分位数与形态：`quantile` / `percentile`（线性插值 R-7）、`mode`、`zScores`、
  `movingAverage`、`ranks`（并列取平均秩）
- 相关性：`covariance`（总体/样本）、`correlation`（Pearson）、`spearmanCorrelation`
- 回归：
  - `linearRegression` — slope / intercept / r²
  - `polynomialRegression` — 任意次数最小二乘（正规方程 + 部分主元消元），返回系数与 r²
  - `exponentialRegression` — y = a·e^(b·x)（对数线性化）
  - `powerRegression` — y = a·x^b（双对数线性化）
- 稳健与扩展：`trimmedMean`（对称截尾均值）、`percentileRank`（中位秩百分位）、
  `weightedVariance`（加权方差，总体/样本）、`skewness` / `kurtosis`（可切换样本修正）、
  `coefficientOfVariation`、`rollingStddev`、`autocorrelation`（滞后 k 自相关）
- 箱线图：`boxPlot`（五数概括 + Tukey 上下栅栏 + 离群值列表）、`outliersIqr`
- 多元：`covarianceMatrix` / `correlationMatrix`（列主数据矩阵，校验列长一致）
- 统计推断（依赖 cao2_distribution 的 t / 卡方 / 正态分位数与分布函数）：
  - `oneSampleTTest` / `twoSampleTTest`（合并方差或 Welch）/ `pairedTTest` → t、df、双侧 p 值
  - `chiSquareGoodnessOfFit`（拟合优度）、`chiSquareIndependence`（列联表独立性）
  - `meanConfidenceInterval`（t 临界值）、`proportionConfidenceInterval`（Wilson 区间）
- 样本分布：`histogram` / `histogramEx`（区间边界与组距）、`frequencyTable`

## 测试

`tests/test_statistics.cpp`（ctest：`test_statistics`）覆盖上述全部接口与空数据、
常量样本、并列值、非法参数等边界。

## 接口

`include/cao2/statistics/statistics.hpp`

## 状态
- 阶段：可用（v0.3，测试全过）
- 版权：GPLv3，hdkghc
