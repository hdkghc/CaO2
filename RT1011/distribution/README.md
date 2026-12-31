# distribution 模块

概率分布的密度/分布函数/分位数与随机采样。平台无关 C++17，GTK 模拟器与 RT1011 固件共用。

## 功能

- 正态：`normalPdf` / `normalCdf` / `normalQuantile`（Acklam 有理逼近 + Halley 修正）
- 均匀：`uniformPdf` / `uniformCdf` / `uniformQuantile`
- 指数：`exponentialPdf` / `exponentialCdf` / `exponentialQuantile`
- 二项：`binomialPmf` / `binomialCdf`（正则化不完全 Beta） / `binomialQuantile`
- 泊松：`poissonPmf` / `poissonCdf`（正则化不完全 Gamma） / `poissonQuantile`
- 离散补充：`geometricPmf/Cdf`、`negativeBinomialPmf`、`hypergeometricPmf`
- 连续补充：
  - 伽马：`gammaPdf` / `gammaCdf` / `gammaQuantile`
  - 卡方：`chiSquarePdf` / `chiSquareCdf` / `chiSquareQuantile`
  - Student t：`studentTPdf` / `studentTCdf` / `studentTQuantile`
  - F：`fPdf` / `fCdf` / `fQuantile`
  - 对数正态 / Logistic / Beta：pdf / cdf / quantile
- 离散补充 2：`geometricQuantile`、`negativeBinomialCdf/Quantile`、
  `hypergeometricCdf/Quantile`、`bernoulliPmf/Cdf`、`discreteUniformPmf/Cdf/Quantile`
- 连续补充 2：Weibull、Cauchy、Laplace、Rayleigh、Triangular 的 pdf / cdf / quantile
- 统一分派：`Distribution{family, params}` 支持 `pdf/cdf/quantile/mean/variance/sample`，
  `familyFromName("normal", {mu, sigma})` 按名构造并做参数域校验，`familyName` 反向查询；
  `sampleDistribution(rng, dist, n)` 向量采样（离散族 pdf 即 pmf）
- 参数估计：`fitNormal`（MLE）、`fitExponential`、`fitBinomial`（固定 n）、
  `fitPoisson`、`fitWeibull`（MLE，形状参数二分求解）
- 采样：`Rng`（splitmix64 固定种子可复现）— `uniform` / `normal`（Box–Muller）/
  `exponential` / `binomial` / `poisson` / `gamma`（Marsaglia–Tsang），
  以及向量采样 `sampleNormal` / `sampleUniform` / `sampleExponential`

## 实现要点

- 不完全 Gamma `P/Q`：级数 + Lentz 连分式；不完全 Beta：连分式
- 分位数统一用二分反演（200 次迭代），带边界扩展
- 无效参数/域外取值返回 0（与原骨架行为一致）；不可达分位数端点返回 ±inf

## 测试

`tests/test_distribution.cpp`（ctest：`test_distribution`）覆盖各分布已知临界值、
pdf/cdf 互补、分位数往返、RNG 可复现性与大样本均值检验。

## 接口

`include/cao2/distribution/distribution.hpp`

## 状态
- 阶段：可用（v0.2，测试全过）
- 版权：GPLv3，hdkghc
