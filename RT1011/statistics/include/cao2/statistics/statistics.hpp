/** @file include/cao2/statistics/statistics.hpp
 *  @brief Descriptive statistics, regression and data analysis
 *  @author hdkghc
 *  @version 0.2
 *  Copyright (C) 2026 hdkghc (peitongxin@outlook.com)

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#ifndef CAO2_STATISTICS_HPP_
#define CAO2_STATISTICS_HPP_

#include <cstddef>
#include <vector>

namespace cao2 {
namespace statistics {

const char* version();

/// One-shot descriptive summary of a sample. Empty input yields all zeros.
struct Summary {
    size_t count = 0;
    double sum = 0;
    double mean = 0;
    double variance = 0;        ///< population variance (divide by n)
    double sampleVariance = 0;  ///< unbiased variance (divide by n-1)
    double stddev = 0;
    double sampleStddev = 0;
    double median = 0;
    double min = 0;
    double max = 0;
    double range = 0;
    double q1 = 0;              ///< 25th percentile (linear interpolation)
    double q3 = 0;              ///< 75th percentile (linear interpolation)
    double iqr = 0;             ///< q3 - q1
    double skewness = 0;        ///< population moment skewness
    double kurtosis = 0;        ///< excess kurtosis (normal = 0)
};
Summary summarize(const std::vector<double>& xs);

// ---- location and dispersion ----
double sum(const std::vector<double>& xs);
double mean(const std::vector<double>& xs);
double median(const std::vector<double>& xs);
double weightedMean(const std::vector<double>& xs, const std::vector<double>& weights);
double geometricMean(const std::vector<double>& xs);   ///< 0 if empty or any x <= 0
double harmonicMean(const std::vector<double>& xs);    ///< 0 if empty or any x <= 0
double variance(const std::vector<double>& xs, bool sample = false);
double stddev(const std::vector<double>& xs, bool sample = false);
double meanAbsoluteDeviation(const std::vector<double>& xs);

/// quantile with linear interpolation (R type 7), p clamped to [0,1]
double quantile(const std::vector<double>& xs, double p);
/// percentile in [0,100] (same convention as quantile)
double percentile(const std::vector<double>& xs, double pct);
/// every most-frequent value (exact comparison), ascending
std::vector<double> mode(const std::vector<double>& xs);

/// (x - mean) / stddev; zeros when stddev == 0
std::vector<double> zScores(const std::vector<double>& xs);
/// simple moving average, output size n-window+1; empty if window invalid
std::vector<double> movingAverage(const std::vector<double>& xs, size_t window);
/// 1-based ascending ranks, ties receive their average rank
std::vector<double> ranks(const std::vector<double>& xs);

// ---- dependence ----
double covariance(const std::vector<double>& xs, const std::vector<double>& ys,
                  bool sample = false);
double correlation(const std::vector<double>& xs, const std::vector<double>& ys);
double spearmanCorrelation(const std::vector<double>& xs, const std::vector<double>& ys);

// ---- regression ----
struct LinearFit { double slope = 0, intercept = 0, r2 = 0; };
LinearFit linearRegression(const std::vector<double>& xs, const std::vector<double>& ys);

/// least-squares polynomial y = c[0] + c[1] x + ... + c[degree] x^degree
struct PolynomialFit {
    std::vector<double> coefficients;  ///< ascending powers
    double r2 = 0;
    bool ok = false;
};
PolynomialFit polynomialRegression(const std::vector<double>& xs,
                                   const std::vector<double>& ys, int degree);

/// y = a * exp(b * x), requires y > 0
struct ExponentialFit { double a = 0, b = 0, r2 = 0; bool ok = false; };
ExponentialFit exponentialRegression(const std::vector<double>& xs,
                                     const std::vector<double>& ys);

/// y = a * x^b, requires x > 0 and y > 0
struct PowerFit { double a = 0, b = 0, r2 = 0; bool ok = false; };
PowerFit powerRegression(const std::vector<double>& xs, const std::vector<double>& ys);

// ---- distributions of a sample ----
/// bin counts over [min, max]; vector of doubles kept for API compatibility
std::vector<double> histogram(const std::vector<double>& xs, size_t bins);
struct Histogram {
    double min = 0, max = 0, width = 0;
    std::vector<size_t> counts;
};
Histogram histogramEx(const std::vector<double>& xs, size_t bins);

struct FrequencyTable {
    std::vector<double> values;  ///< distinct values, ascending
    std::vector<size_t> counts;
};
FrequencyTable frequencyTable(const std::vector<double>& xs);

// ---- robust and extended analysis ----
/// symmetric trimmed mean: drop floor(proportion*n) values at each end;
/// proportion is clamped to [0, 0.5); empty sample -> 0
double trimmedMean(const std::vector<double>& xs, double proportion);

/// mid-rank percentile of x within the sample, in [0, 100]:
/// 100 * (#{xi < x} + 0.5 * #{xi == x}) / n; 0 for an empty sample
double percentileRank(const std::vector<double>& xs, double x);

/// weighted variance; `sample` uses the reliability-weight denominator
/// W - sum(w^2)/W (equals n-1 for equal weights), population uses W
double weightedVariance(const std::vector<double>& xs,
                        const std::vector<double>& weights, bool sample = false);

/// moment skewness; sample applies the adjusted Fisher-Pearson correction
double skewness(const std::vector<double>& xs, bool sample = false);
/// excess kurtosis (normal = 0); sample applies the unbiased correction
double kurtosis(const std::vector<double>& xs, bool sample = false);
/// stddev / |mean| (sample or population stddev); 0 when mean == 0 or empty
double coefficientOfVariation(const std::vector<double>& xs, bool sample = false);

/// rolling population stddev, output size n-window+1; empty if invalid
std::vector<double> rollingStddev(const std::vector<double>& xs, size_t window);

/// lag-k autocorrelation r(k) = sum (x_i - xbar)(x_{i+k} - xbar) / sum (x_i - xbar)^2;
/// 0 when the lag is invalid (k == 0, k >= n, n < 2) or the sample is constant
double autocorrelation(const std::vector<double>& xs, size_t lag);

/// five-number summary plus Tukey fences and outliers
struct BoxPlot {
    double min = 0, q1 = 0, median = 0, q3 = 0, max = 0;  ///< raw data extremes
    double lowerFence = 0, upperFence = 0;               ///< q1/q3 -/+ factor*IQR
    std::vector<double> outliers;                        ///< sorted, outside fences
};
/// box plot statistics using type-7 quartiles; factor is the IQR multiplier
BoxPlot boxPlot(const std::vector<double>& xs, double iqrFactor = 1.5);
/// values strictly outside [q1 - factor*IQR, q3 + factor*IQR], ascending
std::vector<double> outliersIqr(const std::vector<double>& xs, double iqrFactor = 1.5);

/// column-major data matrix: columns[j][i] is observation i of variable j
using DataMatrix = std::vector<std::vector<double>>;

/// k x k covariance matrix; `sample` divides by n-1. Empty when there are no
/// variables, any column is empty, or the column lengths differ.
DataMatrix covarianceMatrix(const DataMatrix& columns, bool sample = false);
/// k x k Pearson correlation matrix (diagonal 1 for non-constant variables,
/// 0 for constant ones); empty under the same conditions as covarianceMatrix
DataMatrix correlationMatrix(const DataMatrix& columns);

// ---- statistical inference (tail probabilities come from cao2_distribution) ----
/// two-sided t test result; ok=false when the test is undefined (n < 2 or
/// zero standard error with a non-zero difference)
struct TTestResult {
    double t = 0.0;
    double df = 0.0;
    double pValue = 1.0;
    double meanDifference = 0.0;
    bool ok = false;
};
/// two-sided one-sample t test of H0: mean == mu0
TTestResult oneSampleTTest(const std::vector<double>& xs, double mu0);
/// two-sided two-sample t test; equalVariance=true uses the pooled variance,
/// false uses Welch's approximation
TTestResult twoSampleTTest(const std::vector<double>& xs, const std::vector<double>& ys,
                           bool equalVariance = true);
/// two-sided paired t test of xs[i] - ys[i] == 0 (sizes must match)
TTestResult pairedTTest(const std::vector<double>& xs, const std::vector<double>& ys);

struct ChiSquareResult {
    double statistic = 0.0;
    int df = 0;
    double pValue = 1.0;
    bool ok = false;
};
/// Pearson chi-square goodness of fit (expected are counts, same size, > 0)
ChiSquareResult chiSquareGoodnessOfFit(const std::vector<double>& observed,
                                       const std::vector<double>& expected);
/// Pearson chi-square independence test on an r x c contingency table (r,c >= 2)
ChiSquareResult chiSquareIndependence(const std::vector<std::vector<double>>& table);

struct IntervalEstimate {
    double estimate = 0.0;
    double lower = 0.0;
    double upper = 0.0;
    double confidence = 0.95;
    bool ok = false;
};
/// two-sided confidence interval for the mean using the Student t quantile
/// (requires n >= 2 and 0 < confidence < 1)
IntervalEstimate meanConfidenceInterval(const std::vector<double>& xs,
                                        double confidence = 0.95);
/// Wilson score interval for a binomial proportion (0 <= successes <= trials)
IntervalEstimate proportionConfidenceInterval(int successes, int trials,
                                              double confidence = 0.95);

} // namespace statistics
} // namespace cao2
#endif
