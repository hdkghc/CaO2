/** @file tests/test_statistics.cpp
 *  @brief Tests for the statistics module (summary, quantiles, regression)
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
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "cao2/statistics/statistics.hpp"

using namespace cao2::statistics;

static int g_fail = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n";     \
            ++g_fail;                                                        \
        }                                                                    \
    } while (0)

#define CHECK_NEAR(got, want, tol)                                            \
    do {                                                                      \
        const double g_ = (got);                                              \
        const double w_ = (want);                                             \
        if (!(std::fabs(g_ - w_) <= (tol))) {                                 \
            std::cerr << "FAIL line " << __LINE__ << ": " #got " = " << g_    \
                      << " want " << w_ << " (tol " << (tol) << ")\n";        \
            ++g_fail;                                                         \
        }                                                                     \
    } while (0)

int main() {
    CHECK(std::string(version()).rfind("statistics", 0) == 0);

    // ---- basic location / dispersion ----
    const std::vector<double> xs = {2, 4, 4, 4, 5, 5, 7, 9};
    CHECK_NEAR(sum(xs), 40.0, 1e-12);
    CHECK_NEAR(mean(xs), 5.0, 1e-12);
    CHECK_NEAR(median(xs), 4.5, 1e-12);
    CHECK_NEAR(median({3, 1, 2}), 2.0, 1e-12);
    CHECK_NEAR(median({4, 1, 3, 2}), 2.5, 1e-12);
    CHECK_NEAR(variance(xs), 4.0, 1e-12);
    CHECK_NEAR(variance(xs, true), 32.0 / 7.0, 1e-12);
    CHECK_NEAR(stddev(xs), 2.0, 1e-12);
    CHECK_NEAR(stddev(xs, true), std::sqrt(32.0 / 7.0), 1e-12);
    CHECK_NEAR(meanAbsoluteDeviation(xs), 1.5, 1e-12);
    CHECK_NEAR(weightedMean({1, 2, 3}, {1, 2, 3}), 14.0 / 6.0, 1e-12);
    CHECK_NEAR(weightedMean({1, 2}, {0, 0}), 0.0, 1e-12);
    CHECK_NEAR(geometricMean({2, 8}), 4.0, 1e-12);
    CHECK_NEAR(geometricMean({1, 0}), 0.0, 1e-12);
    CHECK_NEAR(harmonicMean({2, 6}), 3.0, 1e-12);
    CHECK_NEAR(harmonicMean({2, -1}), 0.0, 1e-12);

    // ---- summary ----
    const Summary s = summarize(xs);
    CHECK(s.count == 8);
    CHECK_NEAR(s.sum, 40.0, 1e-12);
    CHECK_NEAR(s.mean, 5.0, 1e-12);
    CHECK_NEAR(s.variance, 4.0, 1e-12);
    CHECK_NEAR(s.sampleVariance, 32.0 / 7.0, 1e-12);
    CHECK_NEAR(s.stddev, 2.0, 1e-12);
    CHECK_NEAR(s.sampleStddev, std::sqrt(32.0 / 7.0), 1e-12);
    CHECK_NEAR(s.median, 4.5, 1e-12);
    CHECK_NEAR(s.min, 2.0, 1e-12);
    CHECK_NEAR(s.max, 9.0, 1e-12);
    CHECK_NEAR(s.range, 7.0, 1e-12);
    CHECK_NEAR(s.q1, 4.0, 1e-12);
    CHECK_NEAR(s.q3, 5.5, 1e-12);
    CHECK_NEAR(s.iqr, 1.5, 1e-12);
    CHECK_NEAR(s.skewness, 0.65625, 1e-9);
    CHECK_NEAR(s.kurtosis, -0.21875, 1e-9);
    const Summary empty = summarize({});
    CHECK(empty.count == 0);
    CHECK_NEAR(empty.mean, 0.0, 1e-12);
    const Summary constant = summarize({3, 3, 3});
    CHECK_NEAR(constant.variance, 0.0, 1e-12);
    CHECK_NEAR(constant.skewness, 0.0, 1e-12);
    CHECK_NEAR(constant.kurtosis, 0.0, 1e-12);

    // ---- quantiles / mode ----
    const std::vector<double> q = {1, 2, 3, 4};
    CHECK_NEAR(quantile(q, 0.0), 1.0, 1e-12);
    CHECK_NEAR(quantile(q, 0.25), 1.75, 1e-12);
    CHECK_NEAR(quantile(q, 0.5), 2.5, 1e-12);
    CHECK_NEAR(quantile(q, 0.75), 3.25, 1e-12);
    CHECK_NEAR(quantile(q, 1.0), 4.0, 1e-12);
    CHECK_NEAR(quantile(q, -1.0), 1.0, 1e-12);
    CHECK_NEAR(percentile(q, 50), 2.5, 1e-12);
    const std::vector<double> m = mode({1, 2, 2, 3, 3, 4});
    CHECK(m.size() == 2);
    if (m.size() == 2) {
        CHECK_NEAR(m[0], 2.0, 1e-12);
        CHECK_NEAR(m[1], 3.0, 1e-12);
    }
    const std::vector<double> m1 = mode(xs);
    CHECK(m1.size() == 1 && m1[0] == 4.0);

    // ---- z-scores / moving average / ranks ----
    const std::vector<double> z = zScores(xs);
    CHECK(z.size() == 8);
    if (z.size() == 8) {
        CHECK_NEAR(z[0], -1.5, 1e-12);
        CHECK_NEAR(z[7], 2.0, 1e-12);
        CHECK_NEAR(z[4], 0.0, 1e-12);
    }
    CHECK(zScores({5, 5, 5}).size() == 3);
    const std::vector<double> ma = movingAverage({1, 2, 3, 4, 5}, 3);
    CHECK(ma.size() == 3);
    if (ma.size() == 3) {
        CHECK_NEAR(ma[0], 2.0, 1e-12);
        CHECK_NEAR(ma[1], 3.0, 1e-12);
        CHECK_NEAR(ma[2], 4.0, 1e-12);
    }
    CHECK(movingAverage({1, 2}, 3).empty());
    CHECK(movingAverage({1, 2}, 0).empty());
    const std::vector<double> rk = ranks({10, 20, 20, 30});
    CHECK(rk.size() == 4);
    if (rk.size() == 4) {
        CHECK_NEAR(rk[0], 1.0, 1e-12);
        CHECK_NEAR(rk[1], 2.5, 1e-12);
        CHECK_NEAR(rk[2], 2.5, 1e-12);
        CHECK_NEAR(rk[3], 4.0, 1e-12);
    }
    const std::vector<double> rk2 = ranks({30, 10, 20});
    CHECK(rk2.size() == 3 && rk2[0] == 3.0 && rk2[1] == 1.0 && rk2[2] == 2.0);

    // ---- covariance / correlation ----
    CHECK_NEAR(covariance({1, 2, 3}, {2, 4, 6}), 4.0 / 3.0, 1e-12);
    CHECK_NEAR(covariance({1, 2, 3}, {2, 4, 6}, true), 2.0, 1e-12);
    CHECK_NEAR(correlation({1, 2, 3}, {2, 4, 6}), 1.0, 1e-12);
    CHECK_NEAR(correlation({1, 2, 3}, {6, 4, 2}), -1.0, 1e-12);
    CHECK_NEAR(correlation({1, 1, 1}, {1, 2, 3}), 0.0, 1e-12);
    CHECK_NEAR(spearmanCorrelation({1, 2, 3, 4}, {1, 3, 2, 4}), 0.8, 1e-12);

    // ---- linear regression ----
    const LinearFit perfect = linearRegression({1, 2, 3, 4}, {3, 5, 7, 9});
    CHECK_NEAR(perfect.slope, 2.0, 1e-12);
    CHECK_NEAR(perfect.intercept, 1.0, 1e-12);
    CHECK_NEAR(perfect.r2, 1.0, 1e-12);
    const LinearFit noisy = linearRegression({1, 2, 3}, {2, 3, 5});
    CHECK_NEAR(noisy.slope, 1.5, 1e-12);
    CHECK_NEAR(noisy.intercept, 1.0 / 3.0, 1e-12);
    CHECK_NEAR(noisy.r2, 27.0 / 28.0, 1e-12);
    CHECK_NEAR(linearRegression({2, 2, 2}, {1, 2, 3}).slope, 0.0, 1e-12);

    // ---- polynomial / exponential / power regression ----
    const std::vector<double> px = {-2, -1, 0, 1, 2};
    const std::vector<double> py = {4, 1, 0, 1, 4};
    const PolynomialFit quad = polynomialRegression(px, py, 2);
    CHECK(quad.ok);
    CHECK(quad.coefficients.size() == 3);
    if (quad.coefficients.size() == 3) {
        CHECK_NEAR(quad.coefficients[0], 0.0, 1e-9);
        CHECK_NEAR(quad.coefficients[1], 0.0, 1e-9);
        CHECK_NEAR(quad.coefficients[2], 1.0, 1e-9);
    }
    CHECK_NEAR(quad.r2, 1.0, 1e-9);
    CHECK(!polynomialRegression({1, 2}, {1, 2}, 5).ok);
    CHECK(polynomialRegression({1, 2, 3}, {2, 4, 6}, 1).ok);
    CHECK_NEAR(polynomialRegression({1, 2, 3}, {2, 4, 6}, 1).coefficients[0], 0.0, 1e-9);

    const std::vector<double> ex = {0, 1, 2, 3};
    const std::vector<double> ey = {3.0, 3.0 * std::exp(0.5), 3.0 * std::exp(1.0),
                                    3.0 * std::exp(1.5)};
    const ExponentialFit ef = exponentialRegression(ex, ey);
    CHECK(ef.ok);
    CHECK_NEAR(ef.a, 3.0, 1e-9);
    CHECK_NEAR(ef.b, 0.5, 1e-9);
    CHECK_NEAR(ef.r2, 1.0, 1e-9);
    CHECK(!exponentialRegression({0, 1}, {1, -1}).ok);

    const std::vector<double> wx = {1, 2, 3, 4};
    const std::vector<double> wy = {2, 16, 54, 128};
    const PowerFit pf = powerRegression(wx, wy);
    CHECK(pf.ok);
    CHECK_NEAR(pf.a, 2.0, 1e-9);
    CHECK_NEAR(pf.b, 3.0, 1e-9);
    CHECK_NEAR(pf.r2, 1.0, 1e-9);
    CHECK(!powerRegression({0, 1}, {1, 2}).ok);

    // ---- histogram / frequency table ----
    const Histogram h = histogramEx({1, 2, 3, 4}, 2);
    CHECK(h.counts.size() == 2);
    if (h.counts.size() == 2) {
        CHECK(h.counts[0] == 2 && h.counts[1] == 2);
    }
    CHECK_NEAR(h.min, 1.0, 1e-12);
    CHECK_NEAR(h.max, 4.0, 1e-12);
    CHECK_NEAR(h.width, 1.5, 1e-12);
    const std::vector<double> flat = histogram({5, 5, 5}, 3);
    CHECK(flat.size() == 3 && flat[0] == 3.0 && flat[1] == 0.0 && flat[2] == 0.0);
    CHECK(histogram({}, 4).size() == 4);
    CHECK(histogram({1, 2}, 0).empty());
    const FrequencyTable ft = frequencyTable({3, 1, 2, 3, 1, 3});
    CHECK(ft.values.size() == 3);
    if (ft.values.size() == 3) {
        CHECK_NEAR(ft.values[0], 1.0, 1e-12);
        CHECK_NEAR(ft.values[1], 2.0, 1e-12);
        CHECK_NEAR(ft.values[2], 3.0, 1e-12);
        CHECK(ft.counts[0] == 2 && ft.counts[1] == 1 && ft.counts[2] == 3);
    }

    // ---- robust and extended analysis ----
    CHECK_NEAR(trimmedMean({1, 2, 3, 4, 100}, 0.2), 3.0, 1e-12);
    CHECK_NEAR(trimmedMean({1, 2, 3, 4, 100}, 0.0), 22.0, 1e-12);
    CHECK_NEAR(trimmedMean({}, 0.1), 0.0, 1e-12);
    CHECK_NEAR(trimmedMean({5, 5, 5}, 0.5), 5.0, 1e-12);  // proportion clamped below 0.5
    CHECK_NEAR(percentileRank({1, 2, 3, 4}, 2.5), 50.0, 1e-12);
    CHECK_NEAR(percentileRank({1, 2, 2, 4}, 2.0), 50.0, 1e-12);
    CHECK_NEAR(percentileRank({1, 2, 3, 4}, 5.0), 100.0, 1e-12);
    CHECK_NEAR(percentileRank({}, 1.0), 0.0, 1e-12);
    CHECK_NEAR(weightedVariance({1, 2, 3}, {1, 1, 1}, false), 2.0 / 3.0, 1e-12);
    CHECK_NEAR(weightedVariance({1, 2, 3}, {1, 1, 1}, true), 1.0, 1e-12);
    CHECK_NEAR(weightedVariance({1, 2}, {0, 0}, true), 0.0, 1e-12);
    CHECK_NEAR(skewness({1, 2, 3, 4, 5}), 0.0, 1e-12);
    CHECK_NEAR(skewness({1, 2, 3, 4, 10}), 36.0 / (10.0 * std::sqrt(10.0)), 1e-9);
    CHECK_NEAR(skewness({1, 2, 3, 4, 10}, true),
               std::sqrt(20.0) / 3.0 * 36.0 / (10.0 * std::sqrt(10.0)), 1e-9);
    CHECK_NEAR(kurtosis({1, 2, 3, 4, 5}), -1.3, 1e-12);
    CHECK_NEAR(kurtosis({1, 2, 3, 4, 5}, true), -1.2, 1e-12);
    CHECK_NEAR(kurtosis({7, 7, 7}), 0.0, 1e-12);
    CHECK_NEAR(coefficientOfVariation({2, 4, 6, 8}), std::sqrt(5.0) / 5.0, 1e-12);
    CHECK_NEAR(coefficientOfVariation({-1, 1}), 0.0, 1e-12);
    CHECK_NEAR(coefficientOfVariation({1, 3}, true), 1.0 / std::sqrt(2.0), 1e-12);
    const std::vector<double> rs = rollingStddev({1, 2, 3, 4, 5}, 3);
    CHECK(rs.size() == 3);
    if (rs.size() == 3) {
        CHECK_NEAR(rs[0], std::sqrt(2.0 / 3.0), 1e-12);
        CHECK_NEAR(rs[2], std::sqrt(2.0 / 3.0), 1e-12);
    }
    CHECK(rollingStddev({1, 2}, 3).empty());
    CHECK(rollingStddev({1, 2}, 0).empty());
    CHECK_NEAR(autocorrelation({1, 2, 3, 4, 5, 6}, 1), 0.5, 1e-12);
    CHECK_NEAR(autocorrelation({1, 2, 3, 4, 5, 6}, 0), 0.0, 1e-12);
    CHECK_NEAR(autocorrelation({1, 2, 3}, 3), 0.0, 1e-12);
    CHECK_NEAR(autocorrelation({2, 2, 2}, 1), 0.0, 1e-12);

    const BoxPlot bp = boxPlot({1, 2, 3, 4, 100});
    CHECK_NEAR(bp.min, 1.0, 1e-12);
    CHECK_NEAR(bp.q1, 2.0, 1e-12);
    CHECK_NEAR(bp.median, 3.0, 1e-12);
    CHECK_NEAR(bp.q3, 4.0, 1e-12);
    CHECK_NEAR(bp.max, 100.0, 1e-12);
    CHECK_NEAR(bp.lowerFence, -1.0, 1e-12);
    CHECK_NEAR(bp.upperFence, 7.0, 1e-12);
    CHECK(bp.outliers.size() == 1 && bp.outliers[0] == 100.0);
    CHECK(outliersIqr({1, 2, 3, 4, 5}).empty());
    CHECK(outliersIqr({}, 1.5).empty());
    const BoxPlot emptyBp = boxPlot({});
    CHECK(emptyBp.outliers.empty() && emptyBp.min == 0.0);

    const DataMatrix cm = covarianceMatrix({{1, 2, 3}, {2, 4, 6}}, true);
    CHECK(cm.size() == 2 && cm[0].size() == 2);
    if (cm.size() == 2 && cm[0].size() == 2) {
        CHECK_NEAR(cm[0][0], 1.0, 1e-12);
        CHECK_NEAR(cm[0][1], 2.0, 1e-12);
        CHECK_NEAR(cm[1][0], 2.0, 1e-12);
        CHECK_NEAR(cm[1][1], 4.0, 1e-12);
    }
    CHECK(covarianceMatrix({{1, 2}, {1}}).empty());
    CHECK(covarianceMatrix({}).empty());
    CHECK(covarianceMatrix({{1}}, true).empty());
    const DataMatrix rm = correlationMatrix({{1, 2, 3}, {3, 2, 1}});
    CHECK(rm.size() == 2 && rm[0].size() == 2);
    if (rm.size() == 2 && rm[0].size() == 2) {
        CHECK_NEAR(rm[0][0], 1.0, 1e-12);
        CHECK_NEAR(rm[0][1], -1.0, 1e-12);
        CHECK_NEAR(rm[1][1], 1.0, 1e-12);
    }
    const DataMatrix rmConst = correlationMatrix({{2, 2, 2}, {1, 2, 3}});
    CHECK(rmConst.size() == 2 && rmConst[0][0] == 0.0 && rmConst[0][1] == 0.0);

    // ---- statistical inference ----
    const TTestResult tt0 = oneSampleTTest({1, 2, 3, 4, 5}, 3.0);
    CHECK(tt0.ok);
    CHECK_NEAR(tt0.t, 0.0, 1e-12);
    CHECK_NEAR(tt0.df, 4.0, 1e-12);
    CHECK_NEAR(tt0.pValue, 1.0, 1e-12);
    const TTestResult tt1 = oneSampleTTest({1, 2, 3, 4, 5}, 0.0);
    CHECK(tt1.ok);
    CHECK_NEAR(tt1.t, 4.242640687, 1e-6);
    CHECK_NEAR(tt1.df, 4.0, 1e-12);
    CHECK_NEAR(tt1.pValue, 0.01324, 6e-4);
    CHECK_NEAR(tt1.meanDifference, 3.0, 1e-12);
    const TTestResult ttConst = oneSampleTTest({2, 2, 2}, 2.0);
    CHECK(ttConst.ok && ttConst.t == 0.0 && ttConst.pValue == 1.0);
    CHECK(oneSampleTTest({2, 2, 2}, 3.0).ok == false);
    CHECK(oneSampleTTest({1.0}, 0.0).ok == false);
    CHECK(oneSampleTTest({}, 0.0).ok == false);

    const TTestResult two = twoSampleTTest({1, 2, 3}, {2, 3, 4}, true);
    CHECK(two.ok);
    CHECK_NEAR(two.t, -1.224744871, 1e-6);
    CHECK_NEAR(two.df, 4.0, 1e-12);
    CHECK_NEAR(two.pValue, 0.28788, 2e-3);
    const TTestResult welch = twoSampleTTest({1, 2, 3}, {2, 3, 4}, false);
    CHECK(welch.ok);
    CHECK_NEAR(welch.df, 4.0, 1e-9);
    CHECK_NEAR(welch.pValue, two.pValue, 1e-9);
    const TTestResult welch2 = twoSampleTTest({1, 2, 3, 4}, {10, 20, 30}, false);
    CHECK(welch2.ok);
    CHECK(welch2.df > 2.0 && welch2.df < 4.0);
    CHECK(welch2.t < 0.0);
    CHECK(twoSampleTTest({1}, {2, 3}).ok == false);

    const TTestResult paired = pairedTTest({1, 2, 3, 4}, {2, 2, 4, 4});
    CHECK(paired.ok);
    CHECK_NEAR(paired.t, -1.732050808, 1e-5);
    CHECK_NEAR(paired.df, 3.0, 1e-12);
    CHECK_NEAR(paired.pValue, 0.18169, 1e-3);
    CHECK(pairedTTest({1, 2}, {1, 2, 3}).ok == false);
    CHECK(pairedTTest({1, 2, 3}, {2, 3, 4}).ok == false);  // constant non-zero diff

    const ChiSquareResult gof = chiSquareGoodnessOfFit({10, 20, 30}, {20, 20, 20});
    CHECK(gof.ok);
    CHECK_NEAR(gof.statistic, 10.0, 1e-12);
    CHECK(gof.df == 2);
    CHECK_NEAR(gof.pValue, std::exp(-5.0), 1e-12);
    CHECK(!chiSquareGoodnessOfFit({1, 2}, {1}).ok);
    CHECK(!chiSquareGoodnessOfFit({1, 2}, {1, 0}).ok);
    CHECK(!chiSquareGoodnessOfFit({1, 2}, {1, -1}).ok);
    CHECK(!chiSquareGoodnessOfFit({1}, {1}).ok);

    const ChiSquareResult ind = chiSquareIndependence({{10, 20}, {30, 40}});
    CHECK(ind.ok);
    CHECK_NEAR(ind.statistic, 0.7936507937, 1e-9);
    CHECK(ind.df == 1);
    CHECK_NEAR(ind.pValue, 0.373, 3e-3);
    CHECK(!chiSquareIndependence({{1, 2}}).ok);
    CHECK(!chiSquareIndependence({{1, 2}, {3}}).ok);
    CHECK(!chiSquareIndependence({{1, -2}, {3, 4}}).ok);
    CHECK(!chiSquareIndependence({{0, 0}, {0, 0}}).ok);
    const ChiSquareResult ind3 = chiSquareIndependence({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
    CHECK(ind3.ok && ind3.df == 4);

    const IntervalEstimate ci = meanConfidenceInterval({1, 2, 3, 4, 5}, 0.95);
    CHECK(ci.ok);
    CHECK_NEAR(ci.estimate, 3.0, 1e-12);
    CHECK_NEAR(ci.lower, 1.036757, 1e-4);
    CHECK_NEAR(ci.upper, 4.963243, 1e-4);
    CHECK_NEAR(ci.confidence, 0.95, 1e-12);
    CHECK(!meanConfidenceInterval({1}, 0.95).ok);
    CHECK(!meanConfidenceInterval({1, 2}, 1.0).ok);
    CHECK(!meanConfidenceInterval({1, 2}, 0.0).ok);
    CHECK(!meanConfidenceInterval({1, 2}, -0.1).ok);

    const IntervalEstimate pr = proportionConfidenceInterval(5, 10, 0.95);
    CHECK(pr.ok);
    CHECK_NEAR(pr.estimate, 0.5, 1e-12);
    CHECK_NEAR(pr.lower, 0.2366, 2e-3);
    CHECK_NEAR(pr.upper, 0.7634, 2e-3);
    const IntervalEstimate pr0 = proportionConfidenceInterval(0, 20, 0.95);
    CHECK(pr0.ok && std::fabs(pr0.lower) < 1e-12 && pr0.upper > 0.1 && pr0.upper < 0.2);
    CHECK(!proportionConfidenceInterval(5, 0, 0.95).ok);
    CHECK(!proportionConfidenceInterval(-1, 10, 0.95).ok);
    CHECK(!proportionConfidenceInterval(11, 10, 0.95).ok);
    CHECK(!proportionConfidenceInterval(5, 10, 1.0).ok);

    if (g_fail == 0) {
        std::cout << "statistics: all checks passed\n";
        return 0;
    }
    std::cerr << "statistics: " << g_fail << " check(s) failed\n";
    return 1;
}
