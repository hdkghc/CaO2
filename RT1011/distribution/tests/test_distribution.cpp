/** @file tests/test_distribution.cpp
 *  @brief Tests for the distribution module (pdf/cdf/quantile and sampling)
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

#include "cao2/distribution/distribution.hpp"

using namespace cao2::distribution;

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
    CHECK(std::string(version()).rfind("distribution", 0) == 0);

    // ---- normal ----
    CHECK_NEAR(normalPdf(0), 0.3989422804014327, 1e-12);
    CHECK_NEAR(normalPdf(1), 0.3989422804014327 * std::exp(-0.5), 1e-12);
    CHECK_NEAR(normalPdf(10, 10, 2), 0.3989422804014327 / 2.0, 1e-12);
    CHECK_NEAR(normalCdf(0), 0.5, 1e-15);
    CHECK_NEAR(normalCdf(1.96), 0.9750021048517795, 1e-12);
    CHECK_NEAR(normalCdf(-1.96), 0.024997895148220435, 1e-12);
    CHECK_NEAR(normalCdf(10, 10, 2), 0.5, 1e-12);
    CHECK_NEAR(normalQuantile(0.975), 1.959963984540054, 1e-10);
    CHECK_NEAR(normalQuantile(0.5), 0.0, 1e-12);
    CHECK_NEAR(normalQuantile(0.025), -1.959963984540054, 1e-10);
    CHECK_NEAR(normalQuantile(0.5, 10, 2), 10.0, 1e-12);
    CHECK(std::isinf(normalQuantile(0.0)) && normalQuantile(0.0) < 0);
    CHECK(std::isinf(normalQuantile(1.0)) && normalQuantile(1.0) > 0);
    CHECK_NEAR(normalPdf(0, 0, 0), 0.0, 1e-12);
    for (double p : {0.01, 0.1, 0.3, 0.7, 0.9, 0.99}) {
        CHECK_NEAR(normalCdf(normalQuantile(p)), p, 1e-10);
    }

    // ---- uniform ----
    CHECK_NEAR(uniformPdf(0.5), 1.0, 1e-12);
    CHECK_NEAR(uniformPdf(2.0), 0.0, 1e-12);
    CHECK_NEAR(uniformPdf(4.0, 2, 6), 0.25, 1e-12);
    CHECK_NEAR(uniformCdf(0.25), 0.25, 1e-12);
    CHECK_NEAR(uniformCdf(4.0, 2, 6), 0.5, 1e-12);
    CHECK_NEAR(uniformCdf(0.0, 2, 6), 0.0, 1e-12);
    CHECK_NEAR(uniformQuantile(0.25, 2, 6), 3.0, 1e-12);
    CHECK_NEAR(uniformQuantile(0.5), 0.5, 1e-12);

    // ---- exponential ----
    CHECK_NEAR(exponentialPdf(0, 2), 2.0, 1e-12);
    CHECK_NEAR(exponentialPdf(1, 1), std::exp(-1.0), 1e-12);
    CHECK_NEAR(exponentialCdf(1, 1), 1.0 - std::exp(-1.0), 1e-12);
    CHECK_NEAR(exponentialCdf(-1, 1), 0.0, 1e-12);
    CHECK_NEAR(exponentialQuantile(0.5, 1), std::log(2.0), 1e-12);
    CHECK_NEAR(exponentialQuantile(0.5, 2), std::log(2.0) / 2.0, 1e-12);

    // ---- binomial ----
    CHECK_NEAR(binomialPmf(3, 10, 0.5), 120.0 / 1024.0, 1e-12);
    CHECK_NEAR(binomialPmf(0, 5, 0.0), 1.0, 1e-12);
    CHECK_NEAR(binomialPmf(5, 5, 1.0), 1.0, 1e-12);
    CHECK_NEAR(binomialCdf(2, 10, 0.5), 56.0 / 1024.0, 1e-12);
    CHECK_NEAR(binomialCdf(9, 10, 0.5), 1.0 - 1.0 / 1024.0, 1e-12);
    CHECK_NEAR(binomialCdf(10, 10, 0.5), 1.0, 1e-12);
    CHECK_NEAR(binomialCdf(-1, 10, 0.5), 0.0, 1e-12);
    double bsum = 0.0;
    for (int k = 0; k <= 10; ++k) bsum += binomialPmf(k, 10, 0.3);
    CHECK_NEAR(bsum, 1.0, 1e-12);
    CHECK(binomialQuantile(0.5, 10, 0.5) == 5);
    CHECK(binomialQuantile(0.0, 10, 0.5) == 0);
    CHECK(binomialQuantile(1.0, 10, 0.5) == 10);
    CHECK(binomialQuantile(0.01, 10, 0.5) == 1);

    // ---- poisson ----
    CHECK_NEAR(poissonPmf(0, 2), std::exp(-2.0), 1e-12);
    CHECK_NEAR(poissonPmf(1, 2), 2.0 * std::exp(-2.0), 1e-12);
    CHECK_NEAR(poissonPmf(2, 3), 4.5 * std::exp(-3.0), 1e-12);
    CHECK_NEAR(poissonCdf(0, 2), std::exp(-2.0), 1e-12);
    CHECK_NEAR(poissonCdf(1, 2), 3.0 * std::exp(-2.0), 1e-12);
    double psum = 0.0;
    for (int k = 0; k <= 60; ++k) psum += poissonPmf(k, 4.0);
    CHECK_NEAR(psum, 1.0, 1e-12);
    CHECK_NEAR(poissonCdf(60, 4.0), 1.0, 1e-12);
    CHECK(poissonQuantile(0.5, 4.0) == 4);
    CHECK(poissonQuantile(0.01, 4.0) == 0);

    // ---- geometric / negative binomial / hypergeometric ----
    CHECK_NEAR(geometricPmf(1, 0.5), 0.5, 1e-12);
    CHECK_NEAR(geometricPmf(2, 0.5), 0.25, 1e-12);
    CHECK_NEAR(geometricCdf(2, 0.5), 0.75, 1e-12);
    CHECK_NEAR(geometricCdf(3, 1.0), 1.0, 1e-12);
    CHECK_NEAR(geometricPmf(0, 0.5), 0.0, 1e-12);
    CHECK_NEAR(negativeBinomialPmf(0, 1, 0.5), 0.5, 1e-12);
    CHECK_NEAR(negativeBinomialPmf(1, 1, 0.5), 0.25, 1e-12);
    CHECK_NEAR(negativeBinomialPmf(2, 2, 0.5), 0.1875, 1e-12);
    CHECK_NEAR(hypergeometricPmf(0, 10, 3, 2), 21.0 / 45.0, 1e-12);
    CHECK_NEAR(hypergeometricPmf(1, 10, 3, 2), 21.0 / 45.0, 1e-12);
    CHECK_NEAR(hypergeometricPmf(2, 10, 3, 2), 3.0 / 45.0, 1e-12);
    CHECK_NEAR(hypergeometricPmf(3, 10, 3, 2), 0.0, 1e-12);

    // ---- gamma / chi-square ----
    CHECK_NEAR(gammaPdf(0.0, 1, 1), 1.0, 1e-12);
    CHECK_NEAR(gammaPdf(1.0, 1, 1), std::exp(-1.0), 1e-12);
    CHECK_NEAR(gammaCdf(1.0, 1, 1), 1.0 - std::exp(-1.0), 1e-12);
    CHECK_NEAR(gammaCdf(1.0, 2, 1), 1.0 - 2.0 * std::exp(-1.0), 1e-12);
    CHECK_NEAR(gammaQuantile(0.5, 1, 1), std::log(2.0), 1e-10);
    for (double p : {0.1, 0.5, 0.9}) {
        CHECK_NEAR(gammaCdf(gammaQuantile(p, 2, 3), 2, 3), p, 1e-9);
    }
    CHECK_NEAR(chiSquareCdf(3.841458820694124, 1), 0.95, 1e-9);
    CHECK_NEAR(chiSquareQuantile(0.95, 1), 3.841458820694124, 1e-6);
    CHECK_NEAR(chiSquareQuantile(0.95, 5), 11.070497693516351, 1e-6);
    CHECK_NEAR(chiSquareCdf(2.0, 2), 1.0 - std::exp(-1.0), 1e-12);
    CHECK_NEAR(chiSquarePdf(1.0, 1), 0.24197072451914337, 1e-9);

    // ---- student t ----
    CHECK_NEAR(studentTPdf(0.0, 1), 1.0 / 3.14159265358979323846, 1e-12);
    CHECK_NEAR(studentTCdf(0.0, 10), 0.5, 1e-12);
    CHECK_NEAR(studentTCdf(1.0, 1), 0.75, 1e-12);
    CHECK_NEAR(studentTCdf(-1.0, 1), 0.25, 1e-12);
    CHECK_NEAR(studentTQuantile(0.975, 10), 2.2281388519649385, 1e-7);
    CHECK_NEAR(studentTQuantile(0.975, 5), 2.570581835636197, 1e-7);
    CHECK_NEAR(studentTQuantile(0.025, 10), -2.2281388519649385, 1e-7);
    CHECK_NEAR(studentTCdf(studentTQuantile(0.9, 7), 7), 0.9, 1e-8);

    // ---- F ----
    CHECK_NEAR(fQuantile(0.95, 1, 10), 4.9646027438, 1e-5);
    CHECK_NEAR(fQuantile(0.95, 3, 10), 3.7082653796, 1e-5);
    CHECK_NEAR(fQuantile(0.95, 5, 10), 3.3258345302, 1e-5);
    CHECK_NEAR(fCdf(fQuantile(0.9, 4, 8), 4, 8), 0.9, 1e-8);
    CHECK(fPdf(1.0, 3, 10) > 0.0);
    CHECK_NEAR(fCdf(0.0, 3, 10), 0.0, 1e-12);

    // ---- lognormal / logistic / beta ----
    CHECK_NEAR(lognormalPdf(1.0), 0.3989422804014327, 1e-12);
    CHECK_NEAR(lognormalCdf(1.0), 0.5, 1e-12);
    CHECK_NEAR(lognormalQuantile(0.5), 1.0, 1e-12);
    CHECK_NEAR(lognormalQuantile(0.5, 1, 0.5), std::exp(1.0), 1e-12);
    CHECK_NEAR(logisticPdf(0.0), 0.25, 1e-12);
    CHECK_NEAR(logisticCdf(0.0), 0.5, 1e-12);
    CHECK_NEAR(logisticQuantile(0.75), std::log(3.0), 1e-12);
    CHECK_NEAR(logisticCdf(logisticQuantile(0.8, 2, 3), 2, 3), 0.8, 1e-12);
    CHECK_NEAR(betaPdf(0.5, 2, 2), 1.5, 1e-12);
    CHECK_NEAR(betaCdf(0.5, 1, 1), 0.5, 1e-12);
    CHECK_NEAR(betaCdf(0.5, 2, 2), 0.5, 1e-12);
    CHECK_NEAR(betaCdf(0.5, 2, 3), 0.6875, 1e-12);
    CHECK_NEAR(betaQuantile(0.6875, 2, 3), 0.5, 1e-8);
    CHECK_NEAR(betaQuantile(0.5, 2, 2), 0.5, 1e-8);

    // ---- RNG determinism and sample statistics ----
    Rng a(12345), b(12345);
    double same = 1.0;
    for (int i = 0; i < 10; ++i) {
        if (a.uniform() != b.uniform()) same = 0.0;
    }
    CHECK_NEAR(same, 1.0, 1e-12);
    Rng rng(42);
    double u = rng.uniform();
    CHECK(u >= 0.0 && u < 1.0);

    const size_t n = 20000;
    Rng r1(7);
    double s1 = 0.0, s2 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double v = r1.normal(2.0, 3.0);
        s1 += v;
        s2 += v * v;
    }
    const double m1 = s1 / static_cast<double>(n);
    const double sd1 = std::sqrt(s2 / static_cast<double>(n) - m1 * m1);
    CHECK_NEAR(m1, 2.0, 0.1);
    CHECK_NEAR(sd1, 3.0, 0.1);

    Rng r2(11);
    double e1 = 0.0;
    for (size_t i = 0; i < n; ++i) e1 += r2.exponential(2.0);
    CHECK_NEAR(e1 / static_cast<double>(n), 0.5, 0.03);

    Rng r3(13);
    double b1 = 0.0;
    for (size_t i = 0; i < 10000; ++i) b1 += static_cast<double>(r3.binomial(100, 0.3));
    CHECK_NEAR(b1 / 10000.0, 30.0, 0.5);

    Rng r4(17);
    double p1 = 0.0;
    for (size_t i = 0; i < 10000; ++i) p1 += static_cast<double>(r4.poisson(3.0));
    CHECK_NEAR(p1 / 10000.0, 3.0, 0.15);

    Rng r5(19);
    double g1 = 0.0;
    for (size_t i = 0; i < 10000; ++i) g1 += r5.gamma(2.0, 3.0);
    CHECK_NEAR(g1 / 10000.0, 6.0, 0.25);

    const std::vector<double> samples = sampleNormal(rng, 100, 1.0, 2.0);
    CHECK(samples.size() == 100);
    const std::vector<double> us = sampleUniform(rng, 50, 2.0, 4.0);
    CHECK(us.size() == 50);
    bool uniformRangeOk = true;
    for (double v : us) {
        if (v < 2.0 || v > 4.0) uniformRangeOk = false;
    }
    CHECK(uniformRangeOk);
    CHECK(sampleExponential(rng, 25, 1.0).size() == 25);

    // ---- additional discrete distributions ----
    CHECK_NEAR(geometricQuantile(0.5, 0.5), 1.0, 1e-12);
    CHECK_NEAR(geometricQuantile(0.75, 0.5), 2.0, 1e-12);
    CHECK_NEAR(geometricQuantile(0.0, 0.5), 0.0, 1e-12);
    CHECK_NEAR(negativeBinomialCdf(0, 2, 0.5), 0.25, 1e-12);
    CHECK_NEAR(negativeBinomialCdf(1, 2, 0.5), 0.5, 1e-12);
    CHECK_NEAR(negativeBinomialCdf(2, 2, 0.5), 0.6875, 1e-12);
    CHECK(negativeBinomialQuantile(0.3, 2, 0.5) == 1);
    CHECK(negativeBinomialQuantile(0.5, 2, 0.5) == 1);
    CHECK(negativeBinomialQuantile(0.6, 2, 0.5) == 2);
    CHECK(negativeBinomialQuantile(0.0, 2, 0.5) == -1);
    CHECK_NEAR(hypergeometricCdf(0, 10, 3, 4), 1.0 / 6.0, 1e-12);
    CHECK_NEAR(hypergeometricCdf(1, 10, 3, 4), 2.0 / 3.0, 1e-12);
    CHECK(hypergeometricQuantile(0.1, 10, 3, 4) == 0);
    CHECK(hypergeometricQuantile(0.5, 10, 3, 4) == 1);
    CHECK(hypergeometricQuantile(0.9, 10, 3, 4) == 2);
    CHECK_NEAR(bernoulliPmf(0, 0.3), 0.7, 1e-12);
    CHECK_NEAR(bernoulliPmf(1, 0.3), 0.3, 1e-12);
    CHECK_NEAR(bernoulliCdf(0, 0.3), 0.7, 1e-12);
    CHECK_NEAR(bernoulliCdf(-1, 0.3), 0.0, 1e-12);
    CHECK_NEAR(bernoulliCdf(1, 0.3), 1.0, 1e-12);
    CHECK_NEAR(discreteUniformPmf(3, 1, 6), 1.0 / 6.0, 1e-12);
    CHECK_NEAR(discreteUniformPmf(7, 1, 6), 0.0, 1e-12);
    CHECK_NEAR(discreteUniformCdf(3, 1, 6), 0.5, 1e-12);
    CHECK(discreteUniformQuantile(0.5, 1, 6) == 3);
    CHECK(discreteUniformQuantile(0.1, 1, 6) == 1);
    CHECK(discreteUniformQuantile(0.99, 1, 6) == 6);
    CHECK(discreteUniformQuantile(0.0, 1, 6) == 1);

    // ---- additional continuous distributions ----
    CHECK_NEAR(weibullCdf(1.0, 1.0, 2.0), 1.0 - std::exp(-0.5), 1e-12);
    CHECK_NEAR(weibullQuantile(0.5, 1.0, 2.0), 2.0 * std::log(2.0), 1e-12);
    CHECK_NEAR(weibullPdf(0.0, 1.0, 2.0), 0.5, 1e-12);
    CHECK_NEAR(weibullPdf(1.0, 2.0, 1.0), 2.0 * std::exp(-1.0), 1e-12);
    CHECK_NEAR(weibullCdf(-1.0, 2.0, 1.0), 0.0, 1e-12);
    CHECK_NEAR(cauchyCdf(0.0, 0.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(cauchyCdf(1.0, 0.0, 1.0), 0.75, 1e-12);
    CHECK_NEAR(cauchyQuantile(0.75, 0.0, 1.0), 1.0, 1e-12);
    CHECK_NEAR(cauchyPdf(0.0, 0.0, 1.0), 1.0 / 3.14159265358979323846, 1e-12);
    CHECK_NEAR(laplaceCdf(0.0, 0.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(laplaceCdf(1.0, 0.0, 2.0), 1.0 - 0.5 * std::exp(-0.5), 1e-12);
    CHECK_NEAR(laplaceQuantile(0.75, 0.0, 1.0), std::log(2.0), 1e-12);
    CHECK_NEAR(laplaceQuantile(0.25, 0.0, 1.0), -std::log(2.0), 1e-12);
    CHECK_NEAR(laplacePdf(0.0, 0.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(rayleighCdf(1.0, 1.0), 1.0 - std::exp(-0.5), 1e-12);
    CHECK_NEAR(rayleighQuantile(0.5, 1.0), std::sqrt(2.0 * std::log(2.0)), 1e-12);
    CHECK_NEAR(rayleighPdf(1.0, 1.0), std::exp(-0.5), 1e-12);
    CHECK_NEAR(triangularPdf(0.5, 0.0, 2.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(triangularPdf(1.0, 0.0, 2.0, 1.0), 1.0, 1e-12);
    CHECK_NEAR(triangularPdf(1.5, 0.0, 2.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(triangularCdf(0.5, 0.0, 2.0, 1.0), 0.125, 1e-12);
    CHECK_NEAR(triangularCdf(1.0, 0.0, 2.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(triangularQuantile(0.125, 0.0, 2.0, 1.0), 0.5, 1e-12);
    CHECK_NEAR(triangularQuantile(0.5, 0.0, 2.0, 1.0), 1.0, 1e-12);
    CHECK_NEAR(triangularQuantile(0.875, 0.0, 2.0, 1.0), 1.5, 1e-12);
    CHECK_NEAR(triangularPdf(0.5, 0.0, 2.0, 0.0), 0.75, 1e-12);
    CHECK_NEAR(triangularCdf(0.5, 0.0, 2.0, 0.0), 0.4375, 1e-12);

    // ---- family-tagged dispatch ----
    Distribution d;
    CHECK(familyFromName("Normal", {0.0, 2.0}, d) && d.family == Family::Normal);
    CHECK_NEAR(d.pdf(0.0), normalPdf(0.0, 0.0, 2.0), 1e-12);
    CHECK_NEAR(d.cdf(1.0), normalCdf(1.0, 0.0, 2.0), 1e-12);
    CHECK_NEAR(d.quantile(0.9), normalQuantile(0.9, 0.0, 2.0), 1e-12);
    CHECK_NEAR(d.mean(), 0.0, 1e-12);
    CHECK_NEAR(d.variance(), 4.0, 1e-12);
    CHECK(!familyFromName("normal", {0.0, -1.0}, d));
    CHECK(!familyFromName("chisq", {5.0}, d));
    CHECK(familyFromName("chi2", {5.0}, d) && d.family == Family::ChiSquare);
    CHECK_NEAR(d.mean(), 5.0, 1e-12);
    CHECK_NEAR(d.variance(), 10.0, 1e-12);
    CHECK(familyFromName("binomial", {10.0, 0.5}, d));
    CHECK_NEAR(d.mean(), 5.0, 1e-12);
    CHECK_NEAR(d.variance(), 2.5, 1e-12);
    CHECK_NEAR(d.pdf(5.0), binomialPmf(5, 10, 0.5), 1e-12);
    CHECK_NEAR(d.cdf(5.0), binomialCdf(5, 10, 0.5), 1e-12);
    CHECK_NEAR(d.quantile(0.5), 5.0, 1e-12);
    CHECK(familyFromName("weibull", {2.0}, d));
    CHECK_NEAR(d.mean(), std::tgamma(1.5), 1e-12);
    CHECK_NEAR(d.variance(), 1.0 - std::tgamma(1.5) * std::tgamma(1.5), 1e-12);
    CHECK(familyFromName("cauchy", {}, d) && std::isnan(d.mean()) && std::isnan(d.variance()));
    CHECK(familyFromName("triangular", {0.0, 2.0, 1.0}, d));
    CHECK_NEAR(d.mean(), 1.0, 1e-12);
    CHECK_NEAR(d.variance(), 1.0 / 6.0, 1e-12);
    CHECK(familyFromName("f", {4.0, 10.0}, d));
    CHECK_NEAR(d.mean(), 1.25, 1e-12);
    CHECK_NEAR(d.variance(), 1.5625, 1e-12);
    CHECK(familyFromName("t", {5.0}, d));
    CHECK_NEAR(d.variance(), 5.0 / 3.0, 1e-12);
    CHECK(familyFromName("beta", {2.0, 3.0}, d));
    CHECK_NEAR(d.mean(), 0.4, 1e-12);
    CHECK_NEAR(d.variance(), 0.04, 1e-12);
    CHECK(familyFromName("lognormal", {0.0, 0.5}, d));
    CHECK_NEAR(d.mean(), std::exp(0.125), 1e-12);
    CHECK_NEAR(d.variance(), std::expm1(0.25) * std::exp(0.25), 1e-12);
    CHECK(std::string(familyName(Family::Weibull)) == "weibull");
    CHECK(!familyFromName("unknown", {}, d));
    const Distribution badNormal{Family::Normal, {0.0, 0.0}};
    const Distribution badBernoulli{Family::Bernoulli, {1.5}};
    CHECK(!badNormal.valid());
    CHECK(!badBernoulli.valid());

    Rng rngD(7);
    const std::vector<double> wSamples = sampleDistribution(rngD, Distribution{Family::Weibull, {1.0, 2.0}}, 2000);
    CHECK(wSamples.size() == 2000);
    bool wOk = true;
    for (double v : wSamples) {
        if (!(v >= 0.0) || !std::isfinite(v)) wOk = false;
    }
    CHECK(wOk);
    CHECK(sampleDistribution(rngD, Distribution{Family::Bernoulli, {2.0}}, 5)[0] == 0.0);
    CHECK(sampleDistribution(rngD, d, 10).size() == 10);

    // ---- parameter estimation ----
    const NormalFit nf = fitNormal({1, 2, 3, 4, 5});
    CHECK(nf.ok);
    CHECK_NEAR(nf.mu, 3.0, 1e-12);
    CHECK_NEAR(nf.sigma, std::sqrt(2.0), 1e-12);
    CHECK(!fitNormal({}).ok);
    const ExponentialFit ef = fitExponential({1, 2, 3});
    CHECK(ef.ok);
    CHECK_NEAR(ef.lambda, 0.5, 1e-12);
    CHECK(!fitExponential({-1, 2}).ok);
    CHECK(!fitExponential({0, 0}).ok);
    CHECK(!fitExponential({}).ok);
    const BinomialFit bf = fitBinomial({0, 1, 1, 0, 1}, 1);
    CHECK(bf.ok && bf.n == 1);
    CHECK_NEAR(bf.p, 0.6, 1e-12);
    const BinomialFit bf2 = fitBinomial({0, 2, 2}, 2);
    CHECK(bf2.ok);
    CHECK_NEAR(bf2.p, 2.0 / 3.0, 1e-12);
    CHECK(!fitBinomial({3}, 2).ok);
    CHECK(!fitBinomial({1}, 0).ok);
    CHECK(!fitBinomial({1.5}, 2).ok);
    CHECK(!fitBinomial({}, 2).ok);
    const PoissonFit pf = fitPoisson({1, 2, 3});
    CHECK(pf.ok);
    CHECK_NEAR(pf.lambda, 2.0, 1e-12);
    CHECK(!fitPoisson({-1, 2}).ok);
    CHECK(!fitPoisson({1.5, 2}).ok);
    CHECK(!fitPoisson({}).ok);
    // Weibull fit from quantile-spaced samples of Weibull(shape=2, scale=3)
    std::vector<double> ws;
    for (int i = 1; i <= 20; ++i) ws.push_back(weibullQuantile(i / 21.0, 2.0, 3.0));
    const WeibullFit wf = fitWeibull(ws);
    CHECK(wf.ok);
    CHECK(wf.shape > 1.7 && wf.shape < 2.4);
    CHECK(wf.scale > 2.5 && wf.scale < 3.5);
    CHECK(!fitWeibull({1.0}).ok);
    CHECK(!fitWeibull({2, 2, 2}).ok);
    CHECK(!fitWeibull({-1, 2}).ok);
    CHECK(!fitWeibull({0, 2}).ok);

    if (g_fail == 0) {
        std::cout << "distribution: all checks passed\n";
        return 0;
    }
    std::cerr << "distribution: " << g_fail << " check(s) failed\n";
    return 1;
}
