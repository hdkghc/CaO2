/** @file include/cao2/distribution/distribution.hpp
 *  @brief Probability distributions: pdf / cdf / quantile and random sampling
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
#ifndef CAO2_DISTRIBUTION_HPP_
#define CAO2_DISTRIBUTION_HPP_

#include <cstddef>
#include <cstdint>
#include <vector>

namespace cao2 {
namespace distribution {

const char* version();

// ---- normal ----
double normalPdf(double x, double mu = 0, double sigma = 1);
double normalCdf(double x, double mu = 0, double sigma = 1);
/// inverse CDF; p <= 0 -> -inf, p >= 1 -> +inf
double normalQuantile(double p, double mu = 0, double sigma = 1);

// ---- uniform on [a, b] ----
double uniformPdf(double x, double a = 0, double b = 1);
double uniformCdf(double x, double a = 0, double b = 1);
double uniformQuantile(double p, double a = 0, double b = 1);

// ---- exponential(rate lambda) ----
double exponentialPdf(double x, double lambda = 1);
double exponentialCdf(double x, double lambda = 1);
double exponentialQuantile(double p, double lambda = 1);

// ---- binomial(n, p) ----
double binomialPmf(int k, int n, double p);
double binomialCdf(int k, int n, double p);
/// smallest k with CDF(k) >= q (0 for q <= 0, n for q >= 1)
int binomialQuantile(double q, int n, double p);

// ---- poisson(lambda) ----
double poissonPmf(int k, double lambda);
double poissonCdf(int k, double lambda);
/// smallest k with CDF(k) >= q
int poissonQuantile(double q, double lambda);

// ---- geometric(p) on {1, 2, ...}: trials until first success ----
double geometricPmf(int k, double p);
double geometricCdf(int k, double p);

// ---- negative binomial: failures k before r successes ----
double negativeBinomialPmf(int k, int r, double p);

// ---- hypergeometric: k successes in n draws from N with K successes ----
double hypergeometricPmf(int k, int N, int K, int n);

// ---- gamma(shape alpha, scale beta) ----
double gammaPdf(double x, double shape, double scale = 1);
double gammaCdf(double x, double shape, double scale = 1);
double gammaQuantile(double p, double shape, double scale = 1);

// ---- chi-square(df) ----
double chiSquarePdf(double x, double df);
double chiSquareCdf(double x, double df);
double chiSquareQuantile(double p, double df);

// ---- student t(df) ----
double studentTPdf(double x, double df);
double studentTCdf(double x, double df);
double studentTQuantile(double p, double df);

// ---- F(d1, d2) ----
double fPdf(double x, double d1, double d2);
double fCdf(double x, double d1, double d2);
double fQuantile(double p, double d1, double d2);

// ---- lognormal(mu, sigma) ----
double lognormalPdf(double x, double mu = 0, double sigma = 1);
double lognormalCdf(double x, double mu = 0, double sigma = 1);
double lognormalQuantile(double p, double mu = 0, double sigma = 1);

// ---- logistic(mu, s) ----
double logisticPdf(double x, double mu = 0, double s = 1);
double logisticCdf(double x, double mu = 0, double s = 1);
double logisticQuantile(double p, double mu = 0, double s = 1);

// ---- beta(alpha, beta) on [0, 1] ----
double betaPdf(double x, double a, double b);
double betaCdf(double x, double a, double b);
double betaQuantile(double p, double a, double b);

/**
 * @brief Small deterministic PRNG (splitmix64) with distribution samplers.
 * @details Fixed seed gives reproducible sequences, which keeps host tests
 *          stable and lets the firmware replay a session.
 */
class Rng {
public:
    explicit Rng(uint64_t seed = 0x9E3779B97F4A7C15ULL);
    uint64_t nextU64();
    double uniform();                       ///< [0, 1)
    double normal(double mu = 0, double sigma = 1);  ///< Box-Muller
    double exponential(double lambda = 1);
    int binomial(int n, double p);          ///< sum of n Bernoulli trials
    int poisson(double lambda);             ///< exponential inter-arrival sum
    double gamma(double shape, double scale = 1);    ///< Marsaglia-Tsang

private:
    uint64_t state_;
};

/// convenience vector samplers
std::vector<double> sampleNormal(Rng& rng, size_t n, double mu = 0, double sigma = 1);
std::vector<double> sampleUniform(Rng& rng, size_t n, double a = 0, double b = 1);
std::vector<double> sampleExponential(Rng& rng, size_t n, double lambda = 1);

} // namespace distribution
} // namespace cao2
#endif
