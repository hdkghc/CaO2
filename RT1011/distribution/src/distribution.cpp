/** @file src/distribution.cpp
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
#include "cao2/distribution/distribution.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <string>

namespace cao2 {
namespace distribution {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kSqrt2 = 1.41421356237309504880;
constexpr double kSqrt2Pi = 2.50662827463100050242;

// Regularized lower incomplete gamma P(a, x) (series expansion).
double gammaSeries(double a, double x) {
    double ap = a;
    double sum = 1.0 / a;
    double del = sum;
    for (int n = 0; n < 500; ++n) {
        ap += 1.0;
        del *= x / ap;
        sum += del;
        if (std::fabs(del) < std::fabs(sum) * 1e-15) break;
    }
    return sum * std::exp(-x + a * std::log(x) - std::lgamma(a));
}

// Regularized upper incomplete gamma Q(a, x) (Lentz continued fraction).
double gammaContinuedFraction(double a, double x) {
    const double tiny = 1e-300;
    double b = x + 1.0 - a;
    double c = 1.0 / tiny;
    double d = 1.0 / b;
    double h = d;
    for (int i = 1; i <= 500; ++i) {
        const double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
        b += 2.0;
        d = an * d + b;
        if (std::fabs(d) < tiny) d = tiny;
        c = b + an / c;
        if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < 1e-15) break;
    }
    return std::exp(-x + a * std::log(x) - std::lgamma(a)) * h;
}

double regularizedGammaP(double a, double x) {
    if (!(a > 0.0) || x < 0.0) return 0.0;
    if (x == 0.0) return 0.0;
    if (x < a + 1.0) return gammaSeries(a, x);
    return 1.0 - gammaContinuedFraction(a, x);
}

double regularizedGammaQ(double a, double x) {
    if (!(a > 0.0) || x < 0.0) return 0.0;
    if (x == 0.0) return 1.0;
    if (x < a + 1.0) return 1.0 - gammaSeries(a, x);
    return gammaContinuedFraction(a, x);
}

// Continued fraction for the incomplete beta function.
double betaContinuedFraction(double a, double b, double x) {
    const double tiny = 1e-300;
    const double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (std::fabs(d) < tiny) d = tiny;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 500; ++m) {
        const int m2 = 2 * m;
        double aa = static_cast<double>(m) * (b - m) * x /
                    ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c;
        if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c;
        if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < 1e-15) break;
    }
    return h;
}

// Regularized incomplete beta I_x(a, b).
double regularizedBeta(double x, double a, double b) {
    if (!(a > 0.0) || !(b > 0.0)) return 0.0;
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const double bt = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                               a * std::log(x) + b * std::log(1.0 - x));
    if (x < (a + 1.0) / (a + b + 2.0))
        return bt * betaContinuedFraction(a, b, x) / a;
    return 1.0 - bt * betaContinuedFraction(b, a, 1.0 - x) / b;
}

// Bisection for a monotone CDF on [lo, hi] with bracket expansion.
template <typename Cdf>
double solveQuantile(Cdf cdf, double p, double lo, double hi) {
    if (p <= 0.0) return lo;
    if (p >= 1.0) return hi;
    double a = lo, b = hi;
    if (b <= a) return a;
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (a + b);
        if (cdf(mid) < p)
            a = mid;
        else
            b = mid;
    }
    return 0.5 * (a + b);
}

} // namespace

const char* version() { return "distribution-0.2"; }

// ---------------------------------------------------------------- normal ----

double normalPdf(double x, double mu, double sigma) {
    if (!(sigma > 0.0)) return 0.0;
    const double z = (x - mu) / sigma;
    return std::exp(-0.5 * z * z) / (sigma * kSqrt2Pi);
}

double normalCdf(double x, double mu, double sigma) {
    if (!(sigma > 0.0)) return 0.0;
    return 0.5 * std::erfc(-(x - mu) / (sigma * kSqrt2));
}

double normalQuantile(double p, double mu, double sigma) {
    if (!(sigma > 0.0)) return 0.0;
    if (p <= 0.0) return -std::numeric_limits<double>::infinity();
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    // Acklam's rational approximation followed by one Halley step.
    static const double a[6] = {
        -3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
        1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
    static const double b[5] = {
        -5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
        6.680131188771972e+01,  -1.328068155288572e+01};
    static const double c[6] = {
        -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
        -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
    static const double d[4] = {
        7.784695709041462e-03, 3.224671290700398e-01,
        2.445134137142996e+00, 3.754408661907416e+00};
    const double plow = 0.02425;
    const double phigh = 1.0 - plow;
    double x = 0.0;
    if (p < plow) {
        const double q = std::sqrt(-2.0 * std::log(p));
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    } else if (p <= phigh) {
        const double q = p - 0.5;
        const double r = q * q;
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
    } else {
        const double q = std::sqrt(-2.0 * std::log(1.0 - p));
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }
    // Halley refinement using the CDF (erfc is accurate in the tails).
    for (int i = 0; i < 2; ++i) {
        const double e = normalCdf(x) - p;
        const double u = e * kSqrt2Pi * std::exp(0.5 * x * x);
        x -= u / (1.0 + 0.5 * x * u);
    }
    return mu + sigma * x;
}

// --------------------------------------------------------------- uniform ----

double uniformPdf(double x, double a, double b) {
    return (b <= a) ? 0.0 : ((x >= a && x <= b) ? 1.0 / (b - a) : 0.0);
}

double uniformCdf(double x, double a, double b) {
    if (b <= a) return 0.0;
    if (x <= a) return 0.0;
    if (x >= b) return 1.0;
    return (x - a) / (b - a);
}

double uniformQuantile(double p, double a, double b) {
    if (b <= a) return a;
    if (p <= 0.0) return a;
    if (p >= 1.0) return b;
    return a + p * (b - a);
}

// ----------------------------------------------------------- exponential ----

double exponentialPdf(double x, double lambda) {
    if (x < 0.0 || !(lambda > 0.0)) return 0.0;
    return lambda * std::exp(-lambda * x);
}

double exponentialCdf(double x, double lambda) {
    if (!(lambda > 0.0)) return 0.0;
    if (x <= 0.0) return 0.0;
    return -std::expm1(-lambda * x);
}

double exponentialQuantile(double p, double lambda) {
    if (!(lambda > 0.0)) return 0.0;
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    return -std::log1p(-p) / lambda;
}

// -------------------------------------------------------------- binomial ----

double binomialPmf(int k, int n, double p) {
    if (n < 0 || k < 0 || k > n || p < 0.0 || p > 1.0) return 0.0;
    if (p == 0.0) return (k == 0) ? 1.0 : 0.0;
    if (p == 1.0) return (k == n) ? 1.0 : 0.0;
    const double logC = std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
    return std::exp(logC + k * std::log(p) + (n - k) * std::log(1.0 - p));
}

double binomialCdf(int k, int n, double p) {
    if (n < 0 || p < 0.0 || p > 1.0) return 0.0;
    if (k < 0) return 0.0;
    if (k >= n) return 1.0;
    if (p == 0.0) return 1.0;
    if (p == 1.0) return 0.0;
    // P(X <= k) = I_{1-p}(n-k, k+1)
    return regularizedBeta(1.0 - p, n - k, k + 1.0);
}

int binomialQuantile(double q, int n, double p) {
    if (n <= 0 || q <= 0.0) return 0;
    if (q >= 1.0) return n;
    double total = 0.0;
    for (int k = 0; k <= n; ++k) {
        total += binomialPmf(k, n, p);
        if (total >= q) return k;
    }
    return n;
}

// ---------------------------------------------------------------- poisson ----

double poissonPmf(int k, double lambda) {
    if (k < 0 || lambda < 0.0) return 0.0;
    if (lambda == 0.0) return (k == 0) ? 1.0 : 0.0;
    return std::exp(-lambda + k * std::log(lambda) - std::lgamma(k + 1.0));
}

double poissonCdf(int k, double lambda) {
    if (k < 0 || lambda < 0.0) return 0.0;
    if (lambda == 0.0) return 1.0;
    // P(X <= k) = Q(k+1, lambda)
    return regularizedGammaQ(k + 1.0, lambda);
}

int poissonQuantile(double q, double lambda) {
    if (q <= 0.0 || lambda <= 0.0) return 0;
    if (q >= 1.0) return std::numeric_limits<int>::max();
    double pmf = std::exp(-lambda);
    double cdf = pmf;
    int k = 0;
    while (cdf < q && k < 1000000) {
        ++k;
        pmf *= lambda / static_cast<double>(k);
        cdf += pmf;
    }
    return k;
}

// ----------------------------------------------------- geometric / others ----

double geometricPmf(int k, double p) {
    if (k < 1 || p <= 0.0 || p > 1.0) return 0.0;
    if (p == 1.0) return (k == 1) ? 1.0 : 0.0;
    return p * std::pow(1.0 - p, k - 1);
}

double geometricCdf(int k, double p) {
    if (k < 1 || p <= 0.0 || p > 1.0) return 0.0;
    if (p == 1.0) return 1.0;
    return -std::expm1((k) * std::log1p(-p));
}

double negativeBinomialPmf(int k, int r, double p) {
    if (k < 0 || r < 1 || p <= 0.0 || p > 1.0) return 0.0;
    if (p == 1.0) return (k == 0) ? 1.0 : 0.0;
    const double logC = std::lgamma(k + r) - std::lgamma(k + 1.0) - std::lgamma(r);
    return std::exp(logC + r * std::log(p) + k * std::log(1.0 - p));
}

double hypergeometricPmf(int k, int N, int K, int n) {
    if (N < 0 || K < 0 || K > N || n < 0 || n > N) return 0.0;
    const int lo = std::max(0, n - (N - K));
    const int hi = std::min(n, K);
    if (k < lo || k > hi) return 0.0;
    const double logNum = (std::lgamma(K + 1.0) - std::lgamma(k + 1.0) - std::lgamma(K - k + 1.0)) +
                          (std::lgamma(N - K + 1.0) - std::lgamma(n - k + 1.0) -
                           std::lgamma(N - K - n + k + 1.0));
    const double logDen = std::lgamma(N + 1.0) - std::lgamma(n + 1.0) - std::lgamma(N - n + 1.0);
    return std::exp(logNum - logDen);
}

// ------------------------------------------------------------------ gamma ----

double gammaPdf(double x, double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0) || x < 0.0) return 0.0;
    if (x == 0.0) {
        if (shape == 1.0) return 1.0 / scale;
        if (shape < 1.0) return std::numeric_limits<double>::infinity();
        return 0.0;
    }
    const double logPdf = (shape - 1.0) * std::log(x) - x / scale -
                          std::lgamma(shape) - shape * std::log(scale);
    return std::exp(logPdf);
}

double gammaCdf(double x, double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0) || x <= 0.0) return 0.0;
    return regularizedGammaP(shape, x / scale);
}

double gammaQuantile(double p, double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0)) return 0.0;
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    double hi = std::max(1.0, shape * scale);
    int guard = 0;
    while (gammaCdf(hi, shape, scale) < p && guard++ < 1000) hi *= 2.0;
    return solveQuantile([&](double x) { return gammaCdf(x, shape, scale); }, p, 0.0, hi);
}

// ------------------------------------------------------------- chi-square ----

double chiSquarePdf(double x, double df) {
    return gammaPdf(x, 0.5 * df, 2.0);
}

double chiSquareCdf(double x, double df) {
    return gammaCdf(x, 0.5 * df, 2.0);
}

double chiSquareQuantile(double p, double df) {
    return gammaQuantile(p, 0.5 * df, 2.0);
}

// -------------------------------------------------------------- student t ----

double studentTPdf(double x, double df) {
    if (!(df > 0.0)) return 0.0;
    const double logNorm = std::lgamma(0.5 * (df + 1.0)) - std::lgamma(0.5 * df) -
                           0.5 * std::log(df * kPi);
    return std::exp(logNorm - 0.5 * (df + 1.0) * std::log1p(x * x / df));
}

double studentTCdf(double x, double df) {
    if (!(df > 0.0)) return 0.0;
    if (x == 0.0) return 0.5;
    const double t = df / (df + x * x);
    const double ib = regularizedBeta(t, 0.5 * df, 0.5);
    return (x > 0.0) ? 1.0 - 0.5 * ib : 0.5 * ib;
}

double studentTQuantile(double p, double df) {
    if (!(df > 0.0)) return 0.0;
    if (p <= 0.0) return -std::numeric_limits<double>::infinity();
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    if (p == 0.5) return 0.0;
    double lo = 0.0, hi = 1.0;
    int guard = 0;
    while (studentTCdf(hi, df) < p && guard++ < 1000) hi *= 2.0;
    lo = -hi;
    guard = 0;
    while (studentTCdf(lo, df) > p && guard++ < 1000) lo *= 2.0;
    return solveQuantile([&](double x) { return studentTCdf(x, df); }, p, lo, hi);
}

// ---------------------------------------------------------------------- F ----

double fPdf(double x, double d1, double d2) {
    if (!(d1 > 0.0) || !(d2 > 0.0) || x <= 0.0) return 0.0;
    const double logB = std::lgamma(0.5 * d1) + std::lgamma(0.5 * d2) -
                        std::lgamma(0.5 * (d1 + d2));
    const double logPdf = 0.5 * (d1 * std::log(d1) + d2 * std::log(d2) +
                                 (d1 - 2.0) * std::log(x) -
                                 (d1 + d2) * std::log(d1 * x + d2)) -
                          logB;
    return std::exp(logPdf);
}

double fCdf(double x, double d1, double d2) {
    if (!(d1 > 0.0) || !(d2 > 0.0) || x <= 0.0) return 0.0;
    const double y = (d1 * x) / (d1 * x + d2);
    return regularizedBeta(y, 0.5 * d1, 0.5 * d2);
}

double fQuantile(double p, double d1, double d2) {
    if (!(d1 > 0.0) || !(d2 > 0.0)) return 0.0;
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    double hi = 1.0;
    int guard = 0;
    while (fCdf(hi, d1, d2) < p && guard++ < 1000) hi *= 2.0;
    return solveQuantile([&](double x) { return fCdf(x, d1, d2); }, p, 0.0, hi);
}

// -------------------------------------------------------------- lognormal ----

double lognormalPdf(double x, double mu, double sigma) {
    if (!(sigma > 0.0) || x <= 0.0) return 0.0;
    const double z = (std::log(x) - mu) / sigma;
    return std::exp(-0.5 * z * z) / (x * sigma * kSqrt2Pi);
}

double lognormalCdf(double x, double mu, double sigma) {
    if (!(sigma > 0.0) || x <= 0.0) return 0.0;
    return normalCdf((std::log(x) - mu) / sigma);
}

double lognormalQuantile(double p, double mu, double sigma) {
    if (!(sigma > 0.0)) return 0.0;
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    return std::exp(mu + sigma * normalQuantile(p));
}

// --------------------------------------------------------------- logistic ----

double logisticPdf(double x, double mu, double s) {
    if (!(s > 0.0)) return 0.0;
    const double z = (x - mu) / s;
    const double e = std::exp(-std::fabs(z));
    const double denom = 1.0 + e;
    return e / (s * denom * denom);
}

double logisticCdf(double x, double mu, double s) {
    if (!(s > 0.0)) return 0.0;
    const double z = (x - mu) / s;
    if (z >= 0.0) return 1.0 / (1.0 + std::exp(-z));
    const double e = std::exp(z);
    return e / (1.0 + e);
}

double logisticQuantile(double p, double mu, double s) {
    if (!(s > 0.0)) return 0.0;
    if (p <= 0.0) return -std::numeric_limits<double>::infinity();
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    return mu + s * std::log(p / (1.0 - p));
}

// ------------------------------------------------------------------- beta ----

double betaPdf(double x, double a, double b) {
    if (!(a > 0.0) || !(b > 0.0) || x < 0.0 || x > 1.0) return 0.0;
    if (x == 0.0) {
        if (a == 1.0) return b;
        if (a < 1.0) return std::numeric_limits<double>::infinity();
        return 0.0;
    }
    if (x == 1.0) {
        if (b == 1.0) return a;
        if (b < 1.0) return std::numeric_limits<double>::infinity();
        return 0.0;
    }
    const double logB = std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
    return std::exp((a - 1.0) * std::log(x) + (b - 1.0) * std::log(1.0 - x) - logB);
}

double betaCdf(double x, double a, double b) {
    if (!(a > 0.0) || !(b > 0.0)) return 0.0;
    return regularizedBeta(x, a, b);
}

double betaQuantile(double p, double a, double b) {
    if (!(a > 0.0) || !(b > 0.0)) return 0.0;
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return 1.0;
    return solveQuantile([&](double x) { return betaCdf(x, a, b); }, p, 0.0, 1.0);
}

// ------------------------------------------------------------------- Rng ----

Rng::Rng(uint64_t seed) : state_(seed) {}

uint64_t Rng::nextU64() {
    uint64_t z = (state_ += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

double Rng::uniform() {
    return static_cast<double>(nextU64() >> 11) * (1.0 / 9007199254740992.0);
}

double Rng::normal(double mu, double sigma) {
    double u1 = uniform();
    const double u2 = uniform();
    if (!(u1 > 0.0)) u1 = 1e-300;
    const double r = std::sqrt(-2.0 * std::log(u1));
    return mu + sigma * r * std::cos(2.0 * kPi * u2);
}

double Rng::exponential(double lambda) {
    if (!(lambda > 0.0)) return 0.0;
    double u = uniform();
    if (u >= 1.0) u = 1.0 - 1e-16;
    return -std::log1p(-u) / lambda;
}

int Rng::binomial(int n, double p) {
    if (n <= 0 || !(p > 0.0)) return 0;
    if (p >= 1.0) return n;
    int k = 0;
    for (int i = 0; i < n; ++i)
        if (uniform() < p) ++k;
    return k;
}

int Rng::poisson(double lambda) {
    if (!(lambda > 0.0)) return 0;
    double acc = 0.0;
    int k = 0;
    for (;;) {
        double u = uniform();
        if (!(u > 0.0)) u = 1e-300;
        acc += -std::log(u);
        if (acc > lambda) break;
        ++k;
    }
    return k;
}

double Rng::gamma(double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0)) return 0.0;
    if (shape < 1.0) {
        double u = uniform();
        if (!(u > 0.0)) u = 1e-300;
        return gamma(shape + 1.0, 1.0) * std::pow(u, 1.0 / shape) * scale;
    }
    const double d = shape - 1.0 / 3.0;
    const double c = 1.0 / std::sqrt(9.0 * d);
    for (;;) {
        const double x = normal(0.0, 1.0);
        const double v0 = 1.0 + c * x;
        if (!(v0 > 0.0)) continue;
        const double v = v0 * v0 * v0;
        const double u = uniform();
        if (u < 1.0 - 0.0331 * x * x * x * x)
            return d * v * scale;
        if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v)))
            return d * v * scale;
    }
}

std::vector<double> sampleNormal(Rng& rng, size_t n, double mu, double sigma) {
    std::vector<double> out(n);
    for (double& v : out) v = rng.normal(mu, sigma);
    return out;
}

std::vector<double> sampleUniform(Rng& rng, size_t n, double a, double b) {
    std::vector<double> out(n);
    for (double& v : out) v = a + (b - a) * rng.uniform();
    return out;
}

// ---- additional discrete distributions ----

double geometricQuantile(double q, double p) {
    if (!(p > 0.0) || p > 1.0 || !(q > 0.0)) return 0.0;
    if (q >= 1.0) return std::numeric_limits<double>::infinity();
    if (p == 1.0) return 1.0;
    return std::ceil(std::log1p(-q) / std::log1p(-p));
}

double negativeBinomialCdf(int k, int r, double p) {
    if (k < 0 || r < 1 || !(p > 0.0) || p > 1.0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i <= k; ++i) sum += negativeBinomialPmf(i, r, p);
    return std::min(1.0, sum);
}

int negativeBinomialQuantile(double q, int r, double p) {
    if (r < 1 || !(p > 0.0) || p > 1.0 || !(q > 0.0)) return -1;
    if (q >= 1.0) return std::numeric_limits<int>::max();
    double sum = 0.0;
    for (int k = 0; k < 1000000; ++k) {
        sum += negativeBinomialPmf(k, r, p);
        if (sum >= q) return k;
    }
    return -1;
}

double hypergeometricCdf(int k, int N, int K, int n) {
    if (N < 0 || K < 0 || K > N || n < 0 || n > N) return 0.0;
    const int lo = std::max(0, n - (N - K));
    const int hi = std::min(std::min(n, K), k);
    double sum = 0.0;
    for (int i = lo; i <= hi; ++i) sum += hypergeometricPmf(i, N, K, n);
    return std::min(1.0, sum);
}

int hypergeometricQuantile(double q, int N, int K, int n) {
    if (N < 0 || K < 0 || K > N || n < 0 || n > N || !(q > 0.0)) return -1;
    if (q >= 1.0) return std::min(n, K);
    const int lo = std::max(0, n - (N - K));
    const int hi = std::min(n, K);
    double sum = 0.0;
    for (int k = lo; k <= hi; ++k) {
        sum += hypergeometricPmf(k, N, K, n);
        if (sum >= q) return k;
    }
    return hi;
}

double bernoulliPmf(int k, double p) {
    if (!(p >= 0.0) || p > 1.0) return 0.0;
    if (k == 0) return 1.0 - p;
    if (k == 1) return p;
    return 0.0;
}

double bernoulliCdf(int k, double p) {
    if (!(p >= 0.0) || p > 1.0) return 0.0;
    if (k < 0) return 0.0;
    if (k < 1) return 1.0 - p;
    return 1.0;
}

double discreteUniformPmf(int k, int a, int b) {
    if (b < a || k < a || k > b) return 0.0;
    return 1.0 / static_cast<double>(b - a + 1);
}

double discreteUniformCdf(int k, int a, int b) {
    if (b < a || k < a) return 0.0;
    if (k >= b) return 1.0;
    return static_cast<double>(k - a + 1) / static_cast<double>(b - a + 1);
}

int discreteUniformQuantile(double q, int a, int b) {
    if (b < a) return a;
    if (!(q > 0.0)) return a;
    if (q >= 1.0) return b;
    const double n = static_cast<double>(b - a + 1);
    int k = a + static_cast<int>(std::ceil(q * n)) - 1;
    return std::max(a, std::min(b, k));
}

// ---- additional continuous distributions ----

double weibullPdf(double x, double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0) || x < 0.0) return 0.0;
    if (x == 0.0) return shape == 1.0 ? 1.0 / scale
                                      : (shape > 1.0 ? 0.0
                                                     : std::numeric_limits<double>::infinity());
    const double z = x / scale;
    return (shape / scale) * std::pow(z, shape - 1.0) * std::exp(-std::pow(z, shape));
}

double weibullCdf(double x, double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0) || x <= 0.0) return 0.0;
    return -std::expm1(-std::pow(x / scale, shape));
}

double weibullQuantile(double p, double shape, double scale) {
    if (!(shape > 0.0) || !(scale > 0.0) || p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    return scale * std::pow(-std::log1p(-p), 1.0 / shape);
}

double cauchyPdf(double x, double x0, double gamma) {
    if (!(gamma > 0.0)) return 0.0;
    const double z = (x - x0) / gamma;
    return 1.0 / (kPi * gamma * (1.0 + z * z));
}

double cauchyCdf(double x, double x0, double gamma) {
    if (!(gamma > 0.0)) return 0.0;
    return 0.5 + std::atan((x - x0) / gamma) / kPi;
}

double cauchyQuantile(double p, double x0, double gamma) {
    if (!(gamma > 0.0)) return 0.0;
    if (p <= 0.0) return -std::numeric_limits<double>::infinity();
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    return x0 + gamma * std::tan(kPi * (p - 0.5));
}

double laplacePdf(double x, double mu, double b) {
    if (!(b > 0.0)) return 0.0;
    return std::exp(-std::fabs(x - mu) / b) / (2.0 * b);
}

double laplaceCdf(double x, double mu, double b) {
    if (!(b > 0.0)) return 0.0;
    if (x < mu) return 0.5 * std::exp((x - mu) / b);
    return 1.0 - 0.5 * std::exp(-(x - mu) / b);
}

double laplaceQuantile(double p, double mu, double b) {
    if (!(b > 0.0)) return 0.0;
    if (p <= 0.0) return -std::numeric_limits<double>::infinity();
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    if (p < 0.5) return mu + b * std::log(2.0 * p);
    return mu - b * std::log(2.0 * (1.0 - p));
}

double rayleighPdf(double x, double sigma) {
    if (!(sigma > 0.0) || x < 0.0) return 0.0;
    const double z = x / sigma;
    return (z / sigma) * std::exp(-0.5 * z * z);
}

double rayleighCdf(double x, double sigma) {
    if (!(sigma > 0.0) || x <= 0.0) return 0.0;
    const double z = x / sigma;
    return -std::expm1(-0.5 * z * z);
}

double rayleighQuantile(double p, double sigma) {
    if (!(sigma > 0.0) || p <= 0.0) return 0.0;
    if (p >= 1.0) return std::numeric_limits<double>::infinity();
    return sigma * std::sqrt(-2.0 * std::log1p(-p));
}

double triangularPdf(double x, double a, double b, double c) {
    if (!(b > a) || c < a || c > b) return 0.0;
    if (x < a || x > b) return 0.0;
    const double w = b - a;
    if (x < c) return 2.0 * (x - a) / (w * (c - a));
    if (x > c) return 2.0 * (b - x) / (w * (b - c));
    return 2.0 / w;  // apex: both branches meet here
}

double triangularCdf(double x, double a, double b, double c) {
    if (!(b > a) || c < a || c > b) return 0.0;
    if (x <= a) return 0.0;
    if (x >= b) return 1.0;
    const double w = b - a;
    if (x <= c) {
        if (c == a) return 0.0;
        const double t = x - a;
        return t * t / (w * (c - a));
    }
    if (c == b) return 1.0;
    const double t = b - x;
    return 1.0 - t * t / (w * (b - c));
}

double triangularQuantile(double p, double a, double b, double c) {
    if (!(b > a) || c < a || c > b || p <= 0.0) return a;
    if (p >= 1.0) return b;
    const double w = b - a;
    const double fc = (c - a) / w;
    if (p < fc) return a + std::sqrt(p * w * (c - a));
    return b - std::sqrt((1.0 - p) * w * (b - c));
}

// ---- family-tagged dispatch ----

namespace {

double param(const std::vector<double>& v, size_t i, double def) {
    return i < v.size() ? v[i] : def;
}

bool isInt(double v) { return std::isfinite(v) && v == std::floor(v); }

bool arityIn(size_t n, size_t lo, size_t hi) { return n >= lo && n <= hi; }

} // namespace

const char* familyName(Family family) {
    switch (family) {
    case Family::Normal: return "normal";
    case Family::Uniform: return "uniform";
    case Family::Exponential: return "exponential";
    case Family::Binomial: return "binomial";
    case Family::Poisson: return "poisson";
    case Family::Geometric: return "geometric";
    case Family::NegativeBinomial: return "negativebinomial";
    case Family::Hypergeometric: return "hypergeometric";
    case Family::Gamma: return "gamma";
    case Family::ChiSquare: return "chisquare";
    case Family::StudentT: return "studentt";
    case Family::F: return "f";
    case Family::LogNormal: return "lognormal";
    case Family::Logistic: return "logistic";
    case Family::Beta: return "beta";
    case Family::Weibull: return "weibull";
    case Family::Cauchy: return "cauchy";
    case Family::Laplace: return "laplace";
    case Family::Rayleigh: return "rayleigh";
    case Family::Triangular: return "triangular";
    case Family::Bernoulli: return "bernoulli";
    case Family::DiscreteUniform: return "discreteuniform";
    }
    return "unknown";
}

bool familyFromName(const std::string& name, const std::vector<double>& params,
                    Distribution& out) {
    std::string key;
    for (char ch : name) {
        if (std::isalnum(static_cast<unsigned char>(ch)))
            key += static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    }
    struct Entry { const char* name; Family family; size_t minArity; size_t maxArity; };
    static const Entry kTable[] = {
        {"normal", Family::Normal, 0, 2}, {"gauss", Family::Normal, 0, 2},
        {"gaussian", Family::Normal, 0, 2}, {"uniform", Family::Uniform, 0, 2},
        {"exponential", Family::Exponential, 0, 1}, {"exp", Family::Exponential, 0, 1},
        {"binomial", Family::Binomial, 2, 2}, {"binom", Family::Binomial, 2, 2},
        {"poisson", Family::Poisson, 1, 1}, {"geometric", Family::Geometric, 1, 1},
        {"geom", Family::Geometric, 1, 1},
        {"negativebinomial", Family::NegativeBinomial, 2, 2},
        {"negbinomial", Family::NegativeBinomial, 2, 2},
        {"nbinomial", Family::NegativeBinomial, 2, 2},
        {"hypergeometric", Family::Hypergeometric, 3, 3},
        {"gamma", Family::Gamma, 1, 2}, {"chisquare", Family::ChiSquare, 1, 1},
        {"chi2", Family::ChiSquare, 1, 1}, {"studentt", Family::StudentT, 1, 1},
        {"t", Family::StudentT, 1, 1}, {"f", Family::F, 2, 2},
        {"lognormal", Family::LogNormal, 0, 2}, {"logistic", Family::Logistic, 0, 2},
        {"beta", Family::Beta, 2, 2}, {"weibull", Family::Weibull, 1, 2},
        {"cauchy", Family::Cauchy, 0, 2}, {"laplace", Family::Laplace, 0, 2},
        {"rayleigh", Family::Rayleigh, 0, 1}, {"triangular", Family::Triangular, 3, 3},
        {"bernoulli", Family::Bernoulli, 1, 1},
        {"discreteuniform", Family::DiscreteUniform, 2, 2},
        {"discrete", Family::DiscreteUniform, 2, 2},
    };
    for (const Entry& e : kTable) {
        if (key != e.name) continue;
        if (!arityIn(params.size(), e.minArity, e.maxArity)) return false;
        Distribution d;
        d.family = e.family;
        d.params = params;
        if (!d.valid()) return false;
        out = d;
        return true;
    }
    return false;
}

bool Distribution::valid() const {
    const size_t n = params.size();
    switch (family) {
    case Family::Normal:
        return n <= 2 && (n < 2 || params[1] > 0.0);
    case Family::Uniform:
        return n <= 2 && (n < 2 || params[1] > params[0]);
    case Family::Exponential:
        return n <= 1 && (n < 1 || params[0] > 0.0);
    case Family::Binomial:
        return n == 2 && isInt(params[0]) && params[0] >= 0.0 && params[1] >= 0.0 &&
               params[1] <= 1.0;
    case Family::Poisson:
        return n == 1 && params[0] >= 0.0;
    case Family::Geometric:
        return n == 1 && params[0] > 0.0 && params[0] <= 1.0;
    case Family::NegativeBinomial:
        return n == 2 && isInt(params[0]) && params[0] >= 1.0 && params[1] > 0.0 &&
               params[1] <= 1.0;
    case Family::Hypergeometric:
        return n == 3 && isInt(params[0]) && isInt(params[1]) && isInt(params[2]) &&
               params[0] >= 0.0 && params[1] >= 0.0 && params[1] <= params[0] &&
               params[2] >= 0.0 && params[2] <= params[0];
    case Family::Gamma:
        return n >= 1 && n <= 2 && params[0] > 0.0 && (n < 2 || params[1] > 0.0);
    case Family::ChiSquare:
    case Family::StudentT:
        return n == 1 && params[0] > 0.0;
    case Family::F:
        return n == 2 && params[0] > 0.0 && params[1] > 0.0;
    case Family::LogNormal:
    case Family::Logistic:
        return n <= 2 && (n < 2 || params[1] > 0.0);
    case Family::Beta:
        return n == 2 && params[0] > 0.0 && params[1] > 0.0;
    case Family::Weibull:
        return n >= 1 && n <= 2 && params[0] > 0.0 && (n < 2 || params[1] > 0.0);
    case Family::Cauchy:
    case Family::Laplace:
        return n <= 2 && (n < 2 || params[1] > 0.0);
    case Family::Rayleigh:
        return n <= 1 && (n < 1 || params[0] > 0.0);
    case Family::Triangular:
        return n == 3 && params[1] > params[0] && params[2] >= params[0] &&
               params[2] <= params[1];
    case Family::Bernoulli:
        return n == 1 && params[0] >= 0.0 && params[0] <= 1.0;
    case Family::DiscreteUniform:
        return n == 2 && isInt(params[0]) && isInt(params[1]) && params[1] >= params[0];
    }
    return false;
}

double Distribution::pdf(double x) const {
    const auto& v = params;
    switch (family) {
    case Family::Normal: return normalPdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Uniform: return uniformPdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Exponential: return exponentialPdf(x, param(v, 0, 1.0));
    case Family::Binomial:
        return binomialPmf(static_cast<int>(x), static_cast<int>(param(v, 0, 0)),
                           param(v, 1, 0.5));
    case Family::Poisson: return poissonPmf(static_cast<int>(x), param(v, 0, 1.0));
    case Family::Geometric: return geometricPmf(static_cast<int>(x), param(v, 0, 0.5));
    case Family::NegativeBinomial:
        return negativeBinomialPmf(static_cast<int>(x), static_cast<int>(param(v, 0, 1)),
                                   param(v, 1, 0.5));
    case Family::Hypergeometric:
        return hypergeometricPmf(static_cast<int>(x), static_cast<int>(param(v, 0, 0)),
                                 static_cast<int>(param(v, 1, 0)),
                                 static_cast<int>(param(v, 2, 0)));
    case Family::Gamma: return gammaPdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::ChiSquare: return chiSquarePdf(x, param(v, 0, 1.0));
    case Family::StudentT: return studentTPdf(x, param(v, 0, 1.0));
    case Family::F: return fPdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::LogNormal: return lognormalPdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Logistic: return logisticPdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Beta: return betaPdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Weibull: return weibullPdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Cauchy: return cauchyPdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Laplace: return laplacePdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Rayleigh: return rayleighPdf(x, param(v, 0, 1.0));
    case Family::Triangular:
        return triangularPdf(x, param(v, 0, 0.0), param(v, 1, 1.0), param(v, 2, 0.5));
    case Family::Bernoulli: return bernoulliPmf(static_cast<int>(x), param(v, 0, 0.5));
    case Family::DiscreteUniform:
        return discreteUniformPmf(static_cast<int>(x), static_cast<int>(param(v, 0, 0)),
                                  static_cast<int>(param(v, 1, 0)));
    }
    return 0.0;
}

double Distribution::cdf(double x) const {
    const auto& v = params;
    switch (family) {
    case Family::Normal: return normalCdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Uniform: return uniformCdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Exponential: return exponentialCdf(x, param(v, 0, 1.0));
    case Family::Binomial:
        return binomialCdf(static_cast<int>(x), static_cast<int>(param(v, 0, 0)),
                           param(v, 1, 0.5));
    case Family::Poisson: return poissonCdf(static_cast<int>(x), param(v, 0, 1.0));
    case Family::Geometric: return geometricCdf(static_cast<int>(x), param(v, 0, 0.5));
    case Family::NegativeBinomial:
        return negativeBinomialCdf(static_cast<int>(x), static_cast<int>(param(v, 0, 1)),
                                   param(v, 1, 0.5));
    case Family::Hypergeometric:
        return hypergeometricCdf(static_cast<int>(x), static_cast<int>(param(v, 0, 0)),
                                 static_cast<int>(param(v, 1, 0)),
                                 static_cast<int>(param(v, 2, 0)));
    case Family::Gamma: return gammaCdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::ChiSquare: return chiSquareCdf(x, param(v, 0, 1.0));
    case Family::StudentT: return studentTCdf(x, param(v, 0, 1.0));
    case Family::F: return fCdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::LogNormal: return lognormalCdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Logistic: return logisticCdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Beta: return betaCdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Weibull: return weibullCdf(x, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Cauchy: return cauchyCdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Laplace: return laplaceCdf(x, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Rayleigh: return rayleighCdf(x, param(v, 0, 1.0));
    case Family::Triangular:
        return triangularCdf(x, param(v, 0, 0.0), param(v, 1, 1.0), param(v, 2, 0.5));
    case Family::Bernoulli: return bernoulliCdf(static_cast<int>(x), param(v, 0, 0.5));
    case Family::DiscreteUniform:
        return discreteUniformCdf(static_cast<int>(x), static_cast<int>(param(v, 0, 0)),
                                  static_cast<int>(param(v, 1, 0)));
    }
    return 0.0;
}

double Distribution::quantile(double p) const {
    const auto& v = params;
    switch (family) {
    case Family::Normal: return normalQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Uniform: return uniformQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Exponential: return exponentialQuantile(p, param(v, 0, 1.0));
    case Family::Binomial:
        return binomialQuantile(p, static_cast<int>(param(v, 0, 0)), param(v, 1, 0.5));
    case Family::Poisson: return poissonQuantile(p, param(v, 0, 1.0));
    case Family::Geometric: return geometricQuantile(p, param(v, 0, 0.5));
    case Family::NegativeBinomial:
        return negativeBinomialQuantile(p, static_cast<int>(param(v, 0, 1)),
                                        param(v, 1, 0.5));
    case Family::Hypergeometric:
        return hypergeometricQuantile(p, static_cast<int>(param(v, 0, 0)),
                                      static_cast<int>(param(v, 1, 0)),
                                      static_cast<int>(param(v, 2, 0)));
    case Family::Gamma: return gammaQuantile(p, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::ChiSquare: return chiSquareQuantile(p, param(v, 0, 1.0));
    case Family::StudentT: return studentTQuantile(p, param(v, 0, 1.0));
    case Family::F: return fQuantile(p, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::LogNormal: return lognormalQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Logistic: return logisticQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Beta: return betaQuantile(p, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Weibull: return weibullQuantile(p, param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Cauchy: return cauchyQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Laplace: return laplaceQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Rayleigh: return rayleighQuantile(p, param(v, 0, 1.0));
    case Family::Triangular:
        return triangularQuantile(p, param(v, 0, 0.0), param(v, 1, 1.0), param(v, 2, 0.5));
    case Family::Bernoulli: {
        const double pr = param(v, 0, 0.5);
        if (p <= 0.0) return 0.0;
        return p <= 1.0 - pr ? 0.0 : 1.0;
    }
    case Family::DiscreteUniform:
        return discreteUniformQuantile(p, static_cast<int>(param(v, 0, 0)),
                                       static_cast<int>(param(v, 1, 0)));
    }
    return 0.0;
}

double Distribution::mean() const {
    const auto& v = params;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    switch (family) {
    case Family::Normal: return param(v, 0, 0.0);
    case Family::Uniform: return 0.5 * (param(v, 0, 0.0) + param(v, 1, 1.0));
    case Family::Exponential: return 1.0 / param(v, 0, 1.0);
    case Family::Binomial: return param(v, 0, 0.0) * param(v, 1, 0.5);
    case Family::Poisson: return param(v, 0, 1.0);
    case Family::Geometric: return 1.0 / param(v, 0, 0.5);
    case Family::NegativeBinomial: {
        const double r = param(v, 0, 1.0), p = param(v, 1, 0.5);
        return r * (1.0 - p) / p;
    }
    case Family::Hypergeometric:
        return param(v, 2, 0.0) * param(v, 1, 0.0) / std::max(1.0, param(v, 0, 1.0));
    case Family::Gamma: return param(v, 0, 1.0) * param(v, 1, 1.0);
    case Family::ChiSquare: return param(v, 0, 1.0);
    case Family::StudentT: return param(v, 0, 1.0) > 1.0 ? 0.0 : nan;
    case Family::F: {
        const double d2 = param(v, 1, 1.0);
        return d2 > 2.0 ? d2 / (d2 - 2.0) : nan;
    }
    case Family::LogNormal: {
        const double mu = param(v, 0, 0.0), s = param(v, 1, 1.0);
        return std::exp(mu + 0.5 * s * s);
    }
    case Family::Logistic: return param(v, 0, 0.0);
    case Family::Beta: {
        const double a = param(v, 0, 1.0), b = param(v, 1, 1.0);
        return a / (a + b);
    }
    case Family::Weibull:
        return param(v, 1, 1.0) * std::tgamma(1.0 + 1.0 / param(v, 0, 1.0));
    case Family::Cauchy: return nan;
    case Family::Laplace: return param(v, 0, 0.0);
    case Family::Rayleigh: return param(v, 0, 1.0) * std::sqrt(kPi / 2.0);
    case Family::Triangular:
        return (param(v, 0, 0.0) + param(v, 1, 1.0) + param(v, 2, 0.5)) / 3.0;
    case Family::Bernoulli: return param(v, 0, 0.5);
    case Family::DiscreteUniform:
        return 0.5 * (param(v, 0, 0.0) + param(v, 1, 0.0));
    }
    return nan;
}

double Distribution::variance() const {
    const auto& v = params;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    switch (family) {
    case Family::Normal: {
        const double s = param(v, 1, 1.0);
        return s * s;
    }
    case Family::Uniform: {
        const double w = param(v, 1, 1.0) - param(v, 0, 0.0);
        return w * w / 12.0;
    }
    case Family::Exponential: {
        const double l = param(v, 0, 1.0);
        return 1.0 / (l * l);
    }
    case Family::Binomial: {
        const double p = param(v, 1, 0.5);
        return param(v, 0, 0.0) * p * (1.0 - p);
    }
    case Family::Poisson: return param(v, 0, 1.0);
    case Family::Geometric: {
        const double p = param(v, 0, 0.5);
        return (1.0 - p) / (p * p);
    }
    case Family::NegativeBinomial: {
        const double r = param(v, 0, 1.0), p = param(v, 1, 0.5);
        return r * (1.0 - p) / (p * p);
    }
    case Family::Hypergeometric: {
        const double N = param(v, 0, 1.0), K = param(v, 1, 0.0), n = param(v, 2, 0.0);
        if (N <= 1.0) return 0.0;
        const double f = K / N;
        return n * f * (1.0 - f) * (N - n) / (N - 1.0);
    }
    case Family::Gamma: {
        const double s = param(v, 1, 1.0);
        return param(v, 0, 1.0) * s * s;
    }
    case Family::ChiSquare: return 2.0 * param(v, 0, 1.0);
    case Family::StudentT: {
        const double df = param(v, 0, 1.0);
        return df > 2.0 ? df / (df - 2.0) : nan;
    }
    case Family::F: {
        const double d1 = param(v, 0, 1.0), d2 = param(v, 1, 1.0);
        if (!(d2 > 4.0)) return nan;
        return 2.0 * d2 * d2 * (d1 + d2 - 2.0) / (d1 * (d2 - 2.0) * (d2 - 2.0) * (d2 - 4.0));
    }
    case Family::LogNormal: {
        const double mu = param(v, 0, 0.0), s = param(v, 1, 1.0);
        return std::expm1(s * s) * std::exp(2.0 * mu + s * s);
    }
    case Family::Logistic: {
        const double s = param(v, 1, 1.0);
        return s * s * kPi * kPi / 3.0;
    }
    case Family::Beta: {
        const double a = param(v, 0, 1.0), b = param(v, 1, 1.0);
        return a * b / ((a + b) * (a + b) * (a + b + 1.0));
    }
    case Family::Weibull: {
        const double k = param(v, 0, 1.0), l = param(v, 1, 1.0);
        const double g1 = std::tgamma(1.0 + 1.0 / k);
        const double g2 = std::tgamma(1.0 + 2.0 / k);
        return l * l * (g2 - g1 * g1);
    }
    case Family::Cauchy: return nan;
    case Family::Laplace: {
        const double b = param(v, 1, 1.0);
        return 2.0 * b * b;
    }
    case Family::Rayleigh: {
        const double s = param(v, 0, 1.0);
        return (2.0 - kPi / 2.0) * s * s;
    }
    case Family::Triangular: {
        const double a = param(v, 0, 0.0), b = param(v, 1, 1.0), c = param(v, 2, 0.5);
        return (a * a + b * b + c * c - a * b - a * c - b * c) / 18.0;
    }
    case Family::Bernoulli: {
        const double p = param(v, 0, 0.5);
        return p * (1.0 - p);
    }
    case Family::DiscreteUniform: {
        const double size = param(v, 1, 0.0) - param(v, 0, 0.0) + 1.0;
        return (size * size - 1.0) / 12.0;
    }
    }
    return nan;
}

double Distribution::sample(Rng& rng) const {
    const auto& v = params;
    switch (family) {
    case Family::Normal: return rng.normal(param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Uniform:
        return param(v, 0, 0.0) + (param(v, 1, 1.0) - param(v, 0, 0.0)) * rng.uniform();
    case Family::Exponential: return rng.exponential(param(v, 0, 1.0));
    case Family::Binomial:
        return rng.binomial(static_cast<int>(param(v, 0, 0)), param(v, 1, 0.5));
    case Family::Poisson: return rng.poisson(param(v, 0, 1.0));
    case Family::Geometric: {
        double u = rng.uniform();
        if (!(u > 0.0)) u = 1e-300;
        return std::ceil(std::log(u) / std::log1p(-param(v, 0, 0.5)));
    }
    case Family::NegativeBinomial: {
        const int r = static_cast<int>(param(v, 0, 1));
        const double p = param(v, 1, 0.5);
        double failures = 0.0;
        for (int i = 0; i < r; ++i) {
            double u = rng.uniform();
            if (!(u > 0.0)) u = 1e-300;
            failures += std::ceil(std::log(u) / std::log1p(-p)) - 1.0;
        }
        return failures;
    }
    case Family::Hypergeometric: {
        int N = static_cast<int>(param(v, 0, 0)), K = static_cast<int>(param(v, 1, 0));
        const int n = static_cast<int>(param(v, 2, 0));
        int hits = 0;
        for (int i = 0; i < n; ++i) {
            if (rng.uniform() * static_cast<double>(N) < static_cast<double>(K)) {
                ++hits;
                --K;
            }
            --N;
        }
        return hits;
    }
    case Family::Gamma: return rng.gamma(param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::ChiSquare: return rng.gamma(0.5 * param(v, 0, 1.0), 2.0);
    case Family::StudentT:
        return rng.normal() / std::sqrt(rng.gamma(0.5 * param(v, 0, 1.0), 2.0) /
                                        param(v, 0, 1.0));
    case Family::F: {
        const double d1 = param(v, 0, 1.0), d2 = param(v, 1, 1.0);
        return (rng.gamma(0.5 * d1, 2.0) / d1) / (rng.gamma(0.5 * d2, 2.0) / d2);
    }
    case Family::LogNormal:
        return std::exp(rng.normal(param(v, 0, 0.0), param(v, 1, 1.0)));
    case Family::Logistic:
        return logisticQuantile(rng.uniform(), param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Beta: {
        const double a = rng.gamma(param(v, 0, 1.0), 1.0);
        const double b = rng.gamma(param(v, 1, 1.0), 1.0);
        return a + b > 0.0 ? a / (a + b) : 0.5;
    }
    case Family::Weibull:
        return weibullQuantile(rng.uniform(), param(v, 0, 1.0), param(v, 1, 1.0));
    case Family::Cauchy:
        return cauchyQuantile(rng.uniform(), param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Laplace:
        return laplaceQuantile(rng.uniform(), param(v, 0, 0.0), param(v, 1, 1.0));
    case Family::Rayleigh: return rayleighQuantile(rng.uniform(), param(v, 0, 1.0));
    case Family::Triangular:
        return triangularQuantile(rng.uniform(), param(v, 0, 0.0), param(v, 1, 1.0),
                                  param(v, 2, 0.5));
    case Family::Bernoulli: return rng.uniform() < param(v, 0, 0.5) ? 1.0 : 0.0;
    case Family::DiscreteUniform: {
        const int a = static_cast<int>(param(v, 0, 0)), b = static_cast<int>(param(v, 1, 0));
        const int k = a + static_cast<int>(rng.uniform() * static_cast<double>(b - a + 1));
        return std::min(b, k);
    }
    }
    return 0.0;
}

// ---- parameter estimation ----

NormalFit fitNormal(const std::vector<double>& xs) {
    NormalFit r;
    if (xs.empty()) return r;
    double s = 0.0;
    for (double x : xs) s += x;
    const double mu = s / static_cast<double>(xs.size());
    double v = 0.0;
    for (double x : xs) {
        const double d = x - mu;
        v += d * d;
    }
    v /= static_cast<double>(xs.size());
    r.mu = mu;
    r.sigma = std::sqrt(v);
    r.ok = true;
    return r;
}

ExponentialFit fitExponential(const std::vector<double>& xs) {
    ExponentialFit r;
    if (xs.empty()) return r;
    double s = 0.0;
    for (double x : xs) {
        if (x < 0.0 || !std::isfinite(x)) return r;
        s += x;
    }
    if (!(s > 0.0)) return r;
    r.lambda = static_cast<double>(xs.size()) / s;
    r.ok = true;
    return r;
}

BinomialFit fitBinomial(const std::vector<double>& counts, int n) {
    BinomialFit r;
    if (counts.empty() || n <= 0) return r;
    double total = 0.0;
    for (double c : counts) {
        if (!isInt(c) || c < 0.0 || c > static_cast<double>(n)) return r;
        total += c;
    }
    r.n = n;
    r.p = total / (static_cast<double>(n) * static_cast<double>(counts.size()));
    r.ok = true;
    return r;
}

PoissonFit fitPoisson(const std::vector<double>& counts) {
    PoissonFit r;
    if (counts.empty()) return r;
    double total = 0.0;
    for (double c : counts) {
        if (!isInt(c) || c < 0.0) return r;
        total += c;
    }
    r.lambda = total / static_cast<double>(counts.size());
    r.ok = true;
    return r;
}

WeibullFit fitWeibull(const std::vector<double>& xs) {
    WeibullFit r;
    if (xs.size() < 2) return r;
    double meanLn = 0.0;
    bool distinct = false;
    for (std::size_t i = 0; i < xs.size(); ++i) {
        if (!(xs[i] > 0.0) || !std::isfinite(xs[i])) return r;
        meanLn += std::log(xs[i]);
        if (i > 0 && xs[i] != xs[0]) distinct = true;
    }
    if (!distinct) return r;
    meanLn /= static_cast<double>(xs.size());
    // g(k) = sum(x^k ln x)/sum(x^k) - 1/k - mean(ln x), strictly increasing
    auto g = [&](double k) {
        double a = 0.0, b = 0.0;
        for (double x : xs) {
            const double xk = std::pow(x, k);
            a += xk * std::log(x);
            b += xk;
        }
        return a / b - 1.0 / k - meanLn;
    };
    double lo = 0.05, hi = 2.0;
    int expand = 0;
    while (g(lo) > 0.0 && expand < 20) {
        lo *= 0.5;
        ++expand;
    }
    expand = 0;
    while (g(hi) < 0.0 && expand < 20) {
        hi *= 2.0;
        ++expand;
    }
    if (g(lo) > 0.0 || g(hi) < 0.0) return r;
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (g(mid) < 0.0) lo = mid;
        else hi = mid;
    }
    const double k = 0.5 * (lo + hi);
    double xk = 0.0;
    for (double x : xs) xk += std::pow(x, k);
    r.shape = k;
    r.scale = std::pow(xk / static_cast<double>(xs.size()), 1.0 / k);
    r.ok = r.shape > 0.0 && r.scale > 0.0 && std::isfinite(r.shape) &&
            std::isfinite(r.scale);
    return r;
}

std::vector<double> sampleDistribution(Rng& rng, const Distribution& dist, size_t n) {
    std::vector<double> out(n, 0.0);
    if (!dist.valid()) return out;
    for (double& v : out) v = dist.sample(rng);
    return out;
}

std::vector<double> sampleExponential(Rng& rng, size_t n, double lambda) {
    std::vector<double> out(n);
    for (double& v : out) v = rng.exponential(lambda);
    return out;
}

} // namespace distribution
} // namespace cao2
