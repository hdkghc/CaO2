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
#include <cmath>
#include <limits>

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

std::vector<double> sampleExponential(Rng& rng, size_t n, double lambda) {
    std::vector<double> out(n);
    for (double& v : out) v = rng.exponential(lambda);
    return out;
}

} // namespace distribution
} // namespace cao2
