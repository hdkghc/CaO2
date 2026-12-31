/** @file src/statistics.cpp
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
#include "cao2/statistics/statistics.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace cao2 {
namespace statistics {

namespace {

std::vector<double> sortedCopy(const std::vector<double>& xs) {
    std::vector<double> t = xs;
    std::sort(t.begin(), t.end());
    return t;
}

double quantileSorted(const std::vector<double>& t, double p) {
    if (t.empty()) return 0.0;
    if (p <= 0.0) return t.front();
    if (p >= 1.0) return t.back();
    const size_t n = t.size();
    if (n == 1) return t[0];
    const double h = p * static_cast<double>(n - 1);
    const size_t lo = static_cast<size_t>(std::floor(h));
    const size_t hi = std::min(lo + 1, n - 1);
    const double frac = h - static_cast<double>(lo);
    return t[lo] + frac * (t[hi] - t[lo]);
}

double rSquared(const std::vector<double>& ys, const std::vector<double>& pred) {
    const size_t n = ys.size();
    double meanY = 0.0;
    for (double y : ys) meanY += y;
    if (n) meanY /= static_cast<double>(n);
    double ssRes = 0.0, ssTot = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double e = ys[i] - pred[i];
        const double d = ys[i] - meanY;
        ssRes += e * e;
        ssTot += d * d;
    }
    if (ssTot == 0.0) return (ssRes == 0.0) ? 1.0 : 0.0;
    return 1.0 - ssRes / ssTot;
}

} // namespace

const char* version() { return "statistics-0.2"; }

double sum(const std::vector<double>& xs) {
    double s = 0.0;
    for (double v : xs) s += v;
    return s;
}

double mean(const std::vector<double>& xs) {
    if (xs.empty()) return 0.0;
    return sum(xs) / static_cast<double>(xs.size());
}

double median(const std::vector<double>& xs) {
    if (xs.empty()) return 0.0;
    const std::vector<double> t = sortedCopy(xs);
    const size_t n = t.size();
    if (n % 2) return t[n / 2];
    return 0.5 * (t[n / 2 - 1] + t[n / 2]);
}

double weightedMean(const std::vector<double>& xs, const std::vector<double>& weights) {
    const size_t n = std::min(xs.size(), weights.size());
    if (n == 0) return 0.0;
    double sw = 0.0, swx = 0.0;
    for (size_t i = 0; i < n; ++i) {
        sw += weights[i];
        swx += weights[i] * xs[i];
    }
    return (sw == 0.0) ? 0.0 : swx / sw;
}

double geometricMean(const std::vector<double>& xs) {
    if (xs.empty()) return 0.0;
    double acc = 0.0;
    for (double v : xs) {
        if (!(v > 0.0)) return 0.0;
        acc += std::log(v);
    }
    return std::exp(acc / static_cast<double>(xs.size()));
}

double harmonicMean(const std::vector<double>& xs) {
    if (xs.empty()) return 0.0;
    double acc = 0.0;
    for (double v : xs) {
        if (!(v > 0.0)) return 0.0;
        acc += 1.0 / v;
    }
    return static_cast<double>(xs.size()) / acc;
}

double variance(const std::vector<double>& xs, bool sample) {
    const size_t n = xs.size();
    if (n == 0) return 0.0;
    if (sample && n < 2) return 0.0;
    const double m = mean(xs);
    double acc = 0.0;
    for (double v : xs) {
        const double d = v - m;
        acc += d * d;
    }
    return acc / static_cast<double>(sample ? n - 1 : n);
}

double stddev(const std::vector<double>& xs, bool sample) {
    return std::sqrt(variance(xs, sample));
}

double meanAbsoluteDeviation(const std::vector<double>& xs) {
    if (xs.empty()) return 0.0;
    const double m = mean(xs);
    double acc = 0.0;
    for (double v : xs) acc += std::fabs(v - m);
    return acc / static_cast<double>(xs.size());
}

double quantile(const std::vector<double>& xs, double p) {
    return quantileSorted(sortedCopy(xs), p);
}

double percentile(const std::vector<double>& xs, double pct) {
    return quantile(xs, pct / 100.0);
}

std::vector<double> mode(const std::vector<double>& xs) {
    std::vector<double> out;
    if (xs.empty()) return out;
    const std::vector<double> t = sortedCopy(xs);
    size_t best = 0;
    size_t i = 0;
    while (i < t.size()) {
        size_t j = i;
        while (j < t.size() && t[j] == t[i]) ++j;
        const size_t count = j - i;
        if (count > best) {
            best = count;
            out.clear();
            out.push_back(t[i]);
        } else if (count == best) {
            out.push_back(t[i]);
        }
        i = j;
    }
    return out;
}

Summary summarize(const std::vector<double>& xs) {
    Summary s;
    const size_t n = xs.size();
    if (n == 0) return s;
    s.count = n;
    double total = 0.0;
    s.min = s.max = xs.front();
    for (double v : xs) {
        total += v;
        s.min = std::min(s.min, v);
        s.max = std::max(s.max, v);
    }
    s.sum = total;
    s.mean = total / static_cast<double>(n);
    s.range = s.max - s.min;

    double m2 = 0.0, m3 = 0.0, m4 = 0.0;
    for (double v : xs) {
        const double d = v - s.mean;
        const double d2 = d * d;
        m2 += d2;
        m3 += d2 * d;
        m4 += d2 * d2;
    }
    s.variance = m2 / static_cast<double>(n);
    s.stddev = std::sqrt(s.variance);
    if (n > 1) {
        s.sampleVariance = m2 / static_cast<double>(n - 1);
        s.sampleStddev = std::sqrt(s.sampleVariance);
    }
    if (s.stddev > 0.0) {
        const double sd3 = s.stddev * s.stddev * s.stddev;
        const double var2 = s.variance * s.variance;
        s.skewness = (m3 / static_cast<double>(n)) / sd3;
        s.kurtosis = (m4 / static_cast<double>(n)) / var2 - 3.0;
    }

    const std::vector<double> t = sortedCopy(xs);
    s.median = (n % 2) ? t[n / 2] : 0.5 * (t[n / 2 - 1] + t[n / 2]);
    s.q1 = quantileSorted(t, 0.25);
    s.q3 = quantileSorted(t, 0.75);
    s.iqr = s.q3 - s.q1;
    return s;
}

std::vector<double> zScores(const std::vector<double>& xs) {
    std::vector<double> out(xs.size(), 0.0);
    if (xs.empty()) return out;
    const double m = mean(xs);
    const double sd = stddev(xs, false);
    if (sd == 0.0) return out;
    for (size_t i = 0; i < xs.size(); ++i) out[i] = (xs[i] - m) / sd;
    return out;
}

std::vector<double> movingAverage(const std::vector<double>& xs, size_t window) {
    std::vector<double> out;
    if (window == 0 || window > xs.size()) return out;
    out.reserve(xs.size() - window + 1);
    double acc = 0.0;
    for (size_t i = 0; i < window; ++i) acc += xs[i];
    out.push_back(acc / static_cast<double>(window));
    for (size_t i = window; i < xs.size(); ++i) {
        acc += xs[i] - xs[i - window];
        out.push_back(acc / static_cast<double>(window));
    }
    return out;
}

std::vector<double> ranks(const std::vector<double>& xs) {
    const size_t n = xs.size();
    std::vector<double> out(n, 0.0);
    if (n == 0) return out;
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&xs](size_t a, size_t b) {
        if (xs[a] != xs[b]) return xs[a] < xs[b];
        return a < b;
    });
    size_t i = 0;
    while (i < n) {
        size_t j = i;
        while (j < n && xs[idx[j]] == xs[idx[i]]) ++j;
        const double avg = 0.5 * (static_cast<double>(i + 1) + static_cast<double>(j));
        for (size_t k = i; k < j; ++k) out[idx[k]] = avg;
        i = j;
    }
    return out;
}

double covariance(const std::vector<double>& xs, const std::vector<double>& ys,
                  bool sample) {
    const size_t n = std::min(xs.size(), ys.size());
    if (n == 0) return 0.0;
    if (sample && n < 2) return 0.0;
    double mx = 0.0, my = 0.0;
    for (size_t i = 0; i < n; ++i) {
        mx += xs[i];
        my += ys[i];
    }
    mx /= static_cast<double>(n);
    my /= static_cast<double>(n);
    double acc = 0.0;
    for (size_t i = 0; i < n; ++i) acc += (xs[i] - mx) * (ys[i] - my);
    return acc / static_cast<double>(sample ? n - 1 : n);
}

double correlation(const std::vector<double>& xs, const std::vector<double>& ys) {
    const size_t n = std::min(xs.size(), ys.size());
    if (n == 0) return 0.0;
    double mx = 0.0, my = 0.0;
    for (size_t i = 0; i < n; ++i) {
        mx += xs[i];
        my += ys[i];
    }
    mx /= static_cast<double>(n);
    my /= static_cast<double>(n);
    double sxy = 0.0, sxx = 0.0, syy = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double dx = xs[i] - mx;
        const double dy = ys[i] - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    if (sxx == 0.0 || syy == 0.0) return 0.0;
    return sxy / std::sqrt(sxx * syy);
}

double spearmanCorrelation(const std::vector<double>& xs, const std::vector<double>& ys) {
    const size_t n = std::min(xs.size(), ys.size());
    if (n == 0) return 0.0;
    std::vector<double> a(xs.begin(), xs.begin() + static_cast<std::ptrdiff_t>(n));
    std::vector<double> b(ys.begin(), ys.begin() + static_cast<std::ptrdiff_t>(n));
    return correlation(ranks(a), ranks(b));
}

LinearFit linearRegression(const std::vector<double>& xs, const std::vector<double>& ys) {
    LinearFit f;
    const size_t n = std::min(xs.size(), ys.size());
    if (n < 2) return f;
    double mx = 0.0, my = 0.0;
    for (size_t i = 0; i < n; ++i) {
        mx += xs[i];
        my += ys[i];
    }
    mx /= static_cast<double>(n);
    my /= static_cast<double>(n);
    double sxx = 0.0, sxy = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double dx = xs[i] - mx;
        sxx += dx * dx;
        sxy += dx * (ys[i] - my);
    }
    if (sxx == 0.0) return f;
    f.slope = sxy / sxx;
    f.intercept = my - f.slope * mx;
    std::vector<double> pred(n), yv(n);
    for (size_t i = 0; i < n; ++i) {
        pred[i] = f.slope * xs[i] + f.intercept;
        yv[i] = ys[i];
    }
    f.r2 = rSquared(yv, pred);
    return f;
}

PolynomialFit polynomialRegression(const std::vector<double>& xs,
                                   const std::vector<double>& ys, int degree) {
    PolynomialFit out;
    const size_t n = std::min(xs.size(), ys.size());
    if (degree < 0 || n < static_cast<size_t>(degree + 1) || n < 2) return out;
    const int m = degree + 1;
    std::vector<std::vector<double>> a(static_cast<size_t>(m),
                                       std::vector<double>(static_cast<size_t>(m) + 1, 0.0));
    for (int p = 0; p < m; ++p) {
        for (int q = 0; q < m; ++q) {
            double acc = 0.0;
            for (size_t i = 0; i < n; ++i)
                acc += std::pow(xs[i], p + q);
            a[static_cast<size_t>(p)][static_cast<size_t>(q)] = acc;
        }
        double acc = 0.0;
        for (size_t i = 0; i < n; ++i) acc += ys[i] * std::pow(xs[i], p);
        a[static_cast<size_t>(p)][static_cast<size_t>(m)] = acc;
    }
    // Gaussian elimination with partial pivoting.
    for (int col = 0; col < m; ++col) {
        int pivot = col;
        double best = std::fabs(a[static_cast<size_t>(col)][static_cast<size_t>(col)]);
        for (int r = col + 1; r < m; ++r) {
            const double v = std::fabs(a[static_cast<size_t>(r)][static_cast<size_t>(col)]);
            if (v > best) {
                best = v;
                pivot = r;
            }
        }
        if (!(best > 1e-12) || !std::isfinite(best)) return out;
        if (pivot != col) std::swap(a[static_cast<size_t>(col)], a[static_cast<size_t>(pivot)]);
        const double pv = a[static_cast<size_t>(col)][static_cast<size_t>(col)];
        for (int r = col + 1; r < m; ++r) {
            const double factor = a[static_cast<size_t>(r)][static_cast<size_t>(col)] / pv;
            if (factor == 0.0) continue;
            for (int c = col; c <= m; ++c)
                a[static_cast<size_t>(r)][static_cast<size_t>(c)] -=
                    factor * a[static_cast<size_t>(col)][static_cast<size_t>(c)];
        }
    }
    out.coefficients.assign(static_cast<size_t>(m), 0.0);
    for (int r = m - 1; r >= 0; --r) {
        double acc = a[static_cast<size_t>(r)][static_cast<size_t>(m)];
        for (int c = r + 1; c < m; ++c)
            acc -= a[static_cast<size_t>(r)][static_cast<size_t>(c)] *
                   out.coefficients[static_cast<size_t>(c)];
        const double diag = a[static_cast<size_t>(r)][static_cast<size_t>(r)];
        if (diag == 0.0) return PolynomialFit{};
        out.coefficients[static_cast<size_t>(r)] = acc / diag;
    }
    std::vector<double> pred(n), yv(n);
    for (size_t i = 0; i < n; ++i) {
        double v = 0.0;
        for (int c = m - 1; c >= 0; --c)
            v = v * xs[i] + out.coefficients[static_cast<size_t>(c)];
        pred[i] = v;
        yv[i] = ys[i];
    }
    out.r2 = rSquared(yv, pred);
    out.ok = true;
    return out;
}

ExponentialFit exponentialRegression(const std::vector<double>& xs,
                                     const std::vector<double>& ys) {
    ExponentialFit fit;
    const size_t n = std::min(xs.size(), ys.size());
    if (n < 2) return fit;
    std::vector<double> lx(n), ly(n);
    for (size_t i = 0; i < n; ++i) {
        if (!(ys[i] > 0.0)) return fit;
        lx[i] = xs[i];
        ly[i] = std::log(ys[i]);
    }
    const LinearFit lf = linearRegression(lx, ly);
    if (lf.slope == 0.0 && lf.intercept == 0.0) return fit;
    fit.a = std::exp(lf.intercept);
    fit.b = lf.slope;
    std::vector<double> pred(n), yv(n);
    for (size_t i = 0; i < n; ++i) {
        pred[i] = fit.a * std::exp(fit.b * xs[i]);
        yv[i] = ys[i];
    }
    fit.r2 = rSquared(yv, pred);
    fit.ok = true;
    return fit;
}

PowerFit powerRegression(const std::vector<double>& xs, const std::vector<double>& ys) {
    PowerFit fit;
    const size_t n = std::min(xs.size(), ys.size());
    if (n < 2) return fit;
    std::vector<double> lx(n), ly(n);
    for (size_t i = 0; i < n; ++i) {
        if (!(xs[i] > 0.0) || !(ys[i] > 0.0)) return fit;
        lx[i] = std::log(xs[i]);
        ly[i] = std::log(ys[i]);
    }
    const LinearFit lf = linearRegression(lx, ly);
    if (lf.slope == 0.0 && lf.intercept == 0.0) return fit;
    fit.a = std::exp(lf.intercept);
    fit.b = lf.slope;
    std::vector<double> pred(n), yv(n);
    for (size_t i = 0; i < n; ++i) {
        pred[i] = fit.a * std::pow(xs[i], fit.b);
        yv[i] = ys[i];
    }
    fit.r2 = rSquared(yv, pred);
    fit.ok = true;
    return fit;
}

Histogram histogramEx(const std::vector<double>& xs, size_t bins) {
    Histogram h;
    if (bins == 0) return h;
    h.counts.assign(bins, 0);
    if (xs.empty()) return h;
    h.min = xs.front();
    h.max = xs.front();
    for (double v : xs) {
        h.min = std::min(h.min, v);
        h.max = std::max(h.max, v);
    }
    const double span = h.max - h.min;
    h.width = span / static_cast<double>(bins);
    for (double v : xs) {
        size_t k = 0;
        if (span > 0.0) {
            const double pos = (v - h.min) / span * static_cast<double>(bins);
            k = (pos >= static_cast<double>(bins)) ? bins - 1
                                                   : static_cast<size_t>(pos);
        }
        ++h.counts[k];
    }
    return h;
}

std::vector<double> histogram(const std::vector<double>& xs, size_t bins) {
    const Histogram h = histogramEx(xs, bins);
    std::vector<double> out(h.counts.size(), 0.0);
    for (size_t i = 0; i < h.counts.size(); ++i)
        out[i] = static_cast<double>(h.counts[i]);
    return out;
}

FrequencyTable frequencyTable(const std::vector<double>& xs) {
    FrequencyTable ft;
    if (xs.empty()) return ft;
    const std::vector<double> t = sortedCopy(xs);
    size_t i = 0;
    while (i < t.size()) {
        size_t j = i;
        while (j < t.size() && t[j] == t[i]) ++j;
        ft.values.push_back(t[i]);
        ft.counts.push_back(j - i);
        i = j;
    }
    return ft;
}

// ---- robust and extended analysis ----

double trimmedMean(const std::vector<double>& xs, double proportion) {
    if (xs.empty()) return 0.0;
    if (!(proportion > 0.0)) return mean(xs);
    const double clamped = std::min(proportion, 0.499999);
    const std::vector<double> t = sortedCopy(xs);
    const size_t k = static_cast<size_t>(std::floor(clamped * static_cast<double>(t.size())));
    if (2 * k >= t.size()) return 0.0;
    double acc = 0.0;
    for (size_t i = k; i < t.size() - k; ++i) acc += t[i];
    return acc / static_cast<double>(t.size() - 2 * k);
}

double percentileRank(const std::vector<double>& xs, double x) {
    if (xs.empty()) return 0.0;
    size_t below = 0, equal = 0;
    for (double v : xs) {
        if (v < x) ++below;
        else if (v == x) ++equal;
    }
    return 100.0 * (static_cast<double>(below) + 0.5 * static_cast<double>(equal)) /
           static_cast<double>(xs.size());
}

double weightedVariance(const std::vector<double>& xs, const std::vector<double>& weights,
                        bool sample) {
    const size_t n = std::min(xs.size(), weights.size());
    if (n == 0) return 0.0;
    double wSum = 0.0, wSq = 0.0, mx = 0.0;
    for (size_t i = 0; i < n; ++i) {
        wSum += weights[i];
        wSq += weights[i] * weights[i];
        mx += weights[i] * xs[i];
    }
    if (!(wSum > 0.0)) return 0.0;
    mx /= wSum;
    double acc = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double d = xs[i] - mx;
        acc += weights[i] * d * d;
    }
    double denom = wSum;
    if (sample) {
        denom -= wSq / wSum;
        if (!(denom > 0.0)) return 0.0;
    }
    return acc / denom;
}

double skewness(const std::vector<double>& xs, bool sample) {
    const size_t n = xs.size();
    if (n == 0) return 0.0;
    const double m = mean(xs);
    double m2 = 0.0, m3 = 0.0;
    for (double v : xs) {
        const double d = v - m;
        m2 += d * d;
        m3 += d * d * d;
    }
    m2 /= static_cast<double>(n);
    m3 /= static_cast<double>(n);
    if (!(m2 > 0.0)) return 0.0;
    const double g1 = m3 / (m2 * std::sqrt(m2));
    if (!sample || n < 3) return g1;
    const double dn = static_cast<double>(n);
    return std::sqrt(dn * (dn - 1.0)) / (dn - 2.0) * g1;
}

double kurtosis(const std::vector<double>& xs, bool sample) {
    const size_t n = xs.size();
    if (n == 0) return 0.0;
    const double m = mean(xs);
    double m2 = 0.0, m4 = 0.0;
    for (double v : xs) {
        const double d = v - m;
        const double d2 = d * d;
        m2 += d2;
        m4 += d2 * d2;
    }
    m2 /= static_cast<double>(n);
    m4 /= static_cast<double>(n);
    if (!(m2 > 0.0)) return 0.0;
    const double g2 = m4 / (m2 * m2) - 3.0;
    if (!sample || n < 4) return g2;
    const double dn = static_cast<double>(n);
    return (dn - 1.0) / ((dn - 2.0) * (dn - 3.0)) * ((dn + 1.0) * g2 + 6.0);
}

double coefficientOfVariation(const std::vector<double>& xs, bool sample) {
    if (xs.empty()) return 0.0;
    const double m = mean(xs);
    if (m == 0.0) return 0.0;
    return stddev(xs, sample) / std::fabs(m);
}

std::vector<double> rollingStddev(const std::vector<double>& xs, size_t window) {
    std::vector<double> out;
    if (window == 0 || window > xs.size()) return out;
    out.reserve(xs.size() - window + 1);
    for (size_t i = 0; i + window <= xs.size(); ++i) {
        double s = 0.0;
        for (size_t j = i; j < i + window; ++j) s += xs[j];
        const double m = s / static_cast<double>(window);
        double acc = 0.0;
        for (size_t j = i; j < i + window; ++j) {
            const double d = xs[j] - m;
            acc += d * d;
        }
        out.push_back(std::sqrt(acc / static_cast<double>(window)));
    }
    return out;
}

double autocorrelation(const std::vector<double>& xs, size_t lag) {
    const size_t n = xs.size();
    if (lag == 0 || lag >= n || n < 2) return 0.0;
    const double center = mean(xs);
    double num = 0.0, den = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double a = xs[i] - center;
        den += a * a;
        if (i + lag < n) num += a * (xs[i + lag] - center);
    }
    if (!(den > 0.0)) return 0.0;
    return num / den;
}

BoxPlot boxPlot(const std::vector<double>& xs, double iqrFactor) {
    BoxPlot bp;
    if (xs.empty()) return bp;
    const std::vector<double> t = sortedCopy(xs);
    bp.min = t.front();
    bp.max = t.back();
    bp.q1 = quantileSorted(t, 0.25);
    bp.median = quantileSorted(t, 0.5);
    bp.q3 = quantileSorted(t, 0.75);
    const double iqr = bp.q3 - bp.q1;
    bp.lowerFence = bp.q1 - iqrFactor * iqr;
    bp.upperFence = bp.q3 + iqrFactor * iqr;
    for (double v : t) {
        if (v < bp.lowerFence || v > bp.upperFence) bp.outliers.push_back(v);
    }
    return bp;
}

std::vector<double> outliersIqr(const std::vector<double>& xs, double iqrFactor) {
    return boxPlot(xs, iqrFactor).outliers;
}

namespace {

bool validColumns(const DataMatrix& columns) {
    if (columns.empty() || columns[0].empty()) return false;
    const size_t n = columns[0].size();
    for (const auto& c : columns) {
        if (c.size() != n) return false;
    }
    return true;
}

} // namespace

DataMatrix covarianceMatrix(const DataMatrix& columns, bool sample) {
    DataMatrix out;
    if (!validColumns(columns)) return out;
    const size_t k = columns.size();
    const size_t n = columns[0].size();
    if (sample && n < 2) return out;
    out.assign(k, std::vector<double>(k, 0.0));
    for (size_t a = 0; a < k; ++a) {
        for (size_t b = a; b < k; ++b) {
            const double c = covariance(columns[a], columns[b], sample);
            out[a][b] = c;
            out[b][a] = c;
        }
    }
    return out;
}

DataMatrix correlationMatrix(const DataMatrix& columns) {
    DataMatrix out;
    if (!validColumns(columns)) return out;
    const size_t k = columns.size();
    const size_t n = columns[0].size();
    if (n < 2) return out;
    out.assign(k, std::vector<double>(k, 0.0));
    for (size_t a = 0; a < k; ++a) {
        for (size_t b = a; b < k; ++b) {
            double r = 0.0;
            if (a == b) {
                r = variance(columns[a], false) > 0.0 ? 1.0 : 0.0;
            } else {
                r = correlation(columns[a], columns[b]);
            }
            out[a][b] = r;
            out[b][a] = r;
        }
    }
    return out;
}

} // namespace statistics
} // namespace cao2
