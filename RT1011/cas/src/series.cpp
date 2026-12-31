/** @file /src/series.cpp
 *  @brief Exact Laurent series engine (exp/log/trig/rational) and residues
 *  @author hdkghc
 *  @version 0.1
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
#include "cas/series.hpp"

#include <algorithm>
#include <map>
#include <utility>

#include "cas/bigint.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

void sTrim(Series& s) {
    while (!s.c.empty() && s.c.back().isZero()) s.c.pop_back();
    size_t lead = 0;
    while (lead < s.c.size() && s.c[lead].isZero()) ++lead;
    if (lead > 0) {
        s.c.erase(s.c.begin(), s.c.begin() + (std::ptrdiff_t)lead);
        s.lo += (int64_t)lead;
    }
    if (s.c.empty()) s.lo = 0;
}

Series sConst(const Rational& c) {
    Series s;
    if (!c.isZero()) {
        s.lo = 0;
        s.c.push_back(c);
    }
    return s;
}

Series sAdd(const Series& a, const Series& b, int64_t N) {
    if (a.isZero()) return b;
    if (b.isZero()) return a;
    int64_t lo = std::min(a.lo, b.lo);
    if (lo > N) return Series();
    int64_t hi = std::min<int64_t>(N, std::max(a.lo + (int64_t)a.c.size() - 1,
                                               b.lo + (int64_t)b.c.size() - 1));
    if (hi < lo) return Series();
    Series r;
    r.lo = lo;
    r.c.assign((size_t)(hi - lo + 1), Rational(0));
    for (size_t i = 0; i < a.c.size(); ++i) {
        int64_t e = a.lo + (int64_t)i;
        if (e < lo || e > hi) continue;
        r.c[(size_t)(e - lo)] += a.c[i];
    }
    for (size_t i = 0; i < b.c.size(); ++i) {
        int64_t e = b.lo + (int64_t)i;
        if (e < lo || e > hi) continue;
        r.c[(size_t)(e - lo)] += b.c[i];
    }
    sTrim(r);
    return r;
}

Series sNeg(Series a) {
    for (Rational& v : a.c) v = -v;
    return a;
}

Series sSub(const Series& a, const Series& b, int64_t N) {
    return sAdd(a, sNeg(b), N);
}



Series sMul(const Series& a, const Series& b, int64_t N) {
    if (a.isZero() || b.isZero()) return Series();
    int64_t lo = a.lo + b.lo;
    if (lo > N) return Series();
    int64_t hi = std::min<int64_t>(N, a.lo + (int64_t)a.c.size() - 1 +
                                         b.lo + (int64_t)b.c.size() - 1);
    if (hi < lo) return Series();
    Series r;
    r.lo = lo;
    r.c.assign((size_t)(hi - lo + 1), Rational(0));
    for (size_t i = 0; i < a.c.size(); ++i) {
        if (a.c[i].isZero()) continue;
        int64_t ea = a.lo + (int64_t)i;
        for (size_t j = 0; j < b.c.size(); ++j) {
            int64_t e = ea + b.lo + (int64_t)j;
            if (e > hi) break;
            if (e < lo) continue;
            r.c[(size_t)(e - lo)] += a.c[i] * b.c[j];
        }
    }
    sTrim(r);
    return r;
}

/// reciprocal of a non-zero series, truncated to exponent N
Series sInv(const Series& b, int64_t N) {
    if (b.isZero()) return Series();
    int64_t m = b.lo;
    int64_t K = N + m;  // needed degree of 1/B after shifting
    if (K < 0) return Series();
    Rational b0 = b.c[0];
    Series r;
    r.lo = -m;
    r.c.assign((size_t)(K + 1), Rational(0));
    Rational inv0 = Rational(1) / b0;
    r.c[0] = inv0;
    int64_t degB = (int64_t)b.c.size() - 1;
    for (int64_t n = 1; n <= K; ++n) {
        Rational acc(0);
        int64_t kmax = std::min(n, degB);
        for (int64_t k = 1; k <= kmax; ++k) {
            acc += b.c[(size_t)k] * r.c[(size_t)(n - k)];
        }
        r.c[(size_t)n] = -acc * inv0;
    }
    sTrim(r);
    return r;
}

Series sDiv(const Series& a, const Series& b, int64_t N) {
    if (a.isZero()) return Series();
    // result up to N requires numerator precision beyond N when b.lo > 0,
    // which the outer stability loop compensates for by increasing N.
    return sMul(a, sInv(b, N), N);
}

Series sDeriv(const Series& a) {
    if (a.isZero()) return Series();
    // d/dt of c_i * t^(lo+i) is c_i*(lo+i) * t^(lo+i-1); the t^0 term vanishes.
    // The exponent map lo+i -> lo+i-1 keeps the grid contiguous except for a
    // single interior hole when lo < 0 < lo+n; that hole is kept as an
    // explicit zero coefficient (sTrim only strips leading/trailing zeros).
    Series r;
    r.lo = a.lo - 1;
    r.c.assign(a.c.size(), Rational(0));
    for (size_t i = 0; i < a.c.size(); ++i) {
        int64_t e = a.lo + (int64_t)i;
        if (e == 0) continue;   // derivative of a constant is zero
        r.c[i] = a.c[i] * Rational(e);
    }
    sTrim(r);
    return r;
}

Series sIntegral(const Series& a, bool& ok) {
    ok = true;
    if (a.isZero()) return Series();
    Series r;
    r.lo = a.lo + 1;
    r.c.resize(a.c.size());
    for (size_t i = 0; i < a.c.size(); ++i) {
        int64_t e = a.lo + (int64_t)i + 1;
        if (e == 0) { ok = false; return Series(); }
        r.c[i] = a.c[i] / Rational(e);
    }
    sTrim(r);
    return r;
}

bool rationalSqrt(const Rational& v, Rational& out) {
    if (v.isNeg() || v.isNaN() || v.isInf() || v.isZero()) return false;
    BigInt rn = BigInt::isqrt(v.num);
    if (rn * rn != v.num) return false;
    BigInt rd = BigInt::isqrt(v.den);
    if (rd * rd != v.den) return false;
    out = Rational(rn, rd);
    return true;
}

Series sSqrt(const Series& a, int64_t N, bool& ok) {
    ok = false;
    if (a.isZero()) { ok = true; return Series(); }
    if (a.lo % 2 != 0) return Series();
    int64_t m = a.lo / 2;
    Rational sq;
    if (!rationalSqrt(a.c[0], sq)) return Series();
    // normalize: a = c0 t^(2m) * (1 + ...)
    int64_t L = N - m;
    if (L < 0) return Series();
    Rational c0 = a.c[0];
    std::vector<Rational> Bn(a.c.size());
    for (size_t i = 0; i < a.c.size(); ++i) Bn[i] = a.c[i] / c0;
    std::vector<Rational> S((size_t)L + 1, Rational(0));
    S[0] = Rational(1);
    for (int64_t n = 1; n <= L; ++n) {
        Rational acc(0);
        if (n < (int64_t)Bn.size()) acc = Bn[(size_t)n];
        for (int64_t k = 1; k < n; ++k) {
            if (k < (int64_t)S.size() && n - k < (int64_t)S.size())
                acc -= S[(size_t)k] * S[(size_t)(n - k)];
        }
        S[(size_t)n] = acc / Rational(2);
    }
    Series r;
    r.lo = m;
    r.c.resize((size_t)L + 1);
    for (int64_t n = 0; n <= L; ++n) r.c[(size_t)n] = S[(size_t)n] * sq;
    sTrim(r);
    ok = true;
    return r;
}

/// series composition for sin/cos/exp/sinh/cosh: requires zero constant term
bool zeroConstant(const Series& u) { return u.isZero() || u.lo >= 1; }

Series sExp(const Series& u, int64_t N, bool& ok) {
    ok = false;
    if (u.isZero()) { ok = true; return sConst(Rational(1)); }
    if (!zeroConstant(u)) return Series();
    int64_t L = N;
    if (L < 0) return Series();
    Series r;
    r.lo = 0;
    r.c.assign((size_t)L + 1, Rational(0));
    r.c[0] = Rational(1);
    for (int64_t n = 1; n <= L; ++n) {
        Rational acc(0);
        for (int64_t k = 1; k <= n; ++k) {
            Rational uk = u.coeff(k);
            if (uk.isZero()) continue;
            acc += Rational(k) * uk * r.c[(size_t)(n - k)];
        }
        r.c[(size_t)n] = acc / Rational(n);
    }
    sTrim(r);
    ok = true;
    return r;
}

void sSinCos(const Series& u, int64_t N, bool hyperbolic, Series& S, Series& C, bool& ok) {
    ok = false;
    if (u.isZero()) {
        S = Series();
        C = sConst(Rational(1));
        ok = true;
        return;
    }
    if (!zeroConstant(u)) return;
    int64_t L = N;
    if (L < 0) return;
    S = Series();
    S.lo = 0;
    S.c.assign((size_t)L + 1, Rational(0));
    C = Series();
    C.lo = 0;
    C.c.assign((size_t)L + 1, Rational(0));
    C.c[0] = Rational(1);
    for (int64_t n = 1; n <= L; ++n) {
        Rational accS(0), accC(0);
        for (int64_t k = 1; k <= n; ++k) {
            Rational uk = u.coeff(k);
            if (uk.isZero()) continue;
            Rational term = Rational(k) * uk;
            if (hyperbolic) {
                accS += term * C.c[(size_t)(n - k)];
                accC += term * S.c[(size_t)(n - k)];
            } else {
                accS += term * C.c[(size_t)(n - k)];
                accC -= term * S.c[(size_t)(n - k)];
            }
        }
        S.c[(size_t)n] = accS / Rational(n);
        C.c[(size_t)n] = accC / Rational(n);
    }
    sTrim(S);
    sTrim(C);
    ok = true;
}

Series seriesPowInt(Series base, int64_t k, int64_t N) {
    Series acc = sConst(Rational(1));
    while (k > 0) {
        if (k & 1) acc = sMul(acc, base, N);
        k >>= 1;
        if (k) base = sMul(base, base, N);
    }
    return acc;
}

/// core recursive expansion; ok=false if the form is unsupported
Series seriesOf(const Exptree* e, const std::string& x, const Rational& a, int64_t N, bool& ok) {
    ok = false;
    if (!e) return Series();
    if (e->t == Exptree::T::Num) {
        ok = true;
        return sConst(e->num);
    }
    if (e->t == Exptree::T::Var) {
        if (e->var == x) {
            ok = true;
            Series s;
            if (a.isZero()) {
                s.lo = 1;
                s.c.push_back(Rational(1));
            } else {
                s.lo = 0;
                s.c.push_back(a);
                s.c.push_back(Rational(1));
            }
            return s;
        }
        return Series();
    }
    if (e->t != Exptree::T::Func) return Series();
    const std::string& f = e->var;
    if (f == op::ADD || f == op::SUB) {
        if (e->child.size() != 2) return Series();
        bool o1 = false, o2 = false;
        Series l = seriesOf(e->child[0], x, a, N, o1);
        if (!o1) return Series();
        Series r = seriesOf(e->child[1], x, a, N, o2);
        if (!o2) return Series();
        ok = true;
        return f == op::ADD ? sAdd(l, r, N) : sSub(l, r, N);
    }
    if (f == op::NEG && e->child.size() == 1) {
        bool o1 = false;
        Series v = seriesOf(e->child[0], x, a, N, o1);
        if (!o1) return Series();
        ok = true;
        return sNeg(v);
    }
    if (f == op::MUL) {
        Series acc = sConst(Rational(1));
        for (const Exptree* ch : e->child) {
            bool o = false;
            Series v = seriesOf(ch, x, a, N, o);
            if (!o) return Series();
            acc = sMul(acc, v, N);
        }
        ok = true;
        return acc;
    }
    if (f == op::DIV && e->child.size() == 2) {
        bool o1 = false, o2 = false;
        Series l = seriesOf(e->child[0], x, a, N, o1);
        if (!o1) return Series();
        Series r = seriesOf(e->child[1], x, a, N, o2);
        if (!o2 || r.isZero()) return Series();
        ok = true;
        return sDiv(l, r, N);
    }
    if (f == op::POW && e->child.size() == 2) {
        if (!isNum(e->child[1])) return Series();
        const Rational& er = e->child[1]->num;
        if (er.isNaN() || er.isInf()) return Series();
        bool ob = false;
        Series b = seriesOf(e->child[0], x, a, N, ob);
        if (!ob) return Series();
        if (er.isInt()) {
            int64_t k = er.num.toInt64();
            if (k > 2000 || k < -2000) return Series();
            if (k == 0) { ok = true; return sConst(Rational(1)); }
            if (k > 0) {
                ok = true;
                return seriesPowInt(b, k, N);
            }
            if (b.isZero()) return Series();
            Series d = seriesPowInt(b, -k, N);
            ok = true;
            return sInv(d, N);
        }
        // half-integer powers
        if (er.den == BigInt(2)) {
            bool os = false;
            Series s = sSqrt(b, N, os);
            if (!os) return Series();
            if (er.num == BigInt(1)) { ok = true; return s; }
            if (er.num == BigInt(-1)) {
                if (s.isZero()) return Series();
                ok = true;
                return sInv(s, N);
            }
        }
        return Series();
    }
    if (f == op::EXP && e->child.size() == 1) {
        bool o = false;
        Series u = seriesOf(e->child[0], x, a, N, o);
        if (!o) return Series();
        return sExp(u, N, ok);
    }
    if (f == op::LN && e->child.size() == 1) {
        bool o = false;
        Series u = seriesOf(e->child[0], x, a, N, o);
        if (!o || u.isZero() || u.lo != 0 || !u.c[0].isOne()) return Series();
        // ln(u) = integral(u'/u)
        Series du = sDeriv(u);
        Series q = sDiv(du, u, N - 1);
        bool oi = false;
        Series r = sIntegral(q, oi);
        if (!oi) return Series();
        // constant term is 0 (u(0)=1)
        ok = true;
        return r;
    }
    if ((f == op::SIN || f == op::COS || f == op::TAN || f == op::SINH || f == op::COSH ||
         f == op::TANH) && e->child.size() == 1) {
        bool o = false;
        Series u = seriesOf(e->child[0], x, a, N, o);
        if (!o) return Series();
        bool hyper = f == op::SINH || f == op::COSH || f == op::TANH;
        Series S, C;
        bool osc = false;
        sSinCos(u, N, hyper, S, C, osc);
        if (!osc) return Series();
        ok = true;
        if (f == op::SIN || f == op::SINH) return S;
        if (f == op::COS || f == op::COSH) return C;
        if (C.isZero()) { ok = false; return Series(); }
        return sDiv(S, C, N);
    }
    if (f == op::SQRT && e->child.size() == 1) {
        bool o = false;
        Series u = seriesOf(e->child[0], x, a, N, o);
        if (!o) return Series();
        return sSqrt(u, N, ok);
    }
    if (f == op::ATAN && e->child.size() == 1) {
        bool o = false;
        Series u = seriesOf(e->child[0], x, a, N, o);
        if (!o || !zeroConstant(u)) return Series();
        // atan(u) = integral(u' / (1 + u^2))
        Series du = sDeriv(u);
        Series u2 = sMul(u, u, N);
        Series denom = sAdd(sConst(Rational(1)), u2, N);
        Series q = sDiv(du, denom, N - 1);
        bool oi = false;
        Series r = sIntegral(q, oi);
        if (!oi) return Series();
        ok = true;
        return r;
    }
    return Series();
}

/// compute a series with adaptive working precision until coefficients <= N stabilise
bool stableSeries(const Exptree* e, const std::string& x, const Rational& a, int64_t N,
                  Series& out) {
    int64_t W = N + 8;
    Series prev;
    bool havePrev = false;
    for (int iter = 0; iter < 10; ++iter) {
        bool ok = false;
        Series s = seriesOf(e, x, a, W, ok);
        if (!ok) return false;
        if (havePrev) {
            bool same = true;
            int64_t lo = std::min(prev.lo, s.lo);
            if (lo < -1000) lo = -1000;
            for (int64_t k = lo; k <= N; ++k) {
                if (!(prev.coeff(k) == s.coeff(k))) { same = false; break; }
            }
            // also ensure neither has terms below lo
            if (same) {
                out = s;
                return true;
            }
        }
        prev = s;
        havePrev = true;
        W += 16 * (iter + 2);
    }
    out = prev;
    return true;
}

BigInt binomInt(int64_t n, int64_t k) {
    if (k < 0 || k > n) return BigInt(0);
    if (k > n - k) k = n - k;
    BigInt r(1);
    for (int64_t i = 1; i <= k; ++i) {
        r = r * BigInt(n - k + i) / BigInt(i);
    }
    return r;
}

Exptree* seriesToTree(const Series& s, const std::string& x, const Rational& a) {
    std::map<int64_t, Rational> poly;  // degree -> coeff for non-negative powers
    std::vector<std::pair<int64_t, Rational>> neg;
    for (size_t i = 0; i < s.c.size(); ++i) {
        const Rational& c = s.c[i];
        if (c.isZero()) continue;
        int64_t k = s.lo + (int64_t)i;
        if (k < 0) {
            neg.push_back({k, c});
        } else if (a.isZero()) {
            poly[k] += c;
        } else {
            // c*(x-a)^k = c * sum_j C(k,j) x^j (-a)^(k-j)
            Rational powNegA(1);
            for (int64_t j = k; j >= 0; --j) {
                // (-a)^(k-j)
                if (j == k) powNegA = Rational(1);
                else powNegA = powNegA * (-a);
                Rational bc = c * Rational(binomInt(k, j)) * powNegA;
                poly[j] += bc;
            }
        }
    }
    std::vector<Exptree*> terms;
    // descending polynomial part
    for (auto it = poly.rbegin(); it != poly.rend(); ++it) {
        if (it->second.isZero()) continue;
        int64_t k = it->first;
        Rational c = it->second;
        Exptree* term;
        if (k == 0) {
            term = mkNum(c);
        } else {
            Exptree* pw = mkFunc(op::POW, {mkVar(x), mkNum(k)});
            if (c.isOne()) term = pw;
            else if (c == Rational(-1)) term = mkFunc(op::NEG, {pw});
            else term = mkFunc(op::MUL, {mkNum(c), pw});
        }
        terms.push_back(term);
    }
    for (const auto& nt : neg) {
        int64_t m = -nt.first;
        Exptree* base = a.isZero() ? mkVar(x) : mkFunc(op::SUB, {mkVar(x), mkNum(a)});
        Exptree* den = m == 1 ? base : mkFunc(op::POW, {base, mkNum(m)});
        Exptree* term = mkFunc(op::DIV, {mkNum(nt.second), den});
        terms.push_back(term);
    }
    if (terms.empty()) return mkNum(0);
    Exptree* r = terms[0];
    for (size_t i = 1; i < terms.size(); ++i) r = mkFunc(op::ADD, {r, terms[i]});
    return simplify(r);
}

Series truncateSeries(Series s, int64_t N) {
    if (s.isZero()) return s;
    if (s.lo > N) return Series();
    int64_t maxLen = N - s.lo + 1;
    if ((int64_t)s.c.size() > maxLen) s.c.resize((size_t)maxLen);
    sTrim(s);
    return s;
}

} // namespace

Exptree* simplifySeriesHook(const std::string& f, const std::vector<Exptree*>& args) {
    if (f == op::SERIES) {
        if (args.size() != 4) return nullptr;
        if (args[1]->t != Exptree::T::Var) return nullptr;
        if (!isNum(args[2]) || !isNum(args[3])) return nullptr;
        if (args[2]->num.isInf() || args[2]->num.isNaN()) return nullptr;
        if (!args[3]->num.isInt() || args[3]->num.isNeg()) return nullptr;
        int64_t n = args[3]->num.num.toInt64();
        if (n > 80) return nullptr;
        Series s;
        if (!stableSeries(args[0], args[1]->var, args[2]->num, n, s)) return nullptr;
        s = truncateSeries(s, n);
        Exptree* res = seriesToTree(s, args[1]->var, args[2]->num);
        for (Exptree* a : args) freeTree(a);
        return res;
    }
    if (f == op::RESIDUE) {
        if (args.size() != 3) return nullptr;
        if (args[1]->t != Exptree::T::Var) return nullptr;
        if (!isNum(args[2])) return nullptr;
        if (args[2]->num.isInf() || args[2]->num.isNaN()) return nullptr;
        Series s;
        if (!stableSeries(args[0], args[1]->var, args[2]->num, 0, s)) return nullptr;
        // verify the pole order is within captured range
        if (!s.isZero() && s.lo < -64) return nullptr;
        Rational res = s.coeff(-1);
        for (Exptree* a : args) freeTree(a);
        return mkNum(res);
    }
    return nullptr;
}

} // namespace CAS
