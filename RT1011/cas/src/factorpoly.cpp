/** @file /src/factorpoly.cpp
 *  @brief Exact univariate polynomial factorization, resultant, partial fractions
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
#include "cas/factorpoly.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>

#include "cas/simplify.hpp"

namespace CAS {

namespace {

using i64 = int64_t;
using i128 = __int128_t;
using ZP = std::vector<i64>;  ///< low->high coefficients modulo p
using IPoly = std::vector<i64>;

// ---------------------------------------------------------------- tiny helpers



Poly polyDivExact(const Poly& a, const Poly& b) {
    Poly q, r;
    if (!pDivMod(a, b, q, r) || !r.isZero()) return Poly();
    return q;
}


/// primitive integer form of a rational polynomial with positive leading coeff
/// returns false for zero polynomial
bool primitiveInteger(const Poly& p, Poly& out) {
    Poly q = p;
    q.trim();
    if (q.isZero()) return false;
    BigInt lcm(1);
    for (const Rational& c : q.a) lcm = lcm * c.den / BigInt::gcd(lcm, c.den);
    std::vector<BigInt> vals;
    BigInt g(0);
    for (const Rational& c : q.a) {
        BigInt v = c.num * (lcm / c.den);
        vals.push_back(v);
        if (!v.isZero()) g = g.isZero() ? v.abs() : BigInt::gcd(g, v.abs());
    }
    if (g.isZero()) return false;
    if (vals.back().isNeg()) g = -g;
    out.a.clear();
    for (BigInt& v : vals) out.a.push_back(Rational(v / g));
    out.trim();
    return true;
}

// ---------------------------------------------------------------- resultants

Rational bareissDet(std::vector<std::vector<Rational>> m) {
    size_t n = m.size();
    if (n == 0) return Rational(1);
    Rational sign(1), prev(1);
    for (size_t k = 0; k + 1 < n; ++k) {
        size_t piv = k;
        while (piv < n && m[piv][k].isZero()) ++piv;
        if (piv == n) return Rational(0);
        if (piv != k) {
            std::swap(m[piv], m[k]);
            sign = -sign;
        }
        Rational pivot = m[k][k];
        for (size_t i = k + 1; i < n; ++i) {
            for (size_t j = k + 1; j < n; ++j) {
                m[i][j] = (m[i][j] * pivot - m[i][k] * m[k][j]) / prev;
            }
            m[i][k] = Rational(0);
        }
        prev = pivot;
    }
    return sign * m[n - 1][n - 1];
}

// ---------------------------------------------------------------- GF(p) poly

i64 modPos(i64 a, i64 p) {
    a %= p;
    if (a < 0) a += p;
    return a;
}

i64 modInv(i64 a, i64 p) {
    a = modPos(a, p);
    i64 t(0), nt(1), r(p), nr(a);
    while (nr != 0) {
        i64 q = r / nr;
        i64 tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    return modPos(t, p);
}

void zpTrim(ZP& a) {
    while (!a.empty() && a.back() == 0) a.pop_back();
}



ZP zpMul(const ZP& a, const ZP& b, i64 p) {
    if (a.empty() || b.empty()) return {};
    ZP r(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i) {
        if (!a[i]) continue;
        for (size_t j = 0; j < b.size(); ++j) {
            r[i + j] = (r[i + j] + (i128)a[i] * b[j]) % p;
        }
    }
    zpTrim(r);
    return r;
}

void zpDivMod(const ZP& a, const ZP& b, i64 p, ZP& q, ZP& r) {
    r = a;
    q.assign(a.size() >= b.size() ? a.size() - b.size() + 1 : 0, 0);
    if (b.empty()) { r.clear(); q.clear(); return; }
    i64 invLead = modInv(b.back(), p);
    while (!r.empty() && r.size() >= b.size()) {
        size_t shift = r.size() - b.size();
        i64 f = (i128)r.back() * invLead % p;
        q[shift] = f;
        for (size_t i = 0; i < b.size(); ++i) {
            r[i + shift] = modPos(r[i + shift] - (i128)f * b[i] % p, p);
        }
        zpTrim(r);
    }
    zpTrim(q);
}

ZP zpModPoly(const ZP& a, const ZP& m, i64 p) {
    ZP q, r;
    zpDivMod(a, m, p, q, r);
    return r;
}

ZP zpMulMod(const ZP& a, const ZP& b, const ZP& m, i64 p) {
    return zpModPoly(zpMul(a, b, p), m, p);
}

ZP zpPowMod(ZP base, uint64_t exp, const ZP& m, i64 p) {
    ZP result = {1};
    base = zpModPoly(base, m, p);
    while (exp > 0) {
        if (exp & 1) result = zpMulMod(result, base, m, p);
        exp >>= 1;
        if (exp) base = zpMulMod(base, base, m, p);
    }
    return result;
}

ZP zpGcd(ZP a, ZP b, i64 p) {
    zpTrim(a);
    zpTrim(b);
    while (!b.empty()) {
        ZP r = zpModPoly(a, b, p);
        a = std::move(b);
        b = std::move(r);
    }
    if (a.empty()) return a;
    i64 inv = modInv(a.back(), p);
    for (i64& c : a) c = (i128)c * inv % p;
    return a;
}

/// kernel basis of a matrix over F_p (rows x cols)
std::vector<ZP> kernelModP(std::vector<ZP> A, size_t cols, i64 p) {
    size_t rows = A.size();
    std::vector<size_t> pivRowOfCol(cols, (size_t)-1);
    size_t r = 0;
    for (size_t c = 0; c < cols && r < rows; ++c) {
        size_t piv = r;
        while (piv < rows && modPos(A[piv][c], p) == 0) ++piv;
        if (piv == rows) continue;
        std::swap(A[r], A[piv]);
        i64 inv = modInv(A[r][c], p);
        for (size_t j = c; j < cols; ++j) A[r][j] = modPos((i128)A[r][j] * inv % p, p);
        for (size_t i = 0; i < rows; ++i) {
            if (i == r) continue;
            i64 f = modPos(A[i][c], p);
            if (!f) continue;
            for (size_t j = c; j < cols; ++j) {
                A[i][j] = modPos(A[i][j] - (i128)f * A[r][j] % p, p);
            }
        }
        pivRowOfCol[c] = r;
        ++r;
    }
    std::vector<ZP> basis;
    for (size_t c = 0; c < cols; ++c) {
        if (pivRowOfCol[c] != (size_t)-1) continue;
        ZP v(cols, 0);
        v[c] = 1;
        for (size_t pc = 0; pc < cols; ++pc) {
            size_t pr = pivRowOfCol[pc];
            if (pr == (size_t)-1) continue;
            v[pc] = modPos(-A[pr][c], p);
        }
        zpTrim(v);
        basis.push_back(std::move(v));
    }
    return basis;
}

/// Berlekamp factorization of a monic square-free polynomial over F_p
std::vector<ZP> berlekampFactor(const ZP& f, i64 p) {
    int n = (int)f.size() - 1;
    if (n <= 1) return {f};
    ZP xp = zpPowMod({0, 1}, (uint64_t)p, f, p);
    std::vector<ZP> rows(n, ZP(n, 0));  // rows[j] = coeffs of x^{p*j} mod f
    ZP v = {1};
    for (int j = 0; j < n; ++j) {
        for (size_t i = 0; i < v.size() && i < (size_t)n; ++i) rows[j][i] = v[i];
        v = zpMulMod(v, xp, f, p);
    }
    // M = Q^T - I
    std::vector<ZP> M(n, ZP(n, 0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            M[i][j] = modPos(rows[j][i] - (i == j ? 1 : 0), p);
    std::vector<ZP> basis = kernelModP(M, (size_t)n, p);
    int r = (int)basis.size();
    if (r <= 1) return {f};
    std::vector<ZP> facs = {f};
    for (const ZP& b : basis) {
        if (b.size() <= 1) continue;
        size_t idx = 0;
        while (idx < facs.size() && (int)facs.size() < r) {
            bool split = false;
            for (i64 c = 0; c < p && !split; ++c) {
                ZP bc = b;
                if (bc.empty()) bc.push_back(0);
                bc[0] = modPos(bc[0] - c, p);
                zpTrim(bc);
                if (bc.empty()) continue;
                ZP g = zpGcd(facs[idx], bc, p);
                if (g.size() > 1 && g.size() < facs[idx].size()) {
                    ZP q, rem;
                    zpDivMod(facs[idx], g, p, q, rem);
                    facs[idx] = g;
                    facs.push_back(q);
                    split = true;
                }
            }
            if (!split) ++idx;
        }
        if ((int)facs.size() >= r) break;
    }
    // normalize monic
    for (ZP& g : facs) {
        if (g.empty()) continue;
        i64 inv = modInv(g.back(), p);
        for (i64& c : g) c = (i128)c * inv % p;
    }
    return facs;
}

// ---------------------------------------------------------------- Hensel lift

IPoly ipTrim(IPoly a) {
    while (a.size() > 1 && a.back() == 0) a.pop_back();
    return a;
}


/// solve A x = b over F_p (square invertible system); returns false if singular
bool solveModP(std::vector<std::vector<i64>> A, std::vector<i64> b, i64 p,
               std::vector<i64>& x) {
    size_t n = A.size();
    for (size_t c = 0; c < n; ++c) {
        size_t piv = c;
        while (piv < n && modPos(A[piv][c], p) == 0) ++piv;
        if (piv == n) return false;
        std::swap(A[c], A[piv]);
        std::swap(b[c], b[piv]);
        i64 inv = modInv(A[c][c], p);
        for (size_t j = c; j < n; ++j) A[c][j] = modPos((i128)A[c][j] * inv % p, p);
        b[c] = modPos((i128)b[c] * inv % p, p);
        for (size_t i = 0; i < n; ++i) {
            if (i == c) continue;
            i64 f = modPos(A[i][c], p);
            if (!f) continue;
            for (size_t j = c; j < n; ++j)
                A[i][j] = modPos(A[i][j] - (i128)f * A[c][j] % p, p);
            b[i] = modPos(b[i] - (i128)f * b[c] % p, p);
        }
    }
    x = b;
    return true;
}

/// lift a coprime pair (g,h) modulo p to g*h = f (mod p^k), keeping monic
void pairLift(const IPoly& f, IPoly& g, IPoly& h, i64 p, int k) {
    i64 Pm = p;
    for (int step = 1; step < k; ++step) {
        size_t dg = g.size() - 1, dh = h.size() - 1;
        size_t n = f.size() - 1;
        std::vector<i128> prod(n + 1, 0);
        for (size_t i = 0; i < g.size(); ++i)
            for (size_t j = 0; j < h.size(); ++j)
                prod[i + j] += (i128)g[i] * h[j];
        std::vector<i64> emod(n, 0);
        for (size_t r = 0; r < n; ++r) {
            i128 fi = r < f.size() ? (i128)f[r] : 0;
            i128 e = (fi - prod[r]) / (i128)Pm;
            emod[r] = (i64)(e % p);
            if (emod[r] < 0) emod[r] += p;
        }
        std::vector<std::vector<i64>> A(n, std::vector<i64>(n, 0));
        for (size_t col = 0; col < dg; ++col)
            for (size_t t = 0; t <= dh; ++t)
                A[col + t][col] = (A[col + t][col] + h[t]) % p;
        for (size_t col = 0; col < dh; ++col)
            for (size_t t = 0; t <= dg; ++t)
                A[col + t][dg + col] = (A[col + t][dg + col] + g[t]) % p;
        std::vector<i64> sol;
        if (!solveModP(A, emod, p, sol)) return;  // should not happen
        for (size_t i = 0; i < dg; ++i) g[i] += (i64)((i128)Pm * sol[i]);
        for (size_t i = 0; i < dh; ++i) h[i] += (i64)((i128)Pm * sol[dg + i]);
        Pm *= p;
    }
}

/// factor f (monic, coefficients mod p^k bound) given its mod-p factors
std::vector<IPoly> liftAll(const IPoly& f, const std::vector<ZP>& facs, i64 p, int k) {
    if (facs.size() == 1) return {ipTrim(f)};
    IPoly g0(facs[0].begin(), facs[0].end());
    ZP rest = {1};
    for (size_t i = 1; i < facs.size(); ++i) rest = zpMul(rest, facs[i], p);
    IPoly h0(rest.begin(), rest.end());
    pairLift(f, g0, h0, p, k);
    IPoly restF = ipTrim(h0);
    std::vector<ZP> restFacs(facs.begin() + 1, facs.end());
    std::vector<IPoly> tail = liftAll(restF, restFacs, p, k);
    std::vector<IPoly> out;
    out.push_back(ipTrim(g0));
    for (auto& t : tail) out.push_back(std::move(t));
    return out;
}

/// multiply lifted factors mod M
IPoly ipMulMod(const IPoly& a, const IPoly& b, i64 M) {
    std::vector<i128> acc(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) acc[i + j] += (i128)a[i] * b[j];
    IPoly r(acc.size());
    for (size_t i = 0; i < acc.size(); ++i) {
        i64 v = (i64)(acc[i] % M);
        r[i] = v;
    }
    return ipTrim(r);
}

bool fitsI64(const BigInt& v) {
    static const BigInt lim("4000000000000000000");
    BigInt a = v.abs();
    return a <= lim;
}

/// Zassenhaus recombination: returns monic integer factors of monic h
std::vector<IPoly> factorMonicZ(const IPoly& h) {
    size_t n = h.size() - 1;
    if (n <= 1) return {h};
    static const i64 primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
    i64 p = 0;
    ZP fmod;
    for (i64 cand : primes) {
        fmod.assign(h.begin(), h.end());
        for (i64& c : fmod) c = modPos(c, cand);
        zpTrim(fmod);
        if (fmod.size() != h.size()) continue;
        ZP df(fmod.size() > 1 ? fmod.size() - 1 : 0, 0);
        for (size_t i = 1; i < fmod.size(); ++i)
            df[i - 1] = (i128)(i % (size_t)cand) * fmod[i] % cand;
        zpTrim(df);
        if (df.empty()) continue;
        ZP g = zpGcd(fmod, df, cand);
        if (g.size() != 1) continue;
        p = cand;
        break;
    }
    if (p == 0) return {h};
    std::vector<ZP> modFacs = berlekampFactor(fmod, p);
    if (modFacs.size() <= 1) return {h};

    // Mignotte-style coefficient bound for factors of monic h
    i64 maxc = 0;
    for (i64 c : h) maxc = std::max(maxc, c < 0 ? -c : c);
    BigInt bound(1);
    bound = BigInt(2).pow(BigInt((int64_t)n + 1));
    bound = bound * BigInt((int64_t)n + 1) * BigInt(maxc + 1);
    i64 M = 1;
    int k = 0;
    const i64 kLimit = 1000000000000000LL;  // 1e15, keeps __int128 products safe
    BigInt twoB = bound * BigInt(2);
    while (BigInt(M) <= twoB) {
        if (M > kLimit / p) return {h};
        M *= p;
        ++k;
    }
    if (k < 1) k = 1;
    std::vector<IPoly> lifted = liftAll(h, modFacs, p, k);

    // recombination
    std::vector<IPoly> result;
    IPoly cur = h;
    while (cur.size() > 1) {
        if (lifted.size() <= 1) {
            result.push_back(cur);
            break;
        }
        size_t r = lifted.size();
        if (r > 18) {
            result.push_back(cur);
            break;
        }
        bool found = false;
        int curDeg = (int)cur.size() - 1;
        for (size_t s = 1; s <= r && !found; ++s) {
            std::vector<size_t> chosen;
            std::function<void(size_t, int)> dfs = [&](size_t start, int degSum) {
                if (found) return;
                if (chosen.size() == s) {
                    IPoly prod = {1};
                    for (size_t idx : chosen) prod = ipMulMod(prod, lifted[idx], M);
                    IPoly cand(prod.size());
                    for (size_t i = 0; i < prod.size(); ++i) {
                        i64 v = prod[i];
                        if (v > M / 2) v -= M;
                        cand[i] = v;
                    }
                    cand = ipTrim(cand);
                    if (cand.size() < 2) return;
                    // test divisibility over Q
                    Poly cp;
                    for (i64 v : cand) cp.a.push_back(Rational(BigInt(v)));
                    cp.trim();
                    Poly curP;
                    for (i64 v : cur) curP.a.push_back(Rational(BigInt(v)));
                    curP.trim();
                    Poly q, rem;
                    if (!pDivMod(curP, cp, q, rem) || !rem.isZero()) return;
                    if (q.isZero()) return;
                    // quotient must have integer coefficients
                    IPoly qint;
                    for (const Rational& c : q.a) {
                        if (!c.isInt()) return;
                        if (!fitsI64(c.num)) return;
                        qint.push_back(c.num.toInt64());
                    }
                    qint = ipTrim(qint);
                    result.push_back(cand);
                    cur = qint;
                    std::vector<IPoly> next;
                    for (size_t i = 0; i < lifted.size(); ++i) {
                        if (std::find(chosen.begin(), chosen.end(), i) == chosen.end())
                            next.push_back(lifted[i]);
                    }
                    lifted = std::move(next);
                    found = true;
                    return;
                }
                for (size_t i = start; i < r; ++i) {
                    int d = (int)lifted[i].size() - 1;
                    if (degSum + d > curDeg) continue;
                    chosen.push_back(i);
                    dfs(i + 1, degSum + d);
                    chosen.pop_back();
                    if (found) return;
                }
            };
            dfs(0, 0);
        }
        if (!found) {
            result.push_back(cur);
            break;
        }
    }
    if (result.empty()) result.push_back(h);
    return result;
}

/// factor a monic square-free rational polynomial: returns primitive integer
/// irreducible factors (positive leading coefficient)
std::vector<Poly> factorSquarefreeMonic(const Poly& sf) {
    std::vector<Poly> out;
    size_t n = sf.deg();
    Poly prim;
    if (!primitiveInteger(sf, prim)) return out;
    if (n <= 1) { out.push_back(prim); return out; }
    BigInt an = prim.a.back().num;
    if (an.isNeg()) { for (Rational& c : prim.a) c = -c; an = -an; }
    if (!fitsI64(an)) { out.push_back(prim); return out; }
    // h(x) = an^(n-1) * g(x / an)  (monic integer)
    std::vector<BigInt> hBig(n + 1, BigInt(0));
    hBig[n] = BigInt(1);
    for (size_t i = 0; i < n; ++i) {
        BigInt c = prim.a[i].isInt() ? prim.a[i].num : BigInt(0);
        BigInt scale = BigInt(1);
        for (size_t e = 0; e < n - 1 - i; ++e) scale = scale * an;
        hBig[i] = c * scale;
        if (!fitsI64(hBig[i])) { out.push_back(prim); return out; }
    }
    IPoly h(n + 1);
    for (size_t i = 0; i <= n; ++i) h[i] = hBig[i].toInt64();
    std::vector<IPoly> fs = factorMonicZ(h);
    if (fs.size() <= 1) { out.push_back(prim); return out; }
    for (const IPoly& H : fs) {
        // P(y) = H(an * y)
        Poly P;
        BigInt anPow(1);
        for (size_t k = 0; k < H.size(); ++k) {
            BigInt c = BigInt(H[k]) * anPow;
            P.a.push_back(Rational(c));
            anPow = anPow * an;
        }
        P.trim();
        Poly pp;
        if (primitiveInteger(P, pp)) out.push_back(pp);
    }
    return out;
}

} // namespace

// ================================================================ public API

Poly pMonic(const Poly& p) {
    Poly r = p;
    r.trim();
    if (r.isZero()) return r;
    Rational lc = r.a.back();
    if (lc.isZero()) return Poly();
    for (Rational& c : r.a) c /= lc;
    return r;
}

Poly pSquareFreePart(const Poly& p) {
    Poly f = p;
    f.trim();
    if (f.deg() == 0) return f;
    Poly g = pGcd(f, pDeriv(f));
    if (g.deg() == 0) return f;
    Poly q = polyDivExact(f, g);
    return q.isZero() ? f : q;
}

std::vector<PolyFactor> pSquareFreeFactors(const Poly& pin) {
    std::vector<PolyFactor> out;
    Poly f = pMonic(pin);
    if (f.isZero() || f.deg() <= 0) return out;
    Poly fp = pDeriv(f);
    Poly c = pGcd(f, fp);
    Poly w = polyDivExact(f, c);
    if (w.isZero()) w = f;
    int64_t i = 1;
    for (int guard = 0; guard < 128; ++guard) {
        if (w.deg() <= 0) break;
        Poly y = pGcd(w, c);
        Poly z = polyDivExact(w, y);
        if (!z.isZero() && z.deg() > 0) out.push_back({pMonic(z), i});
        w = y;
        c = polyDivExact(c, y);
        if (c.isZero()) c.a.push_back(Rational(1));
        ++i;
    }
    return out;
}

std::vector<PolyFactor> pFactor(const Poly& pin) {
    std::vector<PolyFactor> out;
    Poly f = pin;
    f.trim();
    if (f.isZero() || f.deg() <= 0) return out;
    std::vector<PolyFactor> sq = pSquareFreeFactors(f);
    for (const PolyFactor& sf : sq) {
        std::vector<Poly> fs = factorSquarefreeMonic(pMonic(sf.f));
        for (Poly& g : fs) {
            // merge with existing equal factor (defensive)
            bool merged = false;
            for (PolyFactor& e : out) {
                if (e.f.a.size() == g.a.size() && e.f.a == g.a) {
                    e.mult += sf.mult;
                    merged = true;
                    break;
                }
            }
            if (!merged) out.push_back({g, sf.mult});
        }
    }
    // deterministic order: degree, then coefficients
    std::sort(out.begin(), out.end(), [](const PolyFactor& a, const PolyFactor& b) {
        if (a.f.deg() != b.f.deg()) return a.f.deg() < b.f.deg();
        for (size_t i = 0; i < a.f.a.size() && i < b.f.a.size(); ++i) {
            if (a.f.a[i] != b.f.a[i]) return a.f.a[i] < b.f.a[i];
        }
        return false;
    });
    return out;
}

Rational pResultant(const Poly& aIn, const Poly& bIn) {
    Poly a = aIn, b = bIn;
    a.trim();
    b.trim();
    if (a.isZero() || b.isZero()) return Rational(0);
    size_t m = a.deg(), n = b.deg();
    if (m == 0) return a.a[0].pow(Rational((int64_t)n));
    if (n == 0) return b.a[0].pow(Rational((int64_t)m));
    size_t sz = m + n;
    std::vector<std::vector<Rational>> M(sz, std::vector<Rational>(sz, Rational(0)));
    for (size_t r = 0; r < n; ++r) {
        for (size_t i = 0; i <= m; ++i) M[r][r + i] = a.a[m - i];
    }
    for (size_t r = 0; r < m; ++r) {
        for (size_t i = 0; i <= n; ++i) M[n + r][r + i] = b.a[n - i];
    }
    return bareissDet(M);
}

bool partialFractionDecompose(const Poly& numIn, const Poly& denIn, PartialFrac& out) {
    out.terms.clear();
    out.quotient = Poly();
    Poly num = numIn, den = denIn;
    num.trim();
    den.trim();
    if (den.isZero() || den.deg() == 0) return false;
    Poly q, r;
    if (!pDivMod(num, den, q, r)) return false;
    out.quotient = q;
    if (r.isZero()) return true;
    std::vector<PolyFactor> facs = pFactor(den);
    if (facs.empty()) return false;
    // For each factor f with multiplicity m: unknowns g_{j,k} x^k / f^j
    struct Slot {
        size_t facIdx;
        int64_t j;
        size_t k;
        size_t col;
        Poly basis;
    };
    std::vector<Slot> slots;
    size_t cols = 0;
    std::vector<Poly> fPowsFlat;
    for (size_t fi = 0; fi < facs.size(); ++fi) {
        const Poly& f = facs[fi].f;
        Poly fpow;
        fpow.a.push_back(Rational(1));
        for (int64_t j = 1; j <= facs[fi].mult; ++j) {
            fpow = pMul(fpow, f);
            Poly base = polyDivExact(den, fpow);
            if (base.isZero()) return false;
            for (size_t k = 0; k < f.deg(); ++k) {
                Poly basis = base;
                basis.a.insert(basis.a.begin(), k, Rational(0));
                slots.push_back({fi, j, k, cols++, std::move(basis)});
            }
        }
    }
    if (cols != den.deg()) return false;
    if (r.deg() >= den.deg()) return false;
    std::vector<std::vector<Rational>> M(den.deg(), std::vector<Rational>(cols, Rational(0)));
    std::vector<Rational> rhs(den.deg(), Rational(0));
    for (const Slot& s : slots)
        for (size_t d = 0; d < s.basis.a.size() && d < den.deg(); ++d)
            M[d][s.col] = s.basis.a[d];
    for (size_t d = 0; d < r.a.size() && d < den.deg(); ++d) rhs[d] = r.a[d];
    std::vector<Rational> sol = solveLinearSystem(M, rhs);
    if (sol.empty()) return false;
    // group terms by (factor, j)
    for (size_t fi = 0; fi < facs.size(); ++fi) {
        const Poly& f = facs[fi].f;
        Poly fpow;
        fpow.a.push_back(Rational(1));
        std::vector<Poly> pows(facs[fi].mult + 1);
        pows[0].a.push_back(Rational(1));
        for (int64_t j = 1; j <= facs[fi].mult; ++j) {
            pows[j] = pMul(pows[j - 1], f);
        }
        for (int64_t j = 1; j <= facs[fi].mult; ++j) {
            Poly numer;
            numer.a.assign(f.deg(), Rational(0));
            bool any = false;
            for (const Slot& s : slots) {
                if (s.facIdx != fi || s.j != j) continue;
                numer.a[s.k] = sol[s.col];
                if (!sol[s.col].isZero()) any = true;
            }
            numer.trim();
            if (!any) continue;
            Poly denTerm = pMonic(pows[j]);  // monic denominator for clean printing
            // numerator scales with denom normalisation
            Rational scale = pows[j].a.back();
            for (Rational& c : numer.a) c *= scale;
            out.terms.push_back({numer, denTerm});
        }
    }
    return true;
}

// ================================================================ syntax hook

namespace {

std::string singleVar(const Exptree* e) {
    std::string found;
    bool multiple = false;
    std::function<void(const Exptree*)> walk = [&](const Exptree* n) {
        if (!n || multiple) return;
        if (n->t == Exptree::T::Var) {
            if (n->var == "pi" || n->var == "e" || n->var == "i") return;
            if (found.empty()) found = n->var;
            else if (found != n->var) multiple = true;
            return;
        }
        for (const Exptree* c : n->child) walk(c);
    };
    walk(e);
    return multiple ? std::string() : found;
}

Exptree* buildProduct(const std::vector<Exptree*>& items) {
    if (items.empty()) return mkNum(1);
    Exptree* r = items[0];
    for (size_t i = 1; i < items.size(); ++i) r = mkFunc(op::MUL, {r, items[i]});
    return r;
}

} // namespace

Exptree* simplifyFactorHook(const std::string& f, const std::vector<Exptree*>& args) {
    if (f == op::FACTORPOLY || f == op::SQFR || f == op::RESULTANT || f == op::POLYDIVIDE) {
        size_t need = (f == op::RESULTANT || f == op::POLYDIVIDE) ? 3 : 2;
        if (args.size() != need) return nullptr;
        if (args.back()->t != Exptree::T::Var) return nullptr;
        const std::string x = args.back()->var;
        Poly p, p2;
        if (!toPoly(args[0], x, p)) return nullptr;
        if (need == 3 && !toPoly(args[1], x, p2)) return nullptr;
        Exptree* res = nullptr;
        if (f == op::FACTORPOLY) {
            p.trim();
            if (p.isZero() || p.deg() == 0) {
                res = fromPoly(p, x);
            } else {
                Rational lc = p.a.back();
                std::vector<PolyFactor> facs = pFactor(p);
                if (facs.empty()) {
                    res = fromPoly(p, x);
                } else {
                    Rational prodLc(1);
                    std::vector<Exptree*> items;
                    for (const PolyFactor& pf : facs) {
                        prodLc *= pf.f.a.back();
                        Exptree* fe = fromPoly(pf.f, x);
                        for (int64_t m = 1; m < pf.mult; ++m)
                            fe = mkFunc(op::MUL, {fe, fromPoly(pf.f, x)});
                        items.push_back(fe);
                    }
                    Rational c = lc / prodLc;
                    if (!(c.isOne())) items.insert(items.begin(), mkNum(c));
                    res = simplify(buildProduct(items));
                }
            }
        } else if (f == op::SQFR) {
            res = simplify(fromPoly(pSquareFreePart(p), x));
        } else if (f == op::RESULTANT) {
            res = mkNum(pResultant(p, p2));
        } else {  // divide
            Poly q, r;
            if (!pDivMod(p, p2, q, r)) return nullptr;
            res = mkFuncVec(op::LIST, {simplify(fromPoly(q, x)), simplify(fromPoly(r, x))});
        }
        if (res) for (Exptree* a : args) freeTree(a);
        return res;
    }
    if (f == "gcd" && args.size() == 2 && !(isNum(args[0]) && isNum(args[1]))) {
        std::string x;
        for (Exptree* a : args) {
            std::string v = singleVar(a);
            if (v.empty()) continue;
            if (x.empty()) x = v;
            else if (x != v) return nullptr;
        }
        if (x.empty()) return nullptr;
        Poly p, q;
        if (!toPoly(args[0], x, p) || !toPoly(args[1], x, q)) return nullptr;
        Poly g = pGcd(p, q);
        Exptree* res = simplify(fromPoly(g, x));
        for (Exptree* a : args) freeTree(a);
        return res;
    }
    return nullptr;
}

} // namespace CAS
