/** @file /src/poly.cpp
 *  @brief Univariate polynomial utilities implementation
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
#include "cas/poly.hpp"

namespace CAS {

bool toPoly(const Exptree* e, const std::string& x, Poly& out) {
    out.a.clear();
    if (!e) return true;
    switch (e->t) {
        case Exptree::T::Num:
            if (!e->num.isZero()) out.a.push_back(e->num);
            return true;
        case Exptree::T::Var:
            if (e->var == x) {
                out.a.push_back(Rational(0));
                out.a.push_back(Rational(1));
            } else {
                out.a.push_back(Rational(1));  // other variables treated as constants
            }
            return true;
        case Exptree::T::Func: {
            const std::string& f = e->var;
            if (f == op::ADD || f == op::SUB) {
                Poly l, r;
                if (!toPoly(e->child[0], x, l) || !toPoly(e->child[1], x, r)) return false;
                out = (f == op::ADD) ? pAdd(l, r) : pSub(l, r);
                return true;
            }
            if (f == op::MUL) {
                Poly acc;
                acc.a.push_back(Rational(1));
                for (const Exptree* ch : e->child) {
                    Poly p;
                    if (!toPoly(ch, x, p)) return false;
                    acc = pMul(acc, p);
                }
                out = acc;
                return true;
            }
            if (f == op::NEG && e->child.size() == 1) {
                if (!toPoly(e->child[0], x, out)) return false;
                for (Rational& c : out.a) c = -c;
                return true;
            }
            if (f == op::DIV && e->child.size() == 2) {
                Poly n, d;
                if (!toPoly(e->child[0], x, n) || !toPoly(e->child[1], x, d)) return false;
                if (d.deg() != 0) return false;  // only constant denominators
                Rational scale = d.a.empty() ? Rational(0) : d.a[0];
                if (scale.isZero()) return false;
                Rational inv = Rational(1) / scale;
                for (Rational& c : n.a) c *= inv;
                out = n;
                return true;
            }
            if (f == op::POW && e->child.size() == 2 && isNum(e->child[1]) &&
                e->child[1]->num.isInt() && !e->child[1]->num.isNeg()) {
                Poly b;
                if (!toPoly(e->child[0], x, b)) return false;
                int64_t n = e->child[1]->num.num.toInt64();
                Poly acc;
                acc.a.push_back(Rational(1));
                for (int64_t i = 0; i < n; ++i) acc = pMul(acc, b);
                out = acc;
                return true;
            }
            return false;
        }
        default:
            return false;
    }
}

Exptree* fromPoly(const Poly& p, const std::string& x) {
    Poly q = p;
    q.trim();
    Exptree* sum = nullptr;
    for (size_t i = q.a.size(); i > 0; --i) {
        const Rational& c = q.a[i - 1];
        if (c.isZero()) continue;
        Exptree* term;
        if (i == 1) {
            term = mkNum(c);
        } else {
            Exptree* pw = mkFunc(op::POW, {mkVar(x), mkNum((int64_t)(i - 1))});
            if (c.isOne()) term = pw;
            else term = mkFunc(op::MUL, {mkNum(c), pw});
        }
        sum = sum ? mkFunc(op::ADD, {sum, term}) : term;
    }
    return sum ? sum : mkNum(0);
}

Poly pAdd(const Poly& a, const Poly& b) {
    Poly r;
    size_t n = std::max(a.a.size(), b.a.size());
    r.a.resize(n, Rational(0));
    for (size_t i = 0; i < a.a.size(); ++i) r.a[i] += a.a[i];
    for (size_t i = 0; i < b.a.size(); ++i) r.a[i] += b.a[i];
    r.trim();
    return r;
}

Poly pSub(const Poly& a, const Poly& b) {
    Poly r;
    size_t n = std::max(a.a.size(), b.a.size());
    r.a.resize(n, Rational(0));
    for (size_t i = 0; i < a.a.size(); ++i) r.a[i] += a.a[i];
    for (size_t i = 0; i < b.a.size(); ++i) r.a[i] -= b.a[i];
    r.trim();
    return r;
}

Poly pMul(const Poly& a, const Poly& b) {
    Poly r;
    if (a.isZero() || b.isZero()) return r;
    r.a.assign(a.a.size() + b.a.size() - 1, Rational(0));
    for (size_t i = 0; i < a.a.size(); ++i) {
        if (a.a[i].isZero()) continue;
        for (size_t j = 0; j < b.a.size(); ++j) {
            r.a[i + j] += a.a[i] * b.a[j];
        }
    }
    r.trim();
    return r;
}

bool pDivMod(const Poly& a, const Poly& b, Poly& q, Poly& r) {
    q.a.clear();
    r = a;
    if (b.isZero()) return false;
    if (b.a.back().isZero()) return false;
    while (!r.isZero() && r.deg() >= b.deg()) {
        size_t shift = r.deg() - b.deg();
        Rational factor = r.a.back() / b.a.back();
        Poly shiftPoly;
        shiftPoly.a.assign(shift + 1, Rational(0));
        shiftPoly.a[shift] = factor;
        if (q.a.size() < shift + 1) q.a.resize(shift + 1, Rational(0));
        q.a[shift] += factor;
        // r -= b * shiftPoly * factor
        Poly prod = pMul(b, shiftPoly);
        r = pSub(r, prod);
    }
    q.trim();
    r.trim();
    return true;
}

Poly pGcd(const Poly& a, const Poly& b) {
    Poly x = a, y = b;
    x.trim();
    y.trim();
    if (x.isZero()) {
        if (!y.isZero()) {
            Rational lc = y.a.back();
            for (Rational& c : y.a) c /= lc;
        }
        return y;
    }
    if (y.isZero()) {
        Rational lc = x.a.back();
        for (Rational& c : x.a) c /= lc;
        return x;
    }
    while (!y.isZero()) {
        Poly q, r;
        pDivMod(x, y, q, r);
        x = y;
        y = r;
    }
    if (!x.isZero()) {
        Rational lc = x.a.back();
        for (Rational& c : x.a) c /= lc;
    }
    return x;
}

Poly pDeriv(const Poly& a) {
    Poly r;
    for (size_t i = 1; i < a.a.size(); ++i) {
        r.a.push_back(a.a[i] * Rational((int64_t)i));
    }
    r.trim();
    return r;
}

bool toPrimitive(const Poly& p, std::vector<BigInt>& out, BigInt& factor) {
    // scale coefficients to integers: multiply by LCM of denominators
    if (p.isZero()) return false;
    BigInt lcm(1);
    bool first = true;
    for (const Rational& c : p.a) {
        if (c.isZero()) continue;
        if (first) {
            lcm = c.den;
            first = false;
        } else {
            lcm = lcm * c.den / BigInt::gcd(lcm, c.den);
        }
    }
    BigInt g(0);
    std::vector<BigInt> ints;
    for (const Rational& c : p.a) {
        BigInt v = c.num * (lcm / c.den);
        ints.push_back(v);
        if (!v.isZero()) g = g.isZero() ? v.abs() : BigInt::gcd(g, v.abs());
    }
    if (g.isZero()) return false;
    out.clear();
    for (BigInt& v : ints) out.push_back(v / g);
    factor = lcm / g;
    return true;
}

std::vector<Rational> solveLinearSystem(std::vector<std::vector<Rational>> A,
                                        std::vector<Rational> b) {
    size_t m = b.size();
    if (A.size() != m) return {};
    size_t n = m ? A[0].size() : 0;
    for (auto& row : A)
        if (row.size() != n) return {};
    // augmented matrix
    for (size_t i = 0; i < m; ++i) A[i].push_back(b[i]);
    // Gauss-Jordan RREF
    size_t rank = 0;
    for (size_t col = 0; col < n && rank < m; ++col) {
        size_t piv = m;
        for (size_t row = rank; row < m; ++row) {
            if (!A[row][col].isZero()) { piv = row; break; }
        }
        if (piv == m) continue;
        std::swap(A[rank], A[piv]);
        Rational d = A[rank][col];
        for (size_t j = col; j <= n; ++j) A[rank][j] /= d;
        for (size_t row = 0; row < m; ++row) {
            if (row == rank || A[row][col].isZero()) continue;
            Rational factor = A[row][col];
            for (size_t j = col; j <= n; ++j) A[row][j] -= factor * A[rank][j];
        }
        ++rank;
    }
    // consistency: any all-zero coefficient row must have zero rhs
    for (size_t row = rank; row < m; ++row)
        if (!A[row][n].isZero()) return {};
    // particular solution with free variables set to zero
    std::vector<Rational> x(n, Rational(0));
    size_t col = 0;
    for (size_t r2 = 0; r2 < rank && col < n; ++r2) {
        while (col < n && A[r2][col].isZero()) ++col;
        if (col == n) break;
        x[col] = A[r2][n];
        ++col;
    }
    return x;
}

} // namespace CAS
