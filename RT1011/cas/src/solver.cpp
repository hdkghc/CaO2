/** @file /src/solver.cpp
 *  @brief Equation solving implementation for the CAS module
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
#include "cas/solver.hpp"

#include "cas/expand.hpp"
#include "cas/factorpoly.hpp"
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

/// factor a positive BigInt into prime factors (for rational root candidates)
std::vector<BigInt> primeFactors(BigInt n) {
    std::vector<BigInt> out;
    if (n.sgn() <= 0 || n.isNaN() || n.isInf()) return out;
    BigInt d(2);
    while (d * d <= n) {
        if ((n % d).isZero()) {
            out.push_back(d);
            n = n / d;
        } else {
            d += BigInt(1);
        }
    }
    if (!n.isOne()) out.push_back(n);
    return out;
}

std::vector<BigInt> divisorsFromFactors(const std::vector<BigInt>& pf) {
    std::vector<BigInt> out = {BigInt(1)};
    for (const BigInt& p : pf) {
        size_t n = out.size();
        for (size_t i = 0; i < n; ++i) out.push_back(out[i] * p);
    }
    return out;
}

bool rationalSquareRoot(const Rational& v, Rational& out) {
    if (v.isNeg() || v.isNaN() || v.isInf()) return false;
    BigInt rn = BigInt::isqrt(v.num);
    if (rn * rn != v.num) return false;
    BigInt rd = BigInt::isqrt(v.den);
    if (rd * rd != v.den) return false;
    out = Rational(rn, rd);
    return true;
}

/// roots of a quadratic a*x^2 + b*x + c = 0 (a != 0), including complex roots
void solveQuadratic(const Poly& p, std::vector<Exptree*>& roots) {
    if (p.a.size() < 3) return;
    Rational a = p.a[2], b = p.a[1], c = p.a[0];
    Rational disc = b * b - Rational(4) * a * c;
    if (disc.isNaN() || disc.isInf()) return;
    if (disc.isZero()) {
        roots.push_back(simplify(mkNum(-b / (Rational(2) * a))));
        return;
    }
    if (disc.sgn() > 0) {
        Rational sd;
        if (rationalSquareRoot(disc, sd)) {
            roots.push_back(simplify(mkNum((-b - sd) / (Rational(2) * a))));
            roots.push_back(simplify(mkNum((-b + sd) / (Rational(2) * a))));
            return;
        }
        Exptree* sq1 = mkFunc(op::SQRT, {mkNum(disc)});
        Exptree* sq2 = mkFunc(op::SQRT, {mkNum(disc)});
        Exptree* r1 = mkFunc(op::DIV, {mkFunc(op::SUB, {mkNum(-b), sq1}), mkNum(Rational(2) * a)});
        Exptree* r2 = mkFunc(op::DIV, {mkFunc(op::ADD, {mkNum(-b), sq2}), mkNum(Rational(2) * a)});
        roots.push_back(simplify(r1));
        roots.push_back(simplify(r2));
        return;
    }
    // negative discriminant: complex conjugate pair
    Rational nd = -disc;
    Exptree* sq1 = mkFunc(op::SQRT, {mkNum(nd)});
    Exptree* sq2 = mkFunc(op::SQRT, {mkNum(nd)});
    Exptree* im1 = mkFunc(op::MUL, {mkVar("i"), sq1});
    Exptree* im2 = mkFunc(op::MUL, {mkVar("i"), sq2});
    Exptree* num1 = mkFunc(op::ADD, {mkNum(-b), im1});
    Exptree* num2 = mkFunc(op::SUB, {mkNum(-b), im2});
    roots.push_back(simplify(mkFunc(op::DIV, {num1, mkNum(Rational(2) * a)})));
    roots.push_back(simplify(mkFunc(op::DIV, {num2, mkNum(Rational(2) * a)})));
}

/// solve an irreducible factor (degree 1 or 2 normally; higher degrees get a
/// rational-root fallback in case factorization bailed out)
void solveFactorPoly(Poly f, const std::string& x, std::vector<Exptree*>& roots) {
    f = pMonic(f);
    f.trim();
    if (f.deg() == 0) return;
    if (f.deg() == 1) {
        roots.push_back(simplify(mkNum(-f.a[0])));
        return;
    }
    if (f.deg() == 2) {
        solveQuadratic(f, roots);
        return;
    }
    // degree >= 3: rational root theorem fallback
    std::vector<BigInt> ints;
    BigInt scale;
    if (!toPrimitive(f, ints, scale)) return;
    if (ints.empty()) return;
    BigInt a0 = ints.front();
    BigInt an = ints.back();
    if (a0.isZero()) {
        roots.push_back(mkNum(0));
        // deflate by x
        Poly pcur;
        pcur.a.assign(ints.begin() + 1, ints.end());
        solveFactorPoly(pcur, x, roots);
        return;
    }
    if (an.isZero()) return;
    std::vector<BigInt> cur = ints;
    for (int guard = 0; guard < 32; ++guard) {
        if (cur.size() <= 2) break;
        bool found = false;
        auto pCands = divisorsFromFactors(primeFactors(a0.abs()));
        auto qCands = divisorsFromFactors(primeFactors(an.abs()));
        for (const BigInt& pp : pCands) {
            for (const BigInt& qq : qCands) {
                for (int sgn = 1; sgn >= -1; sgn -= 2) {
                    Rational root(sgn > 0 ? pp : BigInt() - pp, qq);
                    Rational acc(0);
                    for (size_t i = cur.size(); i > 0; --i) acc = acc * root + Rational(cur[i - 1]);
                    if (!acc.isZero()) continue;
                    roots.push_back(simplify(mkNum(root)));
                    Poly pcur;
                    pcur.a.reserve(cur.size());
                    for (const BigInt& v : cur) pcur.a.push_back(Rational(v));
                    Poly lin;
                    lin.a.push_back(-root);
                    lin.a.push_back(Rational(1));
                    Poly tq, tr;
                    if (!pDivMod(pcur, lin, tq, tr)) return;
                    if (!toPrimitive(tq, cur, scale)) return;
                    a0 = cur.front();
                    an = cur.back();
                    found = true;
                    break;
                }
                if (found) break;
            }
            if (found) break;
        }
        if (!found) break;
    }
    if (cur.size() == 2) {
        roots.push_back(simplify(mkNum(Rational(-cur[0], cur[1]))));
        return;
    }
    if (cur.size() == 3) {
        Poly q;
        q.a.push_back(Rational(cur[0]));
        q.a.push_back(Rational(cur[1]));
        q.a.push_back(Rational(cur[2]));
        solveQuadratic(q, roots);
    }
}

} // namespace

std::vector<Exptree*> solveZero(Exptree* e, const std::string& x) {
    std::vector<Exptree*> roots;
    if (!e) return roots;
    Exptree* poly = simplify(expand(e));
    Poly p;
    if (!toPoly(poly, x, p)) {
        freeTree(poly);
        return roots;
    }
    p.trim();
    freeTree(poly);
    if (p.isZero() || p.deg() == 0) return roots;
    // factor over Q; each irreducible factor can be solved independently
    std::vector<PolyFactor> facs = pFactor(p);
    if (facs.empty()) {
        solveFactorPoly(p, x, roots);
        return roots;
    }
    for (const PolyFactor& pf : facs) {
        solveFactorPoly(pf.f, x, roots);  // distinct roots only (multiplicity ignored)
    }
    return roots;
}

std::vector<Exptree*> solveEquation(Exptree* eq, const std::string& x) {
    if (!eq) return {};
    if (eq->t == Exptree::T::Func && eq->var == "=" && eq->child.size() == 2) {
        Exptree* diff = mkFunc(op::SUB, {eq->child[0], eq->child[1]});
        eq->child.clear();
        g_pool().free(eq);
        return solveZero(diff, x);
    }
    return solveZero(eq, x);
}

} // namespace CAS
