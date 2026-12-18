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
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

/// factor a positive BigInt into prime powers (trial division; sizes are
/// calculator-scale so this is bounded in practice)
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

/// all divisors from prime factor list
std::vector<BigInt> divisorsFromFactors(const std::vector<BigInt>& pf) {
    std::vector<BigInt> out = {BigInt(1)};
    for (const BigInt& p : pf) {
        size_t n = out.size();
        for (size_t i = 0; i < n; ++i) out.push_back(out[i] * p);
    }
    return out;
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

    if (p.isZero()) return roots;  // identity: infinite solutions, report none

    if (p.deg() == 0) return roots;  // constant != 0: no solution

    if (p.deg() == 1) {
        // a x + b = 0 -> x = -b/a
        roots.push_back(simplify(mkFunc(op::DIV, {mkNum(-p.a[0]), mkNum(p.a[1])})));
        return roots;
    }
    if (p.deg() == 2) {
        // a x^2 + b x + c = 0
        Rational a = p.a[2], b = p.a[1], c = p.a[0];
        Rational disc = b * b - Rational(4) * a * c;
        if (disc.isNaN() || disc.isInf()) return roots;
        if (disc.sgn() < 0) return roots;  // complex roots: not yet supported
        if (disc.isZero()) {
            roots.push_back(simplify(mkFunc(op::DIV, {mkNum(-b), mkNum(Rational(2) * a)})));
            return roots;
        }
        // check perfect square
        if (disc.isInt() && disc.num.sgn() > 0) {
            BigInt r = BigInt::isqrt(disc.num);
            if (r * r == disc.num) {
                Rational sr(r);
                roots.push_back(simplify(mkFunc(op::DIV, {mkNum(-b - sr), mkNum(Rational(2) * a)})));
                roots.push_back(simplify(mkFunc(op::DIV, {mkNum(-b + sr), mkNum(Rational(2) * a)})));
                return roots;
            }
        }
        // radical roots: (-b +/- sqrt(disc)) / (2a)
        Exptree* sq = mkFunc(op::SQRT, {mkNum(disc)});
        roots.push_back(simplify(mkFunc(op::DIV, {mkFunc(op::SUB, {mkNum(-b), sq}), mkNum(Rational(2) * a)})));
        roots.push_back(simplify(mkFunc(op::DIV, {mkFunc(op::ADD, {mkNum(-b), mkFunc(op::SQRT, {mkNum(disc)})}),
                                                  mkNum(Rational(2) * a)})));
        return roots;
    }

    // degree >= 3: rational root theorem over primitive integer coefficients
    std::vector<BigInt> ints;
    BigInt scale;
    if (!toPrimitive(p, ints, scale)) return roots;
    BigInt a0 = ints.front();
    BigInt an = ints.back();
    if (a0.isZero() || an.isZero()) return roots;
    std::vector<BigInt> pCands = divisorsFromFactors(primeFactors(a0.abs()));
    std::vector<BigInt> qCands = divisorsFromFactors(primeFactors(an.abs()));
    std::vector<BigInt> cur = ints;  // current primitive coefficients

    auto evalAt = [&](const Rational& rv) {
        Rational acc(0);
        for (size_t i = cur.size(); i > 0; --i) acc = acc * rv + Rational(cur[i - 1]);
        return acc;
    };

    for (int pass = 0; pass < 16; ++pass) {
        bool found = false;
        for (const BigInt& pp : pCands) {
            for (const BigInt& qq : qCands) {
                for (int sgn = 1; sgn >= -1; sgn -= 2) {
                    Rational root(sgn > 0 ? pp : BigInt() - pp, qq);
                    if (!evalAt(root).isZero()) continue;
                    roots.push_back(mkNum(root));
                    // divide out (x - root)
                    Poly pcur;
                    pcur.a.reserve(cur.size());
                    for (const BigInt& v : cur) pcur.a.push_back(Rational(v));
                    Poly lin;
                    lin.a.push_back(-root);
                    lin.a.push_back(Rational(1));
                    Poly tq, tr;
                    if (!pDivMod(pcur, lin, tq, tr)) return roots;
                    if (!toPrimitive(tq, cur, scale)) return roots;
                    found = true;
                    break;
                }
                if (found) break;
            }
            if (found) break;
        }
        if (!found) break;
        if (cur.size() <= 2) {
            // remaining linear factor: root = -b/a
            Rational root(-cur[0], cur[1]);
            roots.push_back(mkNum(root));
            break;
        }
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
