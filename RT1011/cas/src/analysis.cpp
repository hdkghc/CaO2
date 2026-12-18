/** @file /src/analysis.cpp
 *  @brief Numerical and symbolic analysis implementation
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
#include "cas/analysis.hpp"

#include "cas/calculus.hpp"
#include "cas/eval.hpp"
#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

Rational evalPoly(const Poly& p, const Rational& x) {
    Rational acc;
    for (size_t i = p.a.size(); i > 0; --i) acc = acc * x + p.a[i - 1];
    return acc;
}

int signAt(const Poly& p, const Rational& x) {
    Rational v = evalPoly(p, x);
    if (v.isZero()) return 0;
    return v.num.isNeg() ? -1 : 1;
}

int signVariations(const std::vector<Poly>& chain, const Rational& x) {
    int prev = 0, var = 0;
    for (const Poly& p : chain) {
        int s = signAt(p, x);
        if (s == 0) continue;
        if (prev != 0 && s != prev) ++var;
        prev = s;
    }
    return var;
}

/// shrink an isolating interval by bisection until width <= bound or root hit
void refineRoot(const std::vector<Poly>& chain, Rational& a, Rational& b,
                int digits) {
    Rational target(1);
    for (int i = 0; i < digits; ++i) target = target / Rational(2);
    for (int iter = 0; iter < 256; ++iter) {
        if (b - a <= target) break;
        Rational mid = (a + b) / Rational(2);
        if (signAt(chain[0], mid) == 0) { a = b = mid; return; }
        // which half contains the single root?
        if (sturmCount(chain, a, mid) > 0) b = mid;
        else a = mid;
    }
}

} // namespace

std::vector<Poly> sturmChain(const Poly& p) {
    std::vector<Poly> chain;
    Poly p0 = p;
    p0.trim();
    if (p0.isZero()) return chain;
    chain.push_back(p0);
    Poly p1 = pDeriv(p0);
    p1.trim();
    if (p1.isZero()) return chain;  // constant poly: no Sturm chain
    chain.push_back(p1);
    for (int guard = 0; guard < 256; ++guard) {
        Poly q, r;
        if (!pDivMod(chain[chain.size() - 2], chain.back(), q, r)) break;
        if (r.isZero()) break;
        for (Rational& c : r.a) c = -c;  // negate the remainder
        r.trim();
        chain.push_back(r);
        if (r.deg() == 0) break;
    }
    return chain;
}

int sturmCount(const std::vector<Poly>& chain, const Rational& lo, const Rational& hi) {
    if (chain.empty() || hi <= lo) return 0;
    return signVariations(chain, lo) - signVariations(chain, hi);
}

std::vector<std::pair<Rational, Rational>> isolateRealRoots(const Poly& p, int digits) {
    std::vector<std::pair<Rational, Rational>> out;
    Poly sq = p;
    sq.trim();
    if (sq.isZero() || sq.deg() == 0) return out;
    // make squarefree: p / gcd(p, p')
    Poly g = pGcd(sq, pDeriv(sq));
    if (!g.isZero()) {
        Poly qq, rem;
        if (pDivMod(sq, g, qq, rem) && rem.isZero()) sq = qq;
    }
    sq.trim();
    std::vector<Poly> chain = sturmChain(sq);
    if (chain.empty()) return out;

    // find a bound B with all roots in (-B, B): Cauchy bound 1 + max|a_i/an|
    Rational lc = sq.a.back();
    Rational B(1);
    for (const Rational& c : sq.a) {
        Rational ratio = (c < Rational(0) ? -c : c) / (lc < Rational(0) ? -lc : lc);
        if (ratio + Rational(1) > B) B = ratio + Rational(1);
    }
    Rational lo = -B, hi = B;

    // split [lo,hi] at integers first, then refine each cell holding roots
    int64_t l = lo.num.toInt64() - 1;
    int64_t h = hi.num.toInt64() + 1;
    for (int64_t k = l; k < h; ++k) {
        Rational a(k), b(k + 1);
        int cnt = sturmCount(chain, a, b);
        for (int j = 0; j < cnt; ++j) {
            Rational ra = a, rb = b;
            refineRoot(chain, ra, rb, digits);
            out.push_back({ra, rb});
        }
    }
    return out;
}

Exptree* simplifyAnalysisHook(const std::string& f,
                              const std::vector<Exptree*>& args) {
    // sturm(p, x) / realroots(p, x[, digits]): need a poly in x
    if (f != "sturm" && f != "realroots") return nullptr;
    if (args.size() != 2 && args.size() != 3) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    const std::string x = args[1]->var;
    Poly p;
    if (!toPoly(args[0], x, p)) return nullptr;
    Exptree* result = nullptr;
    if (f == "sturm") {
        std::vector<Poly> chain = sturmChain(p);
        std::vector<Exptree*> items;
        for (const Poly& poly : chain) items.push_back(fromPoly(poly, x));
        result = mkFuncVec(op::LIST, std::move(items));
    } else {
        int digits = 20;
        if (args.size() == 3) {
            if (!isNum(args[2]) || !args[2]->num.isInt()) return nullptr;
            digits = (int)args[2]->num.num.toInt64();
            if (digits < 1 || digits > 60) digits = 20;
        }
        auto roots = isolateRealRoots(p, digits);
        std::vector<Exptree*> items;
        for (const auto& iv : roots)
            items.push_back(mkFunc(op::LIST, {mkNum(iv.first), mkNum(iv.second)}));
        result = mkFuncVec(op::LIST, std::move(items));
    }
    for (Exptree* a : args) freeTree(a);
    return result;
}

} // namespace CAS
