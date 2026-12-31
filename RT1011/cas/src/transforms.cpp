/** @file /src/transforms.cpp
 *  @brief Laplace transforms, symbolic sums/products, Bernoulli numbers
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
#include "cas/transforms.hpp"

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include "cas/algebra.hpp"
#include "cas/calculus.hpp"
#include "cas/expand.hpp"
#include "cas/factorpoly.hpp"
#include "cas/eval.hpp"
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

BigInt chooseInt(int64_t n, int64_t k) {
    if (k < 0 || k > n) return BigInt(0);
    if (k > n - k) k = n - k;
    BigInt r(1);
    for (int64_t i = 1; i <= k; ++i) r = r * BigInt(n - k + i) / BigInt(i);
    return r;
}

void flattenAddOwned(Exptree* n, std::vector<Exptree*>& out) {
    if (n->t == Exptree::T::Func && n->var == op::ADD) {
        for (Exptree* c : n->child) flattenAddOwned(c, out);
        n->child.clear();
        g_pool().free(n);
    } else {
        out.push_back(n);
    }
}

bool onlyVar(const Exptree* e, const std::string& x) {
    if (!e) return false;
    if (e->t == Exptree::T::Num) return true;
    if (e->t == Exptree::T::Var) return e->var == x;
    if (e->t == Exptree::T::Func) {
        for (const Exptree* c : e->child)
            if (!onlyVar(c, x)) return false;
        return true;
    }
    return false;
}

bool matchLinearOnly(const Exptree* e, const std::string& x, Rational& a, Rational& b) {
    if (!onlyVar(e, x)) return false;
    Poly p;
    if (!toPoly(e, x, p) || p.deg() > 1) return false;
    a = p.a.size() >= 2 ? p.a[1] : Rational(0);
    b = p.a.empty() ? Rational(0) : p.a[0];
    return true;
}

// ------------------------------------------------------------------ sum

Exptree* powerSumExpr(int64_t p, const Exptree* upper) {
    // sum_{k=1}^n k^p = 1/(p+1) sum_{j=0}^p (-1)^j C(p+1,j) B_j n^(p+1-j)
    std::vector<Exptree*> terms;
    for (int64_t j = 0; j <= p; ++j) {
        Rational B = bernoulliNumber(j);
        if (B.isZero()) continue;
        Rational coeff = Rational(chooseInt(p + 1, j)) * B / Rational(p + 1);
        if (j & 1) coeff = -coeff;
        if (coeff.isZero()) continue;
        int64_t e = p + 1 - j;
        Exptree* pw = e == 1 ? cloneTree(upper) : mkFunc(op::POW, {cloneTree(upper), mkNum(e)});
        Exptree* term = coeff.isOne() ? pw : (coeff == Rational(-1) ? mkFunc(op::NEG, {pw}) : mkFunc(op::MUL, {mkNum(coeff), pw}));
        terms.push_back(term);
    }
    if (terms.empty()) return mkNum(0);
    Exptree* sum = terms[0];
    for (size_t i = 1; i < terms.size(); ++i) sum = mkFunc(op::ADD, {sum, terms[i]});
    return sum;
}

bool isIntNum(const Exptree* e, int64_t& v) {
    if (!isNum(e) || !e->num.isInt()) return false;
    if (e->num.isInf() || e->num.isNaN()) return false;
    v = e->num.num.toInt64();
    return true;
}

/// exact rational square root of a positive rational; false when irrational
bool rationalSqrtExact(const Rational& v, Rational& out) {
    if (v.isNeg() || v.isNaN() || v.isInf() || v.isZero()) return false;
    BigInt rn = BigInt::isqrt(v.num);
    if (rn * rn != v.num) return false;
    BigInt rd = BigInt::isqrt(v.den);
    if (rd * rd != v.den) return false;
    out = Rational(rn, rd);
    return true;
}

Exptree* powerSumDif(int64_t p, const Exptree* hi, const Exptree* lo, bool& ok) {
    ok = true;
    // S_p(hi) - S_p(lo-1)
    Exptree* a = powerSumExpr(p, hi);
    int64_t loV;
    if (isIntNum(lo, loV)) {
        if (loV == 1) return a;
        Exptree* lm1 = mkNum(loV - 1);
        Exptree* b = powerSumExpr(p, lm1);
        freeTree(lm1);
        return mkFunc(op::SUB, {a, b});
    }
    if (lo->t == Exptree::T::Var) {
        Exptree* lm1 = simplify(mkFunc(op::SUB, {cloneTree(lo), mkNum(1)}));
        Exptree* b = powerSumExpr(p, lm1);
        freeTree(lm1);
        return mkFunc(op::SUB, {a, b});
    }
    freeTree(a);
    ok = false;
    return nullptr;
}

Exptree* handleSum(const std::vector<Exptree*>& args) {
    if (args.size() != 4) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    const std::string k = args[1]->var;
    const Exptree* lo = args[2];
    const Exptree* hi = args[3];
    // bounds must be integer literals or a variable
    bool loOk = (isNum(lo) && lo->num.isInt()) || lo->t == Exptree::T::Var;
    bool hiOk = (isNum(hi) && hi->num.isInt()) || hi->t == Exptree::T::Var;
    bool hiInf = isNum(hi) && hi->num.isInf() && !hi->num.isNeg();
    if (!loOk) return nullptr;

    // zeta special cases: sum 1/k^p from 1 to inf
    if (hiInf) {
        int64_t loV;
        if (!isIntNum(lo, loV) || loV != 1) return nullptr;
        int64_t p = 0;
        {
            if (args[0]->t == Exptree::T::Func && args[0]->var == op::DIV &&
                args[0]->child.size() == 2 && isNum(args[0]->child[0]) &&
                args[0]->child[0]->num.isOne() && args[0]->child[1]->t == Exptree::T::Func &&
                args[0]->child[1]->var == op::POW && args[0]->child[1]->child.size() == 2 &&
                isVar(args[0]->child[1]->child[0], k.c_str())) {
                int64_t e;
                if (isIntNum(args[0]->child[1]->child[1], e) && e > 0) p = e;
            } else if (args[0]->t == Exptree::T::Func && args[0]->var == op::POW &&
                       args[0]->child.size() == 2 && isVar(args[0]->child[0], k.c_str())) {
                int64_t e;
                if (isIntNum(args[0]->child[1], e) && e < 0) p = -e;
            }
            if (p == 2 || p == 4 || p == 6) {
                Exptree* pi = mkVar("pi");
                Exptree* pip = mkFunc(op::POW, {pi, mkNum(p)});
                int64_t denom = p == 2 ? 6 : (p == 4 ? 90 : 945);
                Exptree* res = simplify(mkFunc(op::DIV, {pip, mkNum(denom)}));
                return res;
            }
        }
        return nullptr;
    }
    if (!hiOk) return nullptr;

    // 1) polynomial in k
    Poly pk;
    if (toPoly(args[0], k, pk)) {
        pk.trim();
        if (pk.isZero()) return mkNum(0);
        std::vector<Exptree*> terms;
        bool ok = true;
        for (size_t p = 0; p < pk.a.size(); ++p) {
            if (pk.a[p].isZero()) continue;
            bool okp = false;
            Exptree* ps = powerSumDif((int64_t)p, hi, lo, okp);
            if (!okp) {
                ok = false;
                if (ps) freeTree(ps);
                break;
            }
            if (pk.a[p].isOne()) terms.push_back(ps);
            else terms.push_back(mkFunc(op::MUL, {mkNum(pk.a[p]), ps}));
        }
        if (ok) {
            if (terms.empty()) return mkNum(0);
            Exptree* r = terms[0];
            for (size_t i = 1; i < terms.size(); ++i) r = mkFunc(op::ADD, {r, terms[i]});
            return simplify(r);
        }
        for (Exptree* t : terms) freeTree(t);
    }

    // 1b) sum of a reciprocal power: sum(1/k^p, k, 1, n) = harmonic-style
    //     sum; only the p == 1 case has a closed form we can express
    {
        const Exptree* e = args[0];
        const Exptree* num = nullptr;
        const Exptree* den = nullptr;
        if (e->t == Exptree::T::Func && e->var == op::DIV && e->child.size() == 2) {
            num = e->child[0];
            den = e->child[1];
        } else if (e->t == Exptree::T::Func && e->var == op::POW && e->child.size() == 2) {
            // k^(-1) written as a negative power
            int64_t pe = 0;
            if (isIntNum(e->child[1], pe) && pe == -1 && isVar(e->child[0], k.c_str())) {
                num = nullptr;  // 1 / k
                den = e->child[0];
            }
        }
        if (num && den && isNum(num) && num->num.isOne() && isVar(den, k.c_str())) {
            int64_t loV;
            if (isIntNum(lo, loV) && loV == 1) {
                // sum(1/k, k, 1, n) = harmonic(n)
                return simplify(mkFunc(op::HARMONIC, {cloneTree(hi)}));
            }
            if (lo->t == Exptree::T::Var) {
                // sum(1/k, k, lo, n) = harmonic(n) - harmonic(lo-1)
                Exptree* hn = simplify(mkFunc(op::HARMONIC, {cloneTree(hi)}));
                Exptree* hl = simplify(mkFunc(op::HARMONIC, {mkNum(0)}));
                return simplify(mkFunc(op::SUB, {hn, hl}));
            }
        }
    }

    // 2) geometric c * r^k
    //    extract the numeric coefficient and the base of the k-th power
    Rational coeff(1);
    Exptree* base = nullptr;   // owned; nullptr means "no geometric form"
    bool inverted = false;
    {
        const Exptree* e = args[0];
        const Exptree* pw = nullptr;
        bool okM = true;
        std::vector<const Exptree*> stack = {e};
        while (!stack.empty()) {
            const Exptree* n = stack.back();
            stack.pop_back();
            if (!n) continue;
            if (n->t == Exptree::T::Num) { coeff *= n->num; continue; }
            if (n->t == Exptree::T::Func && n->var == op::MUL) {
                for (const Exptree* c : n->child) stack.push_back(c);
                continue;
            }
            if (n->t == Exptree::T::Func && n->var == op::DIV && n->child.size() == 2) {
                // c / r^k  ==  c * (1/r)^k
                if (!isNum(n->child[0]) || pw) { okM = false; break; }
                const Exptree* d = n->child[1];
                if (d->t != Exptree::T::Func || d->var != op::POW || d->child.size() != 2 ||
                    !isVar(d->child[1], k.c_str())) { okM = false; break; }
                coeff = coeff * n->child[0]->num;
                inverted = true;
                pw = d;
                continue;
            }
            if (n->t == Exptree::T::Func && n->var == op::POW && n->child.size() == 2 &&
                isVar(n->child[1], k.c_str())) {
                if (pw) { okM = false; break; }
                pw = n;
                continue;
            }
            okM = false;
            break;
        }
        if (!okM || !pw) { coeff = Rational(1); base = nullptr; }
        else {
            base = inverted ? mkFunc(op::DIV, {mkNum(1), cloneTree(pw->child[0])})
                            : cloneTree(pw->child[0]);
        }
    }
    if (base) {
        // base must not contain k
        bool hasK = false;
        std::vector<const Exptree*> st = {base};
        while (!st.empty()) {
            const Exptree* n = st.back();
            st.pop_back();
            if (!n) continue;
            if (n->t == Exptree::T::Var && n->var == k) { hasK = true; break; }
            for (const Exptree* c : n->child) st.push_back(c);
        }
        if (hasK) { freeTree(base); return nullptr; }
        int64_t loV, hiV;
        if (!isIntNum(lo, loV) || !isIntNum(hi, hiV)) { freeTree(base); return nullptr; }
        // r == 1 -> constant term
        if (base->t == Exptree::T::Num && base->num.isOne()) {
            Exptree* res = mkNum(coeff * Rational(hiV - loV + 1));
            freeTree(base);
            return res;
        }
        // sum_{k=lo}^{hi} c*r^k = c * (r^(hi+1) - r^lo) / (r - 1)
        Exptree* rHi = mkFunc(op::POW, {cloneTree(base), mkNum(hiV + 1)});
        Exptree* rLo = mkFunc(op::POW, {cloneTree(base), mkNum(loV)});
        Exptree* numr = mkFunc(op::SUB, {rHi, rLo});
        Exptree* denr = mkFunc(op::SUB, {base, mkNum(1)});
        Exptree* frac = mkFunc(op::DIV, {numr, denr});
        if (!coeff.isOne()) frac = mkFunc(op::MUL, {mkNum(coeff), frac});
        Exptree* res = simplify(frac);
        return res;
    }
    return nullptr;
}

// ------------------------------------------------------------------ product

Exptree* handleProduct(const std::vector<Exptree*>& args) {
    if (args.size() != 4) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    const std::string k = args[1]->var;
    int64_t loV, hiV;
    if (!isIntNum(args[2], loV) || !isIntNum(args[3], hiV)) {
        // symbolic factorial case: product(k, k, 1, n) -> factorial(n)
        if (args[3]->t == Exptree::T::Var && args[0]->t == Exptree::T::Var &&
            args[0]->var == k && isIntNum(args[2], loV)) {
            Exptree* fhi = simplify(mkFunc(op::FACTORIAL, {cloneTree(args[3])}));
            Exptree* flo = simplify(mkFunc(op::FACTORIAL, {mkNum(loV - 1)}));
            return simplify(mkFunc(op::DIV, {fhi, flo}));
        }
        return nullptr;
    }
    if (hiV < loV) return mkNum(1);
    if (hiV - loV > 400) return nullptr;
    Exptree* acc = mkNum(1);
    for (int64_t v = loV; v <= hiV; ++v) {
        // substVar clones the replacement, so the temporary must be released
        Exptree* repl = mkNum(v);
        Exptree* term = simplify(substVar(args[0], k, repl));
        freeTree(repl);
        acc = mkFunc(op::MUL, {acc, term});
    }
    return simplify(acc);
}

// ------------------------------------------------------------------ laplace

struct LaplaceFactor {
    Rational coeff = Rational(1);
    int64_t xPow = 0;
    bool hasTrans = false;
    std::string transName;
    Rational a = Rational(0);
    Rational b = Rational(0);  // argument a*x+b
    bool ok = true;
};

void collectMulFactors(const Exptree* e, std::vector<const Exptree*>& out) {
    if (e->t == Exptree::T::Func && e->var == op::MUL) {
        for (const Exptree* c : e->child) collectMulFactors(c, out);
    } else {
        out.push_back(e);
    }
}

/// A Laplace transform kept in factored form: num(s) / den(s)^k.
/// A Laplace transform kept in factored form: num(s) / den(s)^k.
/// Keeping the denominator as (base polynomial, exponent) preserves the
/// power structure: (s-1)^3 stays (s-1)^3 instead of being expanded.
/// The numerator is a sum of terms p_i(s) * c_i, where c_i is a constant
/// factor (possibly irrational, e.g. cos(b)) and p_i is a polynomial.
struct LapNumTerm {
    Poly p;                 // polynomial in s
    Exptree* c = nullptr;   // owned constant factor; null means 1
};

struct LapRat {
    std::vector<LapNumTerm> terms;
    Poly den;               // base denominator polynomial in s
    int64_t k = 1;          // exponent of den
};

void lapRatFree(LapRat& r) {
    for (LapNumTerm& t : r.terms) {
        if (t.c) freeTree(t.c);
        t.c = nullptr;
    }
    r.terms.clear();
}

/// d/ds of num/den^k = (num' * den - k * num * den') / den^(k+1)
void lapRatDiff(LapRat& r) {
    Poly dDen = pDeriv(r.den);
    std::vector<LapNumTerm> out;
    for (const LapNumTerm& t : r.terms) {
        Poly dP = pDeriv(t.p);
        // (p' * den - k * p * den')
        Poly kP = t.p;
        for (Rational& c : kP.a) c *= Rational(r.k);
        Poly np = pSub(pMul(dP, r.den), pMul(kP, dDen));
        np.trim();
        if (np.isZero()) continue;
        LapNumTerm nt;
        nt.p = np;
        nt.c = t.c ? cloneTree(t.c) : nullptr;
        out.push_back(nt);
    }
    lapRatFree(r);
    r.terms = std::move(out);
    r.k += 1;
}

/// build the expression tree num / den^k
Exptree* lapRatToTree(const LapRat& r, const std::string& s) {
    std::vector<Exptree*> parts;
    for (const LapNumTerm& t : r.terms) {
        Exptree* p = fromPoly(t.p, s);
        // a constant numerator times a constant factor collapses to a number
        if (t.c) {
            if (isNum(p) && p->num.isOne()) {
                freeTree(p);  // replaced by the constant factor
                p = cloneTree(t.c);
            } else {
                p = mkFunc(op::MUL, {cloneTree(t.c), p});
            }
        }
        parts.push_back(p);
    }
    Exptree* num;
    if (parts.empty()) num = mkNum(0);
    else if (parts.size() == 1) num = parts[0];
    else {
        num = parts[0];
        for (size_t i = 1; i < parts.size(); ++i) num = mkFunc(op::ADD, {num, parts[i]});
    }
    Exptree* den = r.k == 1 ? fromPoly(r.den, s) : mkFunc(op::POW, {fromPoly(r.den, s), mkNum(r.k)});
    return mkFunc(op::DIV, {num, den});
}

Exptree* laplaceTerm(const Exptree* term, const std::string& x, const std::string& s, bool& ok) {
    ok = false;
    LaplaceFactor lf;
    std::vector<const Exptree*> facs;
    collectMulFactors(term, facs);
    for (const Exptree* f : facs) {
        if (isNum(f)) {
            lf.coeff *= f->num;
            continue;
        }
        if (isVar(f, x.c_str())) {
            lf.xPow += 1;
            continue;
        }
        if (f->t == Exptree::T::Func && f->var == op::POW && f->child.size() == 2 &&
            isVar(f->child[0], x.c_str()) && isNum(f->child[1]) && f->child[1]->num.isInt() &&
            !f->child[1]->num.isNeg()) {
            lf.xPow += f->child[1]->num.num.toInt64();
            continue;
        }
        if (f->t == Exptree::T::Func && f->child.size() == 1 &&
            (f->var == op::EXP || f->var == op::SIN || f->var == op::COS ||
             f->var == op::SINH || f->var == op::COSH)) {
            if (lf.hasTrans) return nullptr;  // product of two transforms unsupported
            Rational a, b;
            if (!matchLinearOnly(f->child[0], x, a, b) || a.isZero()) return nullptr;
            lf.hasTrans = true;
            lf.transName = f->var;
            lf.a = a;
            lf.b = b;
            continue;
        }
        return nullptr;
    }
    if (lf.xPow < 0 || lf.xPow > 60) return nullptr;
    Exptree* sv = mkVar(s);
    Exptree* base = nullptr;
    if (!lf.hasTrans) {
        // pure monomial coeff * x^n  -> coeff * n! / s^(n+1)
        BigInt fact(1);
        for (int64_t i = 2; i <= lf.xPow; ++i) fact = fact * BigInt(i);
        Exptree* den = mkFunc(op::POW, {cloneTree(sv), mkNum(lf.xPow + 1)});
        base = mkFunc(op::DIV, {mkNum(Rational(fact)), den});
    } else {
        // F(s) = num(s) / den(s)^k with the power structure preserved
        LapRat r;
        if (lf.transName == op::EXP) {
            LapNumTerm t;
            t.p.a.push_back(Rational(1));
            if (!lf.b.isZero()) {
                // e^b is a constant factor: keep it outside the fraction
                t.c = simplify(mkFunc(op::EXP, {mkNum(lf.b)}));
            }
            r.terms.push_back(t);
            r.den.a.push_back(-lf.a);
            r.den.a.push_back(Rational(1));
            r.k = 1;
        } else {
            // sin/cos/sinh/cosh: F(s) = (u*s + v) / (s^2 +- a^2)
            Rational a = lf.a, b = lf.b;
            bool hyp = (lf.transName == op::SINH || lf.transName == op::COSH);
            bool isSin = (lf.transName == op::SIN || lf.transName == op::SINH);
            Exptree* c1;
            Exptree* c2;
            if (hyp) {
                c1 = simplify(mkFunc(op::COSH, {mkNum(b)}));
                c2 = simplify(mkFunc(op::SINH, {mkNum(b)}));
            } else {
                c1 = simplify(mkFunc(op::COS, {mkNum(b)}));
                c2 = simplify(mkFunc(op::SIN, {mkNum(b)}));
            }
            // isSin: a*cos(b) + s*sin(b) ; else: s*cos(b) - a*sin(b)
            LapNumTerm t1;   // constant part
            LapNumTerm t2;   // s part
            if (isSin) {
                t1.p.a.push_back(a);
                t1.c = c1;
                t2.p.a.push_back(Rational(0));
                t2.p.a.push_back(Rational(1));
                t2.c = c2;
            } else {
                t1.p.a.push_back(-a);
                t1.c = c2;
                t2.p.a.push_back(Rational(0));
                t2.p.a.push_back(Rational(1));
                t2.c = c1;
            }
            r.terms.push_back(t1);
            r.terms.push_back(t2);
            r.den.a.push_back(hyp ? -(a * a) : (a * a));
            r.den.a.push_back(Rational(0));
            r.den.a.push_back(Rational(1));
            r.k = 1;
        }
        // apply x^n: (-1)^n d^n/ds^n F(s)
        for (int64_t i = 0; i < lf.xPow; ++i) lapRatDiff(r);
        if (lf.xPow & 1) {
            // (-1)^n factor applies to the numerator only: negating the whole
            // fraction would print as "-(-24*s^3+24*s)/(...)"
            for (LapNumTerm& t : r.terms) {
                for (Rational& c : t.p.a) c = -c;
            }
        }
        base = lapRatToTree(r, s);
        lapRatFree(r);
    }
    freeTree(sv);
    Exptree* res = base;
    Rational total = lf.coeff;
    if (!total.isOne()) {
        // fold the coefficient into the fraction numerator so that the result
        // prints as "2/(s-3)^2" instead of "2*1/(s-3)^2"
        if (res->t == Exptree::T::Func && res->var == op::DIV && res->child.size() == 2) {
            Exptree* num = res->child[0];
            Exptree* den = res->child[1];
            res->child.clear();
            g_pool().free(res);
            if (isNum(num) && num->num.isOne()) {
                freeTree(num);
                num = mkNum(total);
            } else {
                num = mkFunc(op::MUL, {mkNum(total), num});
            }
            res = mkFunc(op::DIV, {num, den});
        } else {
            res = mkFunc(op::MUL, {mkNum(total), res});
        }
    }
    ok = true;
    return res;
}

Exptree* handleLaplace(const std::vector<Exptree*>& args) {
    if (args.size() != 3) return nullptr;
    if (args[1]->t != Exptree::T::Var || args[2]->t != Exptree::T::Var) return nullptr;
    const std::string x = args[1]->var;
    const std::string s = args[2]->var;
    if (x == s) return nullptr;
    Exptree* work = simplify(expand(cloneTree(args[0])));
    std::vector<Exptree*> terms;
    flattenAddOwned(work, terms);
    std::vector<Exptree*> resultTerms;
    bool allOk = true;
    for (Exptree* t : terms) {
        bool ok = false;
        Exptree* lt = laplaceTerm(t, x, s, ok);
        if (!ok) {
            allOk = false;
            if (lt) freeTree(lt);
            break;
        }
        resultTerms.push_back(lt);
    }
    for (Exptree* t : terms) freeTree(t);
    if (!allOk) {
        for (Exptree* t : resultTerms) freeTree(t);
        return nullptr;
    }
    if (resultTerms.empty()) return mkNum(0);
    Exptree* sum = resultTerms[0];
    for (size_t i = 1; i < resultTerms.size(); ++i) sum = mkFunc(op::ADD, {sum, resultTerms[i]});
    return simplify(sum);
}

Poly pPowIntLocal(Poly b, int64_t e) {
    Poly r;
    r.a.push_back(Rational(1));
    while (e > 0) {
        if (e & 1) r = pMul(r, b);
        e >>= 1;
        if (e) b = pMul(b, b);
    }
    return r;
}

// ------------------------------------------------------------------ ilt

Exptree* handleIlt(const std::vector<Exptree*>& args) {
    if (args.size() != 3) return nullptr;
    if (args[1]->t != Exptree::T::Var || args[2]->t != Exptree::T::Var) return nullptr;
    const std::string s = args[1]->var;
    const std::string x = args[2]->var;
    // the inverse transform of zero is zero
    if (isNum(args[0]) && args[0]->num.isZero()) return mkNum(0);
    RatFun rf;
    if (!toRatFun(args[0], s, rf)) return nullptr;
    rf.num.trim();
    rf.den.trim();
    if (rf.den.isZero() || rf.den.deg() == 0) return nullptr;
    if (rf.num.deg() >= rf.den.deg()) return nullptr;  // require proper rational
    PartialFrac pf;
    if (!partialFractionDecompose(rf.num, rf.den, pf)) return nullptr;
    if (!pf.quotient.isZero()) return nullptr;
    std::vector<Exptree*> outTerms;
    for (const auto& tn : pf.terms) {
        const Poly& n = tn.first;
        const Poly& d = tn.second;
        // decide whether d is a power of a linear factor (possibly repeated root)
        int64_t m = (int64_t)d.deg();
        if (m < 1 || d.a.size() < (size_t)m + 1) return nullptr;
        // d is monic (pMonic in the decomposition) and equals (s + aLin)^m,
        // so the coefficient of s^(m-1) is exactly m*aLin
        Rational aLin = d.a[m - 1] / Rational(m);
        Poly lin;
        lin.a.push_back(aLin);
        lin.a.push_back(Rational(1));
        Poly linPow = pPowIntLocal(lin, m);
        bool isLinPow = linPow.a.size() == d.a.size() && linPow.a == d.a;
        if (isLinPow) {
            // the partial fraction numerator of a linear factor is constant
            if (n.deg() != 0) return nullptr;
            Rational c = n.a.empty() ? Rational(0) : n.a[0];
            if (c.isZero()) continue;
            // L^-1[c/(s+aLin)^m] = c * t^(m-1) * e^(-aLin t) / (m-1)!
            Exptree* xn = mkFunc(op::POW, {mkVar(x), mkNum(m - 1)});
            BigInt fact(1);
            for (int64_t i = 2; i <= m - 1; ++i) fact = fact * BigInt(i);
            Exptree* ex = aLin.isZero()
                              ? mkNum(1)
                              : mkFunc(op::EXP, {mkFunc(op::MUL, {mkNum(-aLin), mkVar(x)})});
            Exptree* term = mkFunc(op::MUL, {mkNum(c), xn, ex});
            if (!fact.isOne()) term = mkFunc(op::DIV, {term, mkNum(Rational(fact))});
            outTerms.push_back(simplify(term));
            continue;
        }
        // factor irreducible quadratic power 1: denominator degree 2, squarefree
        if (d.deg() == 2) {
            // check d squarefree (derivative gcd constant)
            Poly g = pGcd(d, pDeriv(d));
            if (g.deg() != 0) return nullptr;
            Rational b = d.a[1], c = d.a[0];
            Rational aShift = -b / Rational(2);
            Rational w2 = c - b * b / Rational(4);
            if (w2.sgn() <= 0) return nullptr;
            Rational A = n.a.size() > 1 ? n.a[1] : Rational(0);
            Rational B = n.a.empty() ? Rational(0) : n.a[0];
            Rational Bs = B + A * aShift;
            Exptree* xv = mkVar(x);
            Exptree* ex = mkFunc(op::EXP, {mkFunc(op::MUL, {mkNum(aShift), cloneTree(xv)})});
            // w = sqrt(w2) is used twice (cos and sin), so keep one owned copy
            // and clone it for the second use
            Exptree* w = simplify(mkFunc(op::SQRT, {mkNum(w2)}));
            Exptree* wx = mkFunc(op::MUL, {cloneTree(w), cloneTree(xv)});
            Exptree* cosw = mkFunc(op::COS, {wx});
            Exptree* sinw = mkFunc(op::SIN, {mkFunc(op::MUL, {cloneTree(w), cloneTree(xv)})});
            freeTree(w);
            freeTree(xv);
            Exptree* inner = nullptr;
            if (!A.isZero()) {
                inner = mkFunc(op::MUL, {mkNum(A), cosw});
            } else {
                freeTree(cosw);
            }
            if (!Bs.isZero()) {
                // L^-1[1/((s-a)^2+w^2)] = e^(a t) sin(w t)/w, so the sin term
                // carries the coefficient Bs/w (w = sqrt(w2))
                Rational wRat;
                Rational sinCoeff = rationalSqrtExact(w2, wRat) ? Bs / wRat : Bs;
                Exptree* sterm = mkFunc(op::MUL, {mkNum(sinCoeff), sinw});
                if (!rationalSqrtExact(w2, wRat)) {
                    // w is irrational: divide by the symbolic sqrt
                    Exptree* wsym = simplify(mkFunc(op::SQRT, {mkNum(w2)}));
                    sterm = mkFunc(op::DIV, {sterm, wsym});
                }
                inner = inner ? mkFunc(op::ADD, {inner, sterm}) : sterm;
            } else {
                freeTree(sinw);
            }
            if (!inner) { freeTree(ex); continue; }
            Exptree* term = mkFunc(op::MUL, {ex, inner});
            outTerms.push_back(simplify(term));
            continue;
        }
        return nullptr;
    }
    if (outTerms.empty()) return mkNum(0);
    Exptree* sum = outTerms[0];
    for (size_t i = 1; i < outTerms.size(); ++i) sum = mkFunc(op::ADD, {sum, outTerms[i]});
    return simplify(sum);
}

} // namespace

Rational bernoulliNumber(int64_t n) {
    if (n < 0) return Rational(0);
    static std::vector<Rational> B = {Rational(1)};
    while ((int64_t)B.size() <= n) {
        int64_t m = (int64_t)B.size();
        Rational sum(0);
        for (int64_t k = 0; k < m; ++k) {
            sum += Rational(chooseInt(m + 1, k)) * B[(size_t)k];
        }
        B.push_back(-sum / Rational(m + 1));
    }
    return B[(size_t)n];
}

Exptree* simplifyTransformsHook(const std::string& f, const std::vector<Exptree*>& args) {
    Exptree* res = nullptr;
    if (f == op::BERNOULLI && args.size() == 1) {
        int64_t n;
        if (!isIntNum(args[0], n) || n < 0 || n > 200) return nullptr;
        res = mkNum(bernoulliNumber(n));
    } else if (f == op::SUM) {
        res = handleSum(args);
    } else if (f == op::PRODUCT) {
        res = handleProduct(args);
    } else if (f == op::LAPLACE) {
        res = handleLaplace(args);
    } else if (f == op::ILT) {
        res = handleIlt(args);
    }
    if (res) {
        for (Exptree* a : args) freeTree(a);
    }
    return res;
}

} // namespace CAS
