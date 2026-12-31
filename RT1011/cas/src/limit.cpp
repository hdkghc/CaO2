/** @file /src/limit.cpp
 *  @brief Limit evaluation for the CAS module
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
#include <algorithm>
#include <string>
#include <vector>

#include "cas/calculus.hpp"
#include "cas/eval.hpp"
#include "cas/limit.hpp"
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

constexpr int kMaxLHopital = 4;  // differentiation rounds for 0/0 forms

/// infinity marker used for the limit point
Rational pointInf(bool negative) {
    Rational r;
    r.num.setInf();
    if (negative) r.num = -r.num;
    return r;
}

/// does the tree contain the given variable?
bool hasVar(const Exptree* e, const std::string& v) {
    if (!e) return false;
    if (e->t == Exptree::T::Var) return e->var == v;
    for (const Exptree* c : e->child)
        if (hasVar(c, v)) return true;
    return false;
}

/// sign of a rational value: -1, 0 or +1 (NaN counts as 0)
int signOf(const Rational& r) {
    if (r.isNaN()) return 0;
    if (r.isZero()) return 0;
    return r.isNeg() ? -1 : 1;
}

/// split a product into its numeric coefficient and the remaining factors
void splitCoeff(const Exptree* e, Rational& coeff, std::vector<const Exptree*>& rest) {
    coeff = Rational(1);
    if (e->t == Exptree::T::Func && e->var == op::MUL) {
        for (const Exptree* c : e->child) {
            if (c->t == Exptree::T::Num) coeff = coeff * c->num;
            else rest.push_back(c);
        }
        return;
    }
    rest.push_back(e);
}

/// match 1 + a/x (also 1 + a*x^-1 and 1 + a/(x) written as a division)
bool matchOneOverXPlus(const Exptree* e, const std::string& x, Rational& a) {
    if (!e || e->t != Exptree::T::Func) return false;
    // 1 + a/x  written as ADD
    if (e->var == op::ADD && e->child.size() == 2) {
        const Exptree* one = nullptr;
        const Exptree* term = nullptr;
        for (const Exptree* c : e->child) {
            if (isNum(c) && c->num.isOne() && !one) one = c;
            else if (!term) term = c;
        }
        if (!one || !term) return false;
        // term must be a/x
        const Exptree* num = nullptr;
        const Exptree* den = nullptr;
        if (term->t == Exptree::T::Func && term->var == op::DIV && term->child.size() == 2) {
            num = term->child[0];
            den = term->child[1];
        } else if (term->t == Exptree::T::Func && term->var == op::MUL) {
            Rational c;
            std::vector<const Exptree*> rs;
            splitCoeff(term, c, rs);
            if (rs.size() == 1 && rs[0]->t == Exptree::T::Func && rs[0]->var == op::DIV &&
                rs[0]->child.size() == 2) {
                num = rs[0]->child[0];
                den = rs[0]->child[1];
                if (isNum(num)) {
                    a = c * num->num;
                } else {
                    return false;
                }
            } else {
                return false;
            }
        } else {
            return false;
        }
        if (!num || !den) return false;
        if (!isVar(den, x.c_str())) return false;
        if (!isNum(num)) return false;
        a = num->num;
        return true;
    }
    return false;
}

/// the leading coefficient of a polynomial (highest degree)
Rational leadCoeff(const Poly& p) {    size_t d = p.deg();
    if (p.a.size() <= d) return Rational(0);
    return p.a[d];
}

/// value of a polynomial at a rational point
Rational evalPoly(const Poly& p, const Rational& x) {
    Rational acc(0);
    for (size_t i = p.a.size(); i-- > 0;) acc = acc * x + p.a[i];
    return acc;
}

/// sign of a polynomial as x -> +/- infinity
int polySignAtInfinity(const Poly& p, bool positive) {
    size_t d = p.deg();
    if (p.a.size() <= d) return 0;
    Rational lc = p.a[d];
    if (lc.isZero()) return 0;
    // x^d -> +inf for d even; -> sign(x)^d for d odd
    if (d % 2 == 0) return lc.isNeg() ? -1 : 1;
    return positive ? (lc.isNeg() ? -1 : 1) : (lc.isNeg() ? 1 : -1);
}

/// monomial x^k as a fresh tree

/**
 *  @brief Expand p around a: p(x) = (x-a)^m * (c + O(x-a)), m >= 0.
 *  @details Uses the factor theorem: p(a) = 0 implies (x-a) divides p exactly.
 *  @return false when the expansion cannot be completed.
 */
bool expandAround(const Poly& p, const Rational& a, int& m, Rational& c) {
    Poly cur = p;
    cur.trim();
    m = 0;
    for (int guard = 0; guard < 64; ++guard) {
        Rational v = evalPoly(cur, a);
        if (!v.isZero()) {
            c = v;
            return true;
        }
        // divide out (x - a)
        Poly lin;
        lin.a = {-a, Rational(1)};
        Poly quot, rem;
        if (!pDivMod(cur, lin, quot, rem) || !rem.isZero()) return false;
        cur = quot;
        cur.trim();
        if (cur.isZero()) return false;  // zero polynomial
        ++m;
    }
    return false;
}

/**
 *  @brief Limit of a rational function p/q as x -> a (finite a).
 *  @details Both polynomials are expanded around a: p ~ (x-a)^mp * cp and
 *           q ~ (x-a)^mq * cq. Then mp > mq gives 0, mp == mq gives cp/cq and
 *           mp < mq diverges; for an odd power gap the two sides have
 *           opposite signs, so the two-sided limit does not exist (NaN).
 */
bool rationalLimit(const Poly& p, const Poly& q, const Rational& a, LimitDir dir,
                   Rational& out) {
    if (q.isZero()) return false;  // zero denominator polynomial
    int mp = 0, mq = 0;
    Rational cp, cq;
    if (!expandAround(p, a, mp, cp)) return false;
    if (!expandAround(q, a, mq, cq)) return false;
    if (mp > mq) {
        out = Rational(0);
        return true;
    }
    if (mp == mq) {
        if (cq.isZero()) return false;
        out = cp / cq;
        return !out.isNaN();
    }
    // pole: gap = mq - mp > 0
    int gap = mq - mp;
    int baseSign = signOf(cp / cq);
    if (baseSign == 0) return false;
    if (gap % 2 == 0) {
        out = pointInf(baseSign < 0);
        return true;
    }
    // odd gap: the sign flips between the two sides
    if (dir == LimitDir::TwoSided) {
        Rational nan;
        nan.num.setNaN();
        out = nan;
        return true;
    }
    bool negative = (dir == LimitDir::Left) ? (baseSign > 0) : (baseSign < 0);
    out = pointInf(negative);
    return true;
}

/**
 *  @brief Limit of a rational function as x -> +/- infinity.
 *  @details Compares the degrees: smaller numerator degree gives 0, equal
 *           degrees give the ratio of leading coefficients, larger numerator
 *           degree diverges with the sign of the leading term.
 */
bool rationalLimitAtInfinity(const Poly& p, const Poly& q, bool positive, Rational& out) {
    if (q.isZero()) return false;
    size_t dp = p.deg(), dq = q.deg();
    if (dp < dq) {
        out = Rational(0);
        return true;
    }
    if (dp == dq) {
        Rational lp = leadCoeff(p), lq = leadCoeff(q);
        if (lq.isZero()) return false;
        out = lp / lq;
        return !out.isNaN();
    }
    // numerator degree wins: the limit diverges
    Rational r = leadCoeff(p) / leadCoeff(q);
    if (r.isZero()) {
        out = Rational(0);
        return true;
    }
    int s = polySignAtInfinity(p, positive);
    int sq = polySignAtInfinity(q, positive);
    int total = s * sq;
    if (total == 0) return false;
    out = pointInf(total < 0);
    return true;
}

/**
 *  @brief Asymptotic behaviour of exp(g(x)) as x -> +/- infinity.
 *  @details g must be a polynomial; its leading sign decides whether the
 *           exponential grows to infinity or decays to zero.
 */
bool expLimitAtInfinity(const Exptree* g, const std::string& x, bool positive,
                        Rational& out) {
    Poly p;
    if (!toPoly(g, x, p)) return false;
    if (p.isZero()) {
        out = Rational(1);
        return true;
    }
    size_t d = p.deg();
    if (p.a.size() <= d) return false;
    int s = polySignAtInfinity(p, positive);
    if (s == 0) return false;
    if (s > 0) {
        out = pointInf(false);
        return true;
    }
    out = Rational(0);
    return true;
}

/// limit of a pure power x^k as x -> +/- infinity
bool powerLimitAtInfinity(const Rational& k, bool positive, Rational& out) {
    if (k.isZero()) {
        out = Rational(1);
        return true;
    }
    // x^k -> +/-inf depending on the sign of k and the parity of the exponent
    Rational kabs = k;
    bool oddDen = !k.den.isOne();
    if (oddDen) {
        // fractional exponent: sign follows the direction of approach
        out = pointInf(false);
        return true;
    }
    int64_t e = k.num.toInt64();
    bool negativeResult = (e < 0);
    if (e % 2 == 0) negativeResult = false;  // even power is always positive
    else if (!positive) negativeResult = !negativeResult;  // x -> -inf flips sign
    if (negativeResult) out = pointInf(true);
    else out = pointInf(false);
    return true;
}

/// does the tree contain an infinite or NaN numeric leaf?
bool hasInfOrNaN(const Exptree* e) {
    if (!e) return false;
    if (e->t == Exptree::T::Num) return e->num.isInf() || e->num.isNaN();
    for (const Exptree* c : e->child)
        if (hasInfOrNaN(c)) return true;
    return false;
}

/// substitute x -> a and simplify; returns nullptr when the value is not finite
Exptree* evalAt(const Exptree* f, const std::string& x, const Rational& a) {
    // substVar clones the replacement, so the temporary must be released
    Exptree* repl = mkNum(a);
    Exptree* at = simplify(substVar(f, x, repl));
    freeTree(repl);
    if (!at) return nullptr;
    if (at->t == Exptree::T::Num) {
        if (at->num.isNaN()) {
            freeTree(at);
            return nullptr;
        }
        return at;
    }
    // a non-numeric result may still be a constant (no variable left)
    if (hasVar(at, x) || hasInfOrNaN(at)) {
        freeTree(at);
        return nullptr;
    }
    return at;
}

/// evaluate f at a, using rational-function logic when possible
Exptree* limitFinitePoint(Exptree* f, const std::string& x, const Rational& a,
                          LimitDir dir, int depth) {
    // 1) rational function in x: exact polynomial analysis
    {
        Exptree* num = nullptr;
        Exptree* den = nullptr;
        const Exptree* cur = f;
        if (cur->t == Exptree::T::Func && cur->var == op::DIV && cur->child.size() == 2) {
            num = cloneTree(cur->child[0]);
            den = cloneTree(cur->child[1]);
        } else {
            Rational coeff;
            std::vector<const Exptree*> rest;
            splitCoeff(f, coeff, rest);
            if (rest.size() == 1 && rest[0]->t == Exptree::T::Func &&
                rest[0]->var == op::DIV && rest[0]->child.size() == 2) {
                num = cloneTree(rest[0]->child[0]);
                den = cloneTree(rest[0]->child[1]);
            }
        }
        if (num && den) {
            Poly p, q;
            bool pOk = toPoly(num, x, p);
            bool qOk = toPoly(den, x, q);
            freeTree(num);
            freeTree(den);
            if (pOk && qOk) {
                Rational v;
                if (rationalLimit(p, q, a, dir, v)) return mkNum(v);
            }
        }
    }
    // 2) plain substitution (continuous functions)
    {
        Exptree* at = evalAt(f, x, a);
        if (at) return at;
    }
    // 3) one-sided sign analysis for powers and logarithms
    if (dir != LimitDir::TwoSided) {
        Rational dummy;
        // f = g^k with g(a) = 0 -> sign depends on the approach side
        if (f->t == Exptree::T::Func && f->var == op::POW && f->child.size() == 2) {
            Poly gp;
            if (toPoly(f->child[0], x, gp) && gp.a.size() >= 1) {
                Rational ga = evalPoly(gp, a);
                if (ga.isZero() && isNum(f->child[1])) {
                    const Rational& k = f->child[1]->num;
                    if (k.den.isOne() && !k.num.isZero()) {
                        int64_t e = k.num.toInt64();
                        int slope = 0;  // sign of g'(a)
                        Poly dp = pDeriv(gp);
                        Rational ga2 = evalPoly(dp, a);
                        slope = signOf(ga2);
                        if (slope != 0) {
                            bool negative = (e % 2 == 0) ? false : (slope > 0);
                            if (dir == LimitDir::Left) negative = !negative;
                            Rational r = pointInf(negative);
                            if (e < 0) r = pointInf(false);
                            return mkNum(r);
                        }
                    }
                }
            }
        }
        // f = ln(g) with g(a) = 0 -> -inf from the right
        if (f->t == Exptree::T::Func && f->var == op::LN && f->child.size() == 1) {
            Poly gp;
            if (toPoly(f->child[0], x, gp)) {
                Rational ga = evalPoly(gp, a);
                if (ga.isZero() && dir == LimitDir::Right) {
                    // g -> 0+ means ln(g) -> -inf
                    return mkNum(pointInf(true));
                }
            }
        }
    }
    // 4) L'Hopital: differentiate the quotient and retry
    if (depth < kMaxLHopital && f->t == Exptree::T::Func && f->var == op::DIV &&
        f->child.size() == 2) {
        Exptree* num = differentiate(cloneTree(f->child[0]), x);
        Exptree* den = differentiate(cloneTree(f->child[1]), x);
        if (num && den) {
            Exptree* q = mkFunc(op::DIV, {num, den});
            Exptree* r = limitFinitePoint(q, x, a, dir, depth + 1);
            freeTree(q);
            if (r) return r;
        } else {
            if (num) freeTree(num);
            if (den) freeTree(den);
        }
    }
    return nullptr;
}

/// limit as x -> +/- infinity
Exptree* limitAtInfinity(Exptree* f, const std::string& x, bool positive) {
    // rational function
    {
        Exptree* num = nullptr;
        Exptree* den = nullptr;
        Rational coeff(1);
        std::vector<const Exptree*> rest;
        splitCoeff(f, coeff, rest);
        if (rest.size() == 1 && rest[0]->t == Exptree::T::Func &&
            rest[0]->var == op::DIV && rest[0]->child.size() == 2) {
            num = cloneTree(rest[0]->child[0]);
            den = cloneTree(rest[0]->child[1]);
        } else if (f->t == Exptree::T::Func && f->var == op::DIV &&
                   f->child.size() == 2) {
            num = cloneTree(f->child[0]);
            den = cloneTree(f->child[1]);
        }
        if (num && den) {
            Poly p, q;
            bool pOk = toPoly(num, x, p);
            bool qOk = toPoly(den, x, q);
            freeTree(num);
            freeTree(den);
            if (pOk && qOk) {
                Rational v;
                if (rationalLimitAtInfinity(p, q, positive, v)) return mkNum(v);
            }
        }
    }
    // exponential of a polynomial
    if (f->t == Exptree::T::Func && f->var == op::EXP && f->child.size() == 1) {
        Rational v;
        if (expLimitAtInfinity(f->child[0], x, positive, v)) return mkNum(v);
    }
    // pure power x^k (possibly with a numeric factor)
    {
        Rational coeff;
        std::vector<const Exptree*> rest;
        splitCoeff(f, coeff, rest);
        if (rest.size() == 1) {
            const Exptree* base = rest[0];
            if (base->t == Exptree::T::Var && base->var == x && coeff.isOne()) {
                Rational v;
                if (powerLimitAtInfinity(Rational(1), positive, v)) return mkNum(v);
            }
            if (base->t == Exptree::T::Func && base->var == op::POW &&
                base->child.size() == 2 && base->child[0]->t == Exptree::T::Var &&
                base->child[0]->var == x && isNum(base->child[1])) {
                Rational v;
                if (powerLimitAtInfinity(base->child[1]->num, positive, v)) {
                    if (coeff.isNeg()) v = -v;
                    return mkNum(v);
                }
            }
        }
    }
    // exp(k*x) where k is a rational constant
    if (f->t == Exptree::T::Func && f->var == op::EXP && f->child.size() == 1) {
        const Exptree* g = f->child[0];
        Rational k;
        bool linear = false;
        if (g->t == Exptree::T::Var && g->var == x) {
            k = Rational(1);
            linear = true;
        } else if (g->t == Exptree::T::Func && g->var == op::MUL) {
            Rational c;
            std::vector<const Exptree*> rs;
            splitCoeff(g, c, rs);
            if (rs.size() == 1 && rs[0]->t == Exptree::T::Var && rs[0]->var == x) {
                k = c;
                linear = true;
            }
        }
        if (linear) {
            if (k.isZero()) return mkNum(1);
            Rational v;
            if (expLimitAtInfinity(mkFunc(op::MUL, {mkNum(k), mkVar(x)}), x, positive, v))
                return mkNum(v);
        }
    }
    // logarithm of a polynomial: ln(g) -> +/-inf following the sign of g
    if (f->t == Exptree::T::Func && f->var == op::LN && f->child.size() == 1) {
        Poly p;
        if (toPoly(f->child[0], x, p) && !p.isZero()) {
            int s = polySignAtInfinity(p, positive);
            if (s != 0) {
                // ln(g) grows without bound; the sign of g decides the direction
                return mkNum(pointInf(s < 0));
            }
        }
    }
    // classic e-limit: (1 + a/x)^(b*x) -> e^(a*b) as x -> +-inf
    if (f->t == Exptree::T::Func && f->var == op::POW && f->child.size() == 2) {
        const Exptree* base = f->child[0];
        const Exptree* expo = f->child[1];
        // the exponent must be b*x with a rational b
        Rational b;
        bool bOk = false;
        if (expo->t == Exptree::T::Var && expo->var == x) {
            b = Rational(1);
            bOk = true;
        } else if (expo->t == Exptree::T::Func && expo->var == op::MUL) {
            Rational c;
            std::vector<const Exptree*> rs;
            splitCoeff(expo, c, rs);
            if (rs.size() == 1 && rs[0]->t == Exptree::T::Var && rs[0]->var == x) {
                b = c;
                bOk = true;
            }
        }
        if (bOk) {
            // base must be 1 + a/x
            Rational a;
            if (matchOneOverXPlus(base, x, a)) {
                // e^(a*b); exp(1) folds to the symbol e during simplification
                Rational ab = a * b;
                if (ab.isZero()) return mkNum(1);
                return simplify(mkFunc(op::EXP, {mkNum(ab)}));
            }
        }
    }
    return nullptr;
}

} // namespace

Exptree* computeLimit(Exptree* f, const std::string& var, const Rational& a,
                       LimitDir dir) {
    if (!f) return nullptr;
    // the expression must actually depend on the variable; otherwise the
    // limit call stays symbolic (a bare constant is not a limit problem).
    // The check runs on the original shape: x/x depends on x even though
    // its simplified value 1 does not.
    if (!hasVar(f, var)) return nullptr;
    if (a.isInf()) {
        bool positive = !a.num.isNeg();
        Exptree* r = limitAtInfinity(f, var, positive);
        if (r) {
            freeTree(f);
            return r;
        }
        return nullptr;
    }
    Exptree* r = limitFinitePoint(f, var, a, dir, 0);
    if (r) {
        freeTree(f);
        return r;
    }
    return nullptr;
}

Exptree* simplifyLimitHook(const std::vector<Exptree*>& args) {
    // lim(f, x, a) or lim(f, x, a, dir); the arguments arrive unsimplified
    if (args.size() < 3 || args.size() > 4) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    const std::string x = args[1]->var;

    Rational point;
    if (isNum(args[2])) {
        point = args[2]->num;
    } else if (args[2]->t == Exptree::T::Var) {
        const std::string& n = args[2]->var;
        if (n == "inf") point = pointInf(false);
        else if (n == "-inf") point = pointInf(true);
        else return nullptr;
    } else {
        return nullptr;
    }

    LimitDir dir = LimitDir::TwoSided;
    if (args.size() == 4) {
        const Exptree* d = args[3];
        std::string ds;
        if (d->t == Exptree::T::Var) ds = d->var;
        else if (isNum(d) && d->num.isInt()) {
            ds = (d->num.num.sgn() > 0) ? "+" : "-";
        } else if (d->t == Exptree::T::Func && (d->var == op::ADD || d->var == op::SUB) &&
                   d->child.size() == 2) {
            // "+x" / "-x" style direction markers
            if (d->child[0]->t == Exptree::T::Num && d->child[0]->num.isOne() &&
                d->child[1]->t == Exptree::T::Var) {
                ds = (d->var == op::ADD) ? "+" : "-";
            }
        } else {
            return nullptr;
        }
        if (ds == "+" || ds == "plus" || ds == "right") dir = LimitDir::Right;
        else if (ds == "-" || ds == "minus" || ds == "left") dir = LimitDir::Left;
        else return nullptr;
    }

    // the integrand keeps its original shape so that x/x still shows its
    // dependence on the limit variable
    Exptree* f = cloneTree(args[0]);
    Exptree* r = computeLimit(f, x, point, dir);
    if (!r) {
        freeTree(f);
        return nullptr;  // keep lim(...) symbolic
    }
    for (Exptree* a : args) freeTree(a);
    return r;
}

} // namespace CAS
