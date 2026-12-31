/** @file /src/calculus.cpp
 *  @brief Differentiation and symbolic integration implementation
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
#include "cas/calculus.hpp"


#include <utility>
#include <vector>

#include "cas/expand.hpp"
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

// ---------------------------------------------------------------------------
// differentiation
// ---------------------------------------------------------------------------

/// recursive worker: does NOT consume e (read-only); callers clone children
Exptree* diffRec(Exptree* e, const std::string& x) {
    if (!e) return nullptr;
    if (e->t == Exptree::T::Num) return mkNum(0);
    if (e->t == Exptree::T::Var) return mkNum(e->var == x ? 1 : 0);

    const std::string f = e->var;
    if (f == op::ADD || f == op::SUB) {
        return mkFunc(f, {differentiate(cloneTree(e->child[0]), x),
                          differentiate(cloneTree(e->child[1]), x)});
    }
    if (f == op::NEG) {
        return mkFunc(op::NEG, {differentiate(cloneTree(e->child[0]), x)});
    }
    if (f == op::MUL) {
        Exptree* sum = nullptr;
        for (size_t i = 0; i < e->child.size(); ++i) {
            Exptree* term = nullptr;
            for (size_t j = 0; j < e->child.size(); ++j) {
                Exptree* fc = (i == j) ? differentiate(cloneTree(e->child[j]), x)
                                       : cloneTree(e->child[j]);
                term = term ? mkFunc(op::MUL, {term, fc}) : fc;
            }
            sum = sum ? mkFunc(op::ADD, {sum, term}) : term;
        }
        return simplify(sum);
    }
    if (f == op::DIV) {
        Exptree* u = e->child[0];
        Exptree* v = e->child[1];
        // (u/v)' = (u'v - uv') / v^2
        Exptree* n = mkFunc(op::SUB, {mkFunc(op::MUL, {differentiate(cloneTree(u), x), cloneTree(v)}),
                                      mkFunc(op::MUL, {cloneTree(u), differentiate(cloneTree(v), x)})});
        Exptree* d = mkFunc(op::POW, {cloneTree(v), mkNum(2)});
        return simplify(mkFunc(op::DIV, {n, d}));
    }
    if (f == op::POW) {
        Exptree* b = e->child[0];
        Exptree* ex = e->child[1];
        if (isNum(ex) && ex->num.isInt()) {
            Rational nm1 = ex->num - Rational(1);
            return simplify(mkFunc(op::MUL, {
                mkNum(ex->num),
                mkFunc(op::POW, {cloneTree(b), mkNum(nm1)}),
                differentiate(cloneTree(b), x),
            }));
        }
        if (isVar(b, "e")) {
            return simplify(mkFunc(op::MUL, {cloneTree(e), differentiate(cloneTree(ex), x)}));
        }
        // general: f^g * (g' ln f + g f'/f)
        return simplify(mkFunc(op::MUL, {
            cloneTree(e),
            mkFunc(op::ADD, {
                mkFunc(op::MUL, {differentiate(cloneTree(ex), x), mkFunc(op::LN, {cloneTree(b)})}),
                mkFunc(op::MUL, {cloneTree(ex),
                                 mkFunc(op::DIV, {differentiate(cloneTree(b), x), cloneTree(b)})}),
            }),
        }));
    }
    if (f == op::EXP) {
        return simplify(mkFunc(op::MUL, {cloneTree(e), differentiate(cloneTree(e->child[0]), x)}));
    }

    // elementary chain-rule table: d/dx f(u) = table'(u) * u'
    Exptree* u = e->child[0];
    Exptree* inner = differentiate(cloneTree(u), x);
    Exptree* outer;
    if (f == op::SIN) outer = mkFunc(op::COS, {cloneTree(u)});
    else if (f == op::COS) outer = mkFunc(op::NEG, {mkFunc(op::SIN, {cloneTree(u)})});
    else if (f == op::TAN)
        outer = mkFunc(op::ADD, {mkNum(1), mkFunc(op::POW, {mkFunc(op::TAN, {cloneTree(u)}), mkNum(2)})});
    else if (f == op::LN) outer = mkFunc(op::DIV, {mkNum(1), cloneTree(u)});
    else if (f == op::SQRT)
        outer = mkFunc(op::DIV, {mkNum(1), mkFunc(op::MUL, {mkNum(2), mkFunc(op::SQRT, {cloneTree(u)})})});
    else if (f == op::ATAN)
        outer = mkFunc(op::DIV, {mkNum(1), mkFunc(op::ADD, {mkNum(1), mkFunc(op::POW, {cloneTree(u), mkNum(2)})})});
    else if (f == op::SINH) outer = mkFunc(op::COSH, {cloneTree(u)});
    else if (f == op::COSH) outer = mkFunc(op::SINH, {cloneTree(u)});
    else if (f == op::TANH) {
        Exptree* t = mkFunc(op::TANH, {cloneTree(u)});
        outer = mkFunc(op::SUB, {mkNum(1), mkFunc(op::POW, {t, mkNum(2)})});
    } else if (f == op::ASIN) {
        Exptree* inner = mkFunc(op::SUB, {mkNum(1), mkFunc(op::POW, {cloneTree(u), mkNum(2)})});
        outer = mkFunc(op::DIV, {mkNum(1), mkFunc(op::SQRT, {inner})});
    } else if (f == op::ACOS) {
        Exptree* inner = mkFunc(op::SUB, {mkNum(1), mkFunc(op::POW, {cloneTree(u), mkNum(2)})});
        outer = mkFunc(op::NEG, {mkFunc(op::DIV, {mkNum(1), mkFunc(op::SQRT, {inner})})});
    } else if (f == op::ASINH) {
        Exptree* inner = mkFunc(op::ADD, {mkNum(1), mkFunc(op::POW, {cloneTree(u), mkNum(2)})});
        outer = mkFunc(op::DIV, {mkNum(1), mkFunc(op::SQRT, {inner})});
    } else if (f == op::ACOSH) {
        Exptree* inner = mkFunc(op::SUB, {mkFunc(op::POW, {cloneTree(u), mkNum(2)}), mkNum(1)});
        outer = mkFunc(op::DIV, {mkNum(1), mkFunc(op::SQRT, {inner})});
    } else if (f == op::ATANH) {
        Exptree* inner = mkFunc(op::SUB, {mkNum(1), mkFunc(op::POW, {cloneTree(u), mkNum(2)})});
        outer = mkFunc(op::DIV, {mkNum(1), inner});
    } else if (f == op::SEC) {
        outer = mkFunc(op::MUL, {mkFunc(op::SEC, {cloneTree(u)}), mkFunc(op::TAN, {cloneTree(u)})});
    } else if (f == op::CSC) {
        outer = mkFunc(op::NEG, {mkFunc(op::MUL, {mkFunc(op::CSC, {cloneTree(u)}), mkFunc(op::COT, {cloneTree(u)})})});
    } else if (f == op::COT) {
        Exptree* t = mkFunc(op::COT, {cloneTree(u)});
        outer = mkFunc(op::NEG, {mkFunc(op::ADD, {mkNum(1), mkFunc(op::POW, {t, mkNum(2)})})});
    } else return mkNum(0);  // unknown function: treat as constant
    return simplify(mkFunc(op::MUL, {outer, inner}));
}

/// public entry: computes the derivative and releases the input tree
Exptree* differentiate(Exptree* e, const std::string& x) {
    Exptree* d = diffRec(e, x);
    freeTree(e);
    return d;
}

// ---------------------------------------------------------------------------
// integration
// ---------------------------------------------------------------------------

namespace {

/// try to match inner expression a*x+b; a,b rational -> true
bool matchLinear(const Exptree* u, const std::string& x, Rational& a, Rational& b) {
    Poly p;
    if (!toPoly(u, x, p)) return false;
    if (p.deg() > 1) return false;
    a = p.a.size() >= 2 ? p.a[1] : Rational(0);
    b = !p.a.empty() ? p.a[0] : Rational(0);
    return !a.isZero();
}

/// integral of f(u) where u = a*x+b, expressed in x; nullptr if unknown
Exptree* intTableLinear(const std::string& f, Exptree* u, const Rational& a, const std::string& x) {
    (void)x;  // u already carries the full linear argument
    Rational k = Rational(1) / a;
    if (f == op::SIN) return mkFunc(op::MUL, {mkNum(-k), mkFunc(op::COS, {u})});
    if (f == op::COS) return mkFunc(op::MUL, {mkNum(k), mkFunc(op::SIN, {u})});
    if (f == op::EXP) return mkFunc(op::MUL, {mkNum(k), mkFunc(op::EXP, {u})});
    if (f == op::TAN)
        return mkFunc(op::MUL, {mkNum(-k), mkFunc(op::LN, {mkFunc(op::ABS, {mkFunc(op::COS, {u})})})});
    if (f == op::SQRT) return mkFunc(op::MUL, {mkNum(Rational(2) * k), mkFunc(op::SQRT, {u})});
    if (f == op::LN) {
        Exptree* lu = mkFunc(op::LN, {cloneTree(u)});
        Exptree* res = mkFunc(op::SUB, {mkFunc(op::MUL, {cloneTree(u), lu}), cloneTree(u)});
        return mkFunc(op::MUL, {mkNum(k), res});
    }
    if (f == op::SINH) return mkFunc(op::MUL, {mkNum(k), mkFunc(op::COSH, {u})});
    if (f == op::COSH) return mkFunc(op::MUL, {mkNum(k), mkFunc(op::SINH, {u})});
    if (f == op::TANH)
        return mkFunc(op::MUL, {mkNum(k), mkFunc(op::LN, {mkFunc(op::COSH, {u})})});
    return nullptr;
}

/// integral of u^n for linear u; handles n == -1 via ln
Exptree* intPowLinear(const Rational& n, Exptree* u, const Rational& a) {
    if (n == Rational(-1)) {
        return mkFunc(op::MUL, {mkNum(Rational(1) / a), mkFunc(op::LN, {mkFunc(op::ABS, {u})})});
    }
    Rational np1 = n + Rational(1);
    Exptree* up = mkFunc(op::POW, {u, mkNum(np1)});
    return mkFunc(op::MUL, {mkNum(Rational(1) / (a * np1)), up});
}

/// integral of sin^n(linear) or cos^n(linear); n >= 1
Exptree* intTrigPower(bool isSin, int64_t n, const Exptree* u, const Rational& a) {
    if (n <= 0 || n > 60) return nullptr;
    Rational invA = Rational(1) / a;
    if (n == 1) {
        Exptree* r = isSin ? mkFunc(op::NEG, {mkFunc(op::COS, {cloneTree(u)})})
                           : mkFunc(op::SIN, {cloneTree(u)});
        return mkFunc(op::MUL, {mkNum(invA), r});
    }
    if (n == 2) {
        // sin^2 -> u/2 - sin(2u)/4 ; cos^2 -> u/2 + sin(2u)/4
        Exptree* uu = cloneTree(u);
        Exptree* linear = mkNum(invA);
        Exptree* t1 = mkFunc(op::MUL, {cloneTree(uu), mkNum(Rational(1, 2))});
        Exptree* twoU = mkFunc(op::MUL, {mkNum(2), cloneTree(uu)});
        Exptree* s2 = mkFunc(op::MUL, {mkNum(Rational(1, 4)), mkFunc(op::SIN, {twoU})});
        Exptree* body = isSin ? mkFunc(op::SUB, {t1, s2}) : mkFunc(op::ADD, {t1, s2});
        freeTree(uu);
        return mkFunc(op::MUL, {linear, body});
    }
    // reduction: I_n = sgn * sin^{n-1} cos / n + (n-1)/n I_{n-2}
    Exptree* inner = intTrigPower(isSin, n - 2, u, a);
    if (!inner) return nullptr;
    Exptree* factor = mkFunc(op::MUL, {
        mkNum(Rational(n - 1, n)), inner});
    Exptree* uu = cloneTree(u);
    Exptree* pu = mkFunc(op::POW, {uu, mkNum(n - 1)});
    Exptree* other = isSin ? mkFunc(op::COS, {cloneTree(u)}) : mkFunc(op::SIN, {cloneTree(u)});
    Exptree* bound = mkFunc(op::MUL, {mkNum(Rational(1) / (Rational(n) * a)), pu, other});
    return isSin ? mkFunc(op::ADD, {factor, mkFunc(op::NEG, {bound})})
                 : mkFunc(op::ADD, {factor, bound});
}

// forward declarations: whole-expression / per-term integration
Exptree* integrateTerm(const Exptree* t, const std::string& x);
Exptree* integrateWhole(Exptree* e, const std::string& x);

/**
 *  @brief Integrate the rational function num(x)/den(x).
 *  @details Polynomial division + partial fractions (simple and repeated
 *           rational roots) + special cases for irreducible quadratics
 *           of the shape x^2 + c (atan / ln forms). Returns nullptr when
 *           the denominator cannot be handled.
 */
Exptree* integrateRationalPoly(Poly num, Poly den, const std::string& x) {
    den.trim();
    if (den.isZero()) return nullptr;

    // 1) polynomial division
    Poly q, r;
    if (!pDivMod(num, den, q, r)) return nullptr;
    Exptree* sum = nullptr;
    auto addTerm = [&](Exptree* t) { sum = sum ? mkFunc(op::ADD, {sum, t}) : t; };

    if (!q.isZero()) {
        Exptree* qArg = fromPoly(q, x);
        Exptree* qi = integrateTerm(qArg, x);
        freeTree(qArg);
        if (!qi) return nullptr;
        addTerm(qi);
    }

    // 2) split den = x^k * rest
    size_t k = 0;
    while (k < den.a.size() && den.a[k].isZero()) k++;
    Poly rest;
    rest.a.assign(den.a.begin() + k, den.a.end());
    rest.trim();

    // integrate r / x^k (numerator of this piece is r adjusted below)
    // overall: r/den = (r/rest) / x^k handled by splitting numerator? Not directly.
    // Instead decompose r / (x^k * rest) directly via partial fractions below.

    // 3) factor rest into linear factors over Q (with multiplicity)
    //    plus irreducible quadratic factors (disc < 0, multiplicity 1)
    std::vector<std::pair<Rational, int64_t>> factors;  // (root, multiplicity)
    struct QuadFactor {
        Rational a2, b1, c0;  // a2*x^2 + b1*x + c0, a2 != 0, discriminant < 0
        int64_t m;
    };
    std::vector<QuadFactor> quads;
    Poly remaining = rest;
    while (remaining.deg() > 0) {
        if (remaining.deg() == 2) {
            Rational a2 = remaining.a[2];
            Rational p = remaining.a[1] / a2;
            Rational q = remaining.a[0] / a2;
            Rational disc = p * p - Rational(4) * q;
            if (disc.sgn() < 0) {
                quads.push_back({a2, remaining.a[1], remaining.a[0], 1});
                remaining.a.clear();
                break;
            }
        }
        // rational root candidates from primitive integer coefficients
        std::vector<BigInt> dint;
        BigInt scale;
        if (!toPrimitive(remaining, dint, scale)) return nullptr;
        BigInt a0 = dint.front();
        BigInt an = dint.back();
        if (a0.isZero() || an.isZero()) return nullptr;
        bool found = false;
        for (const BigInt& p : BigInt::divisors(a0.abs())) {
            for (const BigInt& qq : BigInt::divisors(an.abs())) {
                for (int sgn = 1; sgn >= -1; sgn -= 2) {
                    Rational root(sgn > 0 ? p : BigInt() - p, qq);
                    Poly lin;
                    lin.a.push_back(-root);
                    lin.a.push_back(Rational(1));
                    Poly tq, tr;
                    if (!pDivMod(remaining, lin, tq, tr)) return nullptr;
                    if (tr.isZero()) {
                        // accumulate multiplicity
                        int64_t mult = 1;
                        for (;;) {
                            Poly tq2, tr2;
                            if (!pDivMod(tq, lin, tq2, tr2) || !tr2.isZero()) break;
                            tq = tq2;
                            mult++;
                        }
                        factors.push_back({root, mult});
                        remaining = tq;
                        found = true;
                        break;
                    }
                }
                if (found) break;
            }
            if (found) break;
        }
        if (!found) return nullptr;  // unfactorable remainder: bail out
    }

    // 4) partial fractions over the factored denominator:
    //    A/(x-r)^m for linear poles, (B x + C)/Q^m for quadratic poles,
    //    A/x^m for the pole at the origin
    struct Unknown {
        bool isQuad = false;
        Rational root;   // linear pole root (0 = pole at origin)
        Rational a2, b1, c0;  // quadratic pole poly a2*x^2 + b1*x + c0
        int64_t m;
        int part;        // quad: 0 -> B (x coeff), 1 -> C (const coeff)
        Rational coeff;
    };
    std::vector<Unknown> unk;
    for (auto& f2 : factors)
        for (int64_t m = 1; m <= f2.second; ++m)
            unk.push_back({false, f2.first, Rational(0), Rational(0), Rational(0), m, 0, Rational(0)});
    for (size_t i = 1; i <= k; ++i)
        unk.push_back({false, Rational(0), Rational(0), Rational(0), Rational(0), (int64_t)i, 0, Rational(0)});
    for (auto& qf : quads)
        for (int pt = 0; pt < 2; ++pt)
            unk.push_back({true, Rational(0), qf.a2, qf.b1, qf.c0, 1, pt, Rational(0)});

    if (!r.isZero() || !unk.empty()) {
        // coefficient matching: r(x) = sum_i coeff_i * basis_i(x),
        // basis = den / ((x - root)^m)  or  den / quad^m
        size_t nUnknown = unk.size();
        size_t maxDeg = den.deg();
        if (r.deg() > maxDeg) return nullptr;
        std::vector<std::vector<Rational>> M(maxDeg, std::vector<Rational>(nUnknown, Rational(0)));
        std::vector<Rational> rhs(maxDeg, Rational(0));
        for (size_t i = 0; i < nUnknown; ++i) {
            Poly basis = den;
            if (unk[i].isQuad) {
                Poly quad;
                quad.a.push_back(unk[i].c0);
                quad.a.push_back(unk[i].b1);
                quad.a.push_back(unk[i].a2);
                quad.trim();
                Poly tq, tr;
                if (!pDivMod(basis, quad, tq, tr) || !tr.isZero()) return nullptr;
                basis = tq;
                if (unk[i].part == 0) {
                    // B term basis: x * (den / quad^m)
                    basis.a.insert(basis.a.begin(), Rational(0));
                }
            } else if (unk[i].root.isZero()) {
                // remove x^m factor
                Poly tmp;
                tmp.a.assign(basis.a.begin() + unk[i].m, basis.a.end());
                tmp.trim();
                basis = tmp;
            } else {
                Poly lin;
                lin.a.push_back(-unk[i].root);
                lin.a.push_back(Rational(1));
                Poly tmp;
                for (int64_t mm = 0; mm < unk[i].m; ++mm) {
                    Poly tq, tr;
                    if (!pDivMod(basis, lin, tq, tr) || !tr.isZero()) return nullptr;
                    basis = tq;
                }
            }
            for (size_t d = 0; d < basis.a.size() && d < maxDeg; ++d) M[d][i] = basis.a[d];
        }
        for (size_t d = 0; d < r.a.size() && d < maxDeg; ++d) rhs[d] = r.a[d];
        std::vector<Rational> sol = solveLinearSystem(M, rhs);
        if (sol.empty()) return nullptr;
        for (size_t i = 0; i < nUnknown; ++i) unk[i].coeff = sol[i];

        // emit antiderivative terms
        // quadratics first: collect (B, C) per quad pole
        for (const auto& qf : quads) {
            Rational B(0), C(0);
            for (const Unknown& u : unk) {
                if (!u.isQuad || u.m != qf.m) continue;
                if (u.a2 != qf.a2 || u.b1 != qf.b1 || u.c0 != qf.c0) continue;
                if (u.part == 0) B = u.coeff;
                else C = u.coeff;
            }
            if (B.isZero() && C.isZero()) continue;
            // (B x + C) = alpha * Q' + beta,  Q' = 2*a2*x + b1
            Rational alpha = B / (Rational(2) * qf.a2);
            Rational beta = C - alpha * qf.b1;
            if (!alpha.isZero())
                addTerm(mkFunc(op::MUL, {mkNum(alpha),
                    mkFunc(op::LN, {mkFunc(op::ADD,
                        {mkFunc(op::POW, {mkVar(x), mkNum(2)}),
                         mkFunc(op::MUL, {mkNum(qf.b1 / qf.a2), mkVar(x)}),
                         mkNum(qf.c0 / qf.a2)})})}));
            if (!beta.isZero()) {
                // complete the square: Q = a2*((x + h)^2 + gamma)
                Rational h = qf.b1 / (Rational(2) * qf.a2);
                Rational gamma = qf.c0 / qf.a2 - h * h;
                // beta * atan((x+h)/sqrt(gamma)) / (a2 * sqrt(gamma))
                Exptree* sc = mkFunc(op::SQRT, {mkNum(gamma)});
                Exptree* at = mkFunc(op::ATAN, {mkFunc(op::DIV,
                    {mkFunc(op::SUB, {mkVar(x), mkNum(-h)}), cloneTree(sc)})});
                addTerm(mkFunc(op::MUL, {mkNum(beta / qf.a2),
                                         mkFunc(op::MUL, {mkFunc(op::DIV, {mkNum(1), sc}), at})}));
            }
        }
        for (const Unknown& u : unk) {
            if (u.isQuad || u.coeff.isZero()) continue;
            Exptree* term;
            if (u.m == 1) {
                Exptree* arg = u.root.isZero() ? mkVar(x)
                    : mkFunc(op::SUB, {mkVar(x), mkNum(u.root)});
                term = mkFunc(op::MUL, {mkNum(u.coeff), mkFunc(op::LN, {mkFunc(op::ABS, {arg})})});
            } else {
                // A * (x - r)^{-(m-1)} / (-(m-1))
                Rational c = u.coeff / Rational(-(u.m - 1));
                Exptree* base = u.root.isZero() ? mkVar(x)
                    : mkFunc(op::SUB, {mkVar(x), mkNum(u.root)});
                Exptree* pw = mkFunc(op::POW, {base, mkNum(-(u.m - 1))});
                term = mkFunc(op::MUL, {mkNum(c), pw});
            }
            addTerm(term);
        }
    }

    if (!sum) return nullptr;
    return simplify(sum);
}

/**
 *  @brief Integrate one additive term. Does NOT consume the input;
 *         caller keeps ownership of t (and all its subnodes).
 */
Exptree* integrateTerm(const Exptree* t, const std::string& x) {
    // 1) pure number
    if (isNum(t)) return mkFunc(op::MUL, {t->num.isZero() ? mkNum(0) : mkNum(t->num), mkVar(x)});

    // 2) f(linear) with known table entry
    if (t->t == Exptree::T::Func && t->child.size() == 1) {
        Rational a, b;
        if (matchLinear(t->child[0], x, a, b)) {
            Exptree* res = intTableLinear(t->var, cloneTree(t->child[0]), a, x);
            if (res) return res;
        }
        return nullptr;
    }

    // 2b) sin^n(linear) / cos^n(linear)
    if (t->t == Exptree::T::Func && t->var == op::POW && t->child.size() == 2 &&
        isNum(t->child[1]) && t->child[1]->num.isInt() && !t->child[1]->num.isNeg() &&
        t->child[0]->t == Exptree::T::Func && t->child[0]->child.size() == 1 &&
        (t->child[0]->var == op::SIN || t->child[0]->var == op::COS)) {
        Rational a, b;
        if (matchLinear(t->child[0]->child[0], x, a, b)) {
            int64_t n = t->child[1]->num.num.toInt64();
            if (n >= 1 && n <= 60)
                return intTrigPower(t->child[0]->var == op::SIN, n, t->child[0]->child[0], a);
        }
    }

    // 3) polynomial in x (covers x^n, c*x^n, sums handled by caller)
    {
        Poly p;
        if (toPoly(t, x, p)) {
            Exptree* sum = nullptr;
            for (size_t i = 0; i < p.a.size(); ++i) {
                if (p.a[i].isZero()) continue;
                Rational np1 = Rational((int64_t)i) + Rational(1);
                Exptree* term;
                if (i == 0) {
                    term = mkFunc(op::MUL, {mkNum(p.a[i]), mkVar(x)});
                } else {
                    Exptree* pw = mkFunc(op::POW, {mkVar(x), mkNum(np1)});
                    Rational kk = p.a[i] / np1;
                    term = kk.isOne() ? pw : mkFunc(op::MUL, {mkNum(kk), pw});
                }
                sum = sum ? mkFunc(op::ADD, {sum, term}) : term;
            }
            return sum ? sum : mkNum(0);
        }
    }

    // 4) n-ary product: c * f(linear) or c * (linear)^n
    if (t->t == Exptree::T::Func && t->var == op::MUL) {
        Rational coeff(1);
        std::vector<Exptree*> nonNum;
        for (const Exptree* f2 : t->child) {
            if (isNum(f2)) coeff *= f2->num;
            else nonNum.push_back(cloneTree(f2));
        }
        if (nonNum.empty()) return mkFunc(op::MUL, {mkNum(coeff), mkVar(x)});
        Exptree* rest = nonNum[0];
        for (size_t i = 1; i < nonNum.size(); ++i) rest = mkFunc(op::MUL, {rest, nonNum[i]});
        if (rest->t == Exptree::T::Func && rest->child.size() == 1) {
            Rational a, b;
            if (matchLinear(rest->child[0], x, a, b)) {
                Exptree* res = intTableLinear(rest->var, cloneTree(rest->child[0]), a, x);
                if (res) {
                    freeTree(rest);
                    return mkFunc(op::MUL, {mkNum(coeff), res});
                }
            }
        }
        if (rest->t == Exptree::T::Func && rest->var == op::POW && isNum(rest->child[1]) &&
            rest->child[1]->num.isInt()) {
            Rational a, b;
            if (matchLinear(rest->child[0], x, a, b)) {
                Exptree* res = intPowLinear(rest->child[1]->num, cloneTree(rest->child[0]), a);
                if (res) {
                    freeTree(rest);
                    return mkFunc(op::MUL, {mkNum(coeff), res});
                }
            }
        }
        // x^n * f(linear): integration by parts (P = antiderivative of x^n)
        if (rest->t == Exptree::T::Func && rest->var == op::MUL && rest->child.size() == 2) {
            // u-substitution first: f(g(x)) * k*g'(x) with polynomial g
            for (int sw = 0; sw < 2; ++sw) {
                const Exptree* fp = sw == 0 ? rest->child[0] : rest->child[1];
                const Exptree* fq = sw == 0 ? rest->child[1] : rest->child[0];
                if (fp->t != Exptree::T::Func || fp->child.size() != 1) continue;
                std::string fname = fp->var;
                if (fname != op::EXP && fname != op::SIN && fname != op::COS &&
                    fname != op::SQRT && fname != op::LN && fname != op::TAN) continue;
                Poly gp;
                if (!toPoly(fp->child[0], x, gp) || gp.deg() < 1) continue;
                Poly dp;
                if (!toPoly(fq, x, dp)) continue;
                Poly gpd = pDeriv(gp);
                if (dp.deg() != gpd.deg() || dp.isZero() || gpd.isZero()) continue;
                if (dp.a[dp.deg()].isZero() || gpd.a[gpd.deg()].isZero()) continue;
                Rational k = dp.a[dp.deg()] / gpd.a[gpd.deg()];
                bool match = true;
                for (size_t i = 0; i <= dp.deg(); ++i) {
                    Rational gi = i < gpd.a.size() ? gpd.a[i] : Rational(0);
                    Rational di = i < dp.a.size() ? dp.a[i] : Rational(0);
                    if (gi * k != di) { match = false; break; }
                }
                if (!match) continue;
                Exptree* u = cloneTree(fp->child[0]);
                Exptree* F = intTableLinear(fname, u, Rational(1), x);
                if (!F) { freeTree(u); continue; }
                if (!k.isOne()) F = mkFunc(op::MUL, {mkNum(k), F});
                freeTree(rest);
                if (coeff.isOne()) return F;
                return mkFunc(op::MUL, {mkNum(coeff), F});
            }
            // integration by parts (P = antiderivative of x^n)
            for (int sw = 0; sw < 2; ++sw) {
                const Exptree* xp = sw == 0 ? rest->child[0] : rest->child[1];
                const Exptree* fp = sw == 0 ? rest->child[1] : rest->child[0];
                Poly xp_poly;
                if (!toPoly(xp, x, xp_poly) || xp_poly.deg() < 1) continue;
                if (fp->t != Exptree::T::Func || fp->child.size() != 1) continue;
                std::string fname = fp->var;
                if (fname != op::LN && fname != op::EXP && fname != op::SIN && fname != op::COS) continue;
                Rational a2, b2;
                if (!matchLinear(fp->child[0], x, a2, b2)) continue;
                if (fname == op::LN) {
                    // ∫ x^n ln x dx = x^(n+1) ln x/(n+1) - x^(n+1)/(n+1)^2  (n >= 1)
                    if (xp_poly.deg() >= 1 && xp_poly.a[0].isZero()) {
                        int64_t n = (int64_t)xp_poly.deg();
                        Rational np1 = Rational((int64_t)(n + 1));
                        Exptree* t1 = mkFunc(op::MUL, {mkNum(Rational(1) / np1),
                            mkFunc(op::MUL, {mkFunc(op::POW, {mkVar(x), mkNum(np1)}),
                                             mkFunc(op::LN, {mkVar(x)})})});
                        Exptree* t2 = mkFunc(op::MUL, {mkNum(Rational(1) / (np1 * np1)),
                            mkFunc(op::POW, {mkVar(x), mkNum(np1)})});
                        Exptree* res = mkFunc(op::SUB, {t1, t2});
                        if (!xp_poly.a[n].isOne()) res = mkFunc(op::MUL, {mkNum(xp_poly.a[n]), res});
                        freeTree(rest);
                        if (coeff.isOne()) return res;
                        return mkFunc(op::MUL, {mkNum(coeff), res});
                    }
                    continue;
                }
                // ∫ p(x) f(ax+b) dx = p(x)*F(ax+b) - ∫ p'(x)*F(ax+b) dx
                // where F = table antiderivative of f(ax+b) (includes 1/a)
                Exptree* Ftree = intTableLinear(fname, cloneTree(fp->child[0]), a2, x);
                if (!Ftree) continue;
                Exptree* first = mkFunc(op::MUL, {fromPoly(xp_poly, x), Ftree});
                Poly dP = pDeriv(xp_poly);
                if (dP.isZero()) {
                    freeTree(rest);
                    if (coeff.isOne()) return first;
                    return mkFunc(op::MUL, {mkNum(coeff), first});
                }
                // integrateTerm is read-only: give it an owned temporary
                Exptree* restArg = simplify(mkFunc(op::MUL, {fromPoly(dP, x), cloneTree(Ftree)}));
                Exptree* restInt = integrateTerm(restArg, x);
                freeTree(restArg);
                if (!restInt) {
                    freeTree(first);
                    continue;
                }
                Exptree* res = mkFunc(op::SUB, {first, restInt});
                freeTree(rest);
                if (coeff.isOne()) return res;
                return mkFunc(op::MUL, {mkNum(coeff), res});
            }
        }
        freeTree(rest);
        return nullptr;
    }

    // 5) rational function n(x)/d(x)
    if (t->t == Exptree::T::Func && t->var == op::DIV && t->child.size() == 2) {
        Poly n, d;
        if (toPoly(t->child[0], x, n) && toPoly(t->child[1], x, d)) {
            return integrateRationalPoly(n, d, x);
        }
    }
    // 6) (linear)^n
    if (t->t == Exptree::T::Func && t->var == op::POW && isNum(t->child[1]) && t->child[1]->num.isInt()) {
        Rational a, b;
        if (matchLinear(t->child[0], x, a, b)) {
            return intPowLinear(t->child[1]->num, cloneTree(t->child[0]), a);
        }
    }
    return nullptr;
}

Exptree* integrateWhole(Exptree* e, const std::string& x) {
    // e is an expanded+simplified sum; integrate term by term.
    // This function CONSUMES e: on success it is released together with its
    // terms, on failure the caller must not free it again.
    std::vector<Exptree*> terms;
    bool eIsAdd = (e->t == Exptree::T::Func && e->var == op::ADD);
    if (eIsAdd) {
        for (Exptree* ch : e->child) terms.push_back(ch);
    } else {
        terms.push_back(e);
    }
    Exptree* sum = nullptr;
    for (Exptree* t : terms) {
        Exptree* ti = simplify(integrateTerm(t, x));
        if (!ti) {
            for (Exptree* tt : terms) freeTree(tt);
            if (sum) freeTree(sum);
            if (eIsAdd) {
                e->child.clear();
                g_pool().free(e);
            }
            return nullptr;
        }
        freeTree(t);  // integrateTerm is read-only: release the term here
        sum = sum ? mkFunc(op::ADD, {sum, ti}) : ti;
    }
    if (eIsAdd) {
        e->child.clear();
        g_pool().free(e);
    }
    return sum;
}

} // namespace

Exptree* integrate(Exptree* e, const std::string& x) {
    if (!e) return nullptr;
    // 1) rational-function fast path (covers x^2/(x-1) etc. before expansion)
    {
        Poly n, d;
        if (e->t == Exptree::T::Func && e->var == op::DIV && toPoly(e->child[0], x, n) &&
            toPoly(e->child[1], x, d)) {
            Exptree* res = integrateRationalPoly(n, d, x);
            if (res) {
                freeTree(e);
                return res;
            }
        }
    }
    Exptree* ex = simplify(expand(e));
    // integrateWhole consumes ex in every path (success and failure)
    return integrateWhole(ex, x);
}

} // namespace CAS
