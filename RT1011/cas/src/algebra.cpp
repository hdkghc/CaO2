/** @file /src/algebra.cpp
 *  @brief Algebra helpers, trig simplification, elementary numeric functions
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
#include "cas/algebra.hpp"

#include <algorithm>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "cas/factorpoly.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

Poly pConst(const Rational& c) {
    Poly p;
    if (!c.isZero()) p.a.push_back(c);
    return p;
}

Poly pX() {
    Poly p;
    p.a.push_back(Rational(0));
    p.a.push_back(Rational(1));
    return p;
}

Poly pNeg(const Poly& p) {
    Poly r = p;
    for (Rational& c : r.a) c = -c;
    return r;
}

Poly pPowInt(Poly b, int64_t e) {
    if (e < 0) e = -e;  // caller handles reciprocal
    Poly r;
    r.a.push_back(Rational(1));
    while (e > 0) {
        if (e & 1) r = pMul(r, b);
        e >>= 1;
        if (e) b = pMul(b, b);
    }
    return r;
}

Poly pDivByScalar(Poly a, const Rational& c) {
    for (Rational& v : a.a) v /= c;
    return a;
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

void flattenMulOwned(Exptree* n, std::vector<Exptree*>& out) {
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        for (Exptree* c : n->child) flattenMulOwned(c, out);
        n->child.clear();
        g_pool().free(n);
    } else {
        out.push_back(n);
    }
}

Exptree* buildAdd(std::vector<Exptree*>& terms) {
    if (terms.empty()) return mkNum(0);
    Exptree* r = terms[0];
    for (size_t i = 1; i < terms.size(); ++i) r = mkFunc(op::ADD, {r, terms[i]});
    return r;
}


// ------------------------------------------------------------ trigsimp core

struct TrigSumGroup {
    Rational A = Rational(0);
    Rational B = Rational(0);
    Exptree* arg = nullptr;
};

/// reduce one sum node (owned, consumed) using sin^2 + cos^2 = 1
Exptree* reduceTrigSum(Exptree* sumNode) {
    std::vector<Exptree*> terms;
    flattenAddOwned(sumNode, terms);
    Rational C0(0);
    std::map<std::string, TrigSumGroup> groups;
    std::vector<Exptree*> passthrough;
    for (Exptree* t : terms) {
        std::vector<Exptree*> facs;
        flattenMulOwned(t, facs);
        Rational coeff(1);
        std::vector<Exptree*> rest;
        Exptree* trigArg = nullptr;
        int trigKind = 0;  // 1 = sin, 2 = cos
        for (Exptree* f : facs) {
            if (isNum(f)) {
                coeff *= f->num;
                g_pool().free(f);
                continue;
            }
            if (trigKind == 0 && f->t == Exptree::T::Func && f->var == op::POW &&
                f->child.size() == 2 && isNum(f->child[1]) && f->child[1]->num == Rational(2) &&
                f->child[0]->t == Exptree::T::Func && f->child[0]->child.size() == 1 &&
                (f->child[0]->var == op::SIN || f->child[0]->var == op::COS)) {
                trigKind = f->child[0]->var == op::SIN ? 1 : 2;
                trigArg = f->child[0]->child[0];
                f->child[0]->child.clear();
                g_pool().free(f->child[0]);
                g_pool().free(f->child[1]);
                f->child.clear();
                g_pool().free(f);
                continue;
            }
            rest.push_back(f);
        }
        if (trigKind != 0 && rest.empty()) {
            std::string key = printTree(trigArg);
            auto it = groups.find(key);
            if (it == groups.end()) {
                TrigSumGroup g;
                g.arg = trigArg;
                if (trigKind == 1) g.A = coeff;
                else g.B = coeff;
                groups.emplace(key, g);
            } else {
                if (trigKind == 1) it->second.A += coeff;
                else it->second.B += coeff;
                freeTree(trigArg);
            }
            continue;
        }
        if (trigKind != 0) {
            // put trig square factor back into rest
            Exptree* sinNode = mkFunc(trigKind == 1 ? op::SIN : op::COS, {trigArg});
            rest.push_back(mkFunc(op::POW, {sinNode, mkNum(2)}));
        }
        if (rest.empty()) {
            C0 += coeff;
            continue;
        }
        Exptree* rebuilt = nullptr;
        if (!(coeff.isOne())) rebuilt = mkNum(coeff);
        for (Exptree* f : rest) {
            rebuilt = rebuilt ? mkFunc(op::MUL, {rebuilt, f}) : f;
        }
        passthrough.push_back(rebuilt);
    }

    if (groups.size() == 1) {
        auto& kv = groups.begin()->second;
        Rational A = kv.A, B = kv.B;
        Rational candidates[4] = {A, B, -C0, Rational(0)};
        Rational bestM(0);
        auto score = [](const Rational& c0, const Rational& a, const Rational& b) {
            int total = (c0.isZero() ? 0 : 1) + (a.isZero() ? 0 : 1) + (b.isZero() ? 0 : 1);
            int trig = (a.isZero() ? 0 : 1) + (b.isZero() ? 0 : 1);
            return total * 4 + trig;
        };
        int bestScore = score(C0, A, B);
        for (const Rational& m : candidates) {
            int sc = score(C0 + m, A - m, B - m);
            if (sc < bestScore) {
                bestScore = sc;
                bestM = m;
            }
        }
        Rational C0p = C0 + bestM, Ap = A - bestM, Bp = B - bestM;
        if (!C0p.isZero()) passthrough.push_back(mkNum(C0p));
        if (!Ap.isZero()) {
            Exptree* sn = mkFunc(op::POW, {mkFunc(op::SIN, {cloneTree(kv.arg)}), mkNum(2)});
            passthrough.push_back(Ap.isOne() ? sn : mkFunc(op::MUL, {mkNum(Ap), sn}));
        }
        if (!Bp.isZero()) {
            Exptree* cn = mkFunc(op::POW, {mkFunc(op::COS, {cloneTree(kv.arg)}), mkNum(2)});
            passthrough.push_back(Bp.isOne() ? cn : mkFunc(op::MUL, {mkNum(Bp), cn}));
        }
    } else {
        // keep groups unchanged (rare: several unrelated angles)
        for (auto& kv : groups) {
            auto& g = kv.second;
            if (!g.A.isZero()) {
                Exptree* sn = mkFunc(op::POW, {mkFunc(op::SIN, {cloneTree(g.arg)}), mkNum(2)});
                passthrough.push_back(g.A.isOne() ? sn : mkFunc(op::MUL, {mkNum(g.A), sn}));
            }
            if (!g.B.isZero()) {
                Exptree* cn = mkFunc(op::POW, {mkFunc(op::COS, {cloneTree(g.arg)}), mkNum(2)});
                passthrough.push_back(g.B.isOne() ? cn : mkFunc(op::MUL, {mkNum(g.B), cn}));
            }
        }
        if (!C0.isZero()) passthrough.push_back(mkNum(C0));
    }
    for (auto& kv : groups)
        if (kv.second.arg) freeTree(kv.second.arg);
    Exptree* rebuilt = buildAdd(passthrough);
    return simplify(rebuilt);
}

Exptree* trigsimpRec(Exptree* e) {
    if (!e) return e;
    if (e->t == Exptree::T::Func) {
        for (Exptree*& c : e->child) c = trigsimpRec(c);
        if (e->var == op::ADD) return reduceTrigSum(e);
    }
    return e;
}

// ------------------------------------------------------------ trigexpand core

void collectAddTerms(const Exptree* n, std::vector<const Exptree*>& out) {
    if (n && n->t == Exptree::T::Func && n->var == op::ADD) {
        for (const Exptree* c : n->child) collectAddTerms(c, out);
    } else if (n) {
        out.push_back(n);
    }
}

Exptree* trigExpandClone(const Exptree* e);

/// build {(sin t, cos t)} fresh expanded trees for a list of angle terms
void expandedSinCos(const Exptree* t, Exptree*& s, Exptree*& c) {
    Exptree* ts = mkFunc(op::SIN, {cloneTree(t)});
    Exptree* tc = mkFunc(op::COS, {cloneTree(t)});
    s = trigExpandClone(ts);
    c = trigExpandClone(tc);
    freeTree(ts);
    freeTree(tc);
}

Exptree* trigExpandClone(const Exptree* e) {
    if (!e) return nullptr;
    if (e->t != Exptree::T::Func) return cloneTree(e);
    const std::string f = e->var;
    if ((f == op::SIN || f == op::COS || f == op::TAN) && e->child.size() == 1) {
        const Exptree* arg = e->child[0];
        // sum of angles
        if (arg->t == Exptree::T::Func && arg->var == op::ADD) {
            std::vector<const Exptree*> terms;
            collectAddTerms(arg, terms);
            if (terms.size() >= 2) {
                Exptree *curS = nullptr, *curC = nullptr;
                expandedSinCos(terms[0], curS, curC);
                for (size_t i = 1; i < terms.size(); ++i) {
                    Exptree *si = nullptr, *ci = nullptr;
                    expandedSinCos(terms[i], si, ci);
                    Exptree* newS = mkFunc(op::ADD, {mkFunc(op::MUL, {cloneTree(curS), cloneTree(ci)}),
                                                     mkFunc(op::MUL, {cloneTree(curC), cloneTree(si)})});
                    Exptree* newC = mkFunc(op::SUB, {mkFunc(op::MUL, {cloneTree(curC), ci}),
                                                     mkFunc(op::MUL, {cloneTree(curS), si})});
                    // curS / curC are still referenced in new trees via clones only
                    freeTree(curS);
                    freeTree(curC);
                    curS = newS;
                    curC = newC;
                }
                if (f == op::SIN) { freeTree(curC); return curS; }
                if (f == op::COS) { freeTree(curS); return curC; }
                return mkFunc(op::DIV, {curS, curC});
            }
        }
        // integer multiple n * u (2 <= n <= 8)
        int64_t n = 0;
        const Exptree* u = nullptr;
        if (arg->t == Exptree::T::Func && arg->var == op::MUL && arg->child.size() == 2) {
            if (isNum(arg->child[0]) && arg->child[0]->num.isInt() && !arg->child[0]->num.isNeg())
                { n = arg->child[0]->num.num.toInt64(); u = arg->child[1]; }
            else if (isNum(arg->child[1]) && arg->child[1]->num.isInt() && !arg->child[1]->num.isNeg())
                { n = arg->child[1]->num.num.toInt64(); u = arg->child[0]; }
        }
        if (n >= 2 && n <= 8 && u) {
            Exptree *baseS = nullptr, *baseC = nullptr;
            expandedSinCos(u, baseS, baseC);
            Exptree* curS = cloneTree(baseS);
            Exptree* curC = cloneTree(baseC);
            for (int64_t k = 1; k < n; ++k) {
                Exptree* newS = mkFunc(op::ADD, {mkFunc(op::MUL, {cloneTree(curS), cloneTree(baseC)}),
                                                 mkFunc(op::MUL, {cloneTree(curC), cloneTree(baseS)})});
                Exptree* newC = mkFunc(op::SUB, {mkFunc(op::MUL, {cloneTree(curC), cloneTree(baseC)}),
                                                 mkFunc(op::MUL, {cloneTree(curS), cloneTree(baseS)})});
                freeTree(curS);
                freeTree(curC);
                curS = newS;
                curC = newC;
            }
            freeTree(baseS);
            freeTree(baseC);
            if (f == op::SIN) { freeTree(curC); return curS; }
            if (f == op::COS) { freeTree(curS); return curC; }
            return mkFunc(op::DIV, {curS, curC});
        }
    }
    std::vector<Exptree*> ch;
    ch.reserve(e->child.size());
    for (const Exptree* c : e->child) ch.push_back(trigExpandClone(c));
    return mkFuncVec(f, std::move(ch));
}

Exptree* trigReduceRec(Exptree* e) {
    if (!e) return e;
    if (e->t == Exptree::T::Func) {
        if (e->var == op::POW && e->child.size() == 2 && isNum(e->child[1]) &&
            e->child[1]->num == Rational(2) && e->child[0]->t == Exptree::T::Func &&
            e->child[0]->child.size() == 1 &&
            (e->child[0]->var == op::SIN || e->child[0]->var == op::COS)) {
            bool isSin = e->child[0]->var == op::SIN;
            Exptree* u = e->child[0]->child[0];
            e->child[0]->child.clear();
            g_pool().free(e->child[0]);
            g_pool().free(e->child[1]);
            e->child.clear();
            g_pool().free(e);
            Exptree* two = mkFunc(op::MUL, {mkNum(2), u});
            Exptree* c = mkFunc(op::COS, {two});
            Exptree* body = isSin ? mkFunc(op::SUB, {mkNum(1), c}) : mkFunc(op::ADD, {mkNum(1), c});
            return mkFunc(op::DIV, {body, mkNum(2)});
        }
        for (Exptree*& c : e->child) c = trigReduceRec(c);
    }
    return e;
}

Rational floorRat(const Rational& v) {
    if (v.isNaN() || v.isInf()) return v;
    BigInt q, r;
    BigInt::divmod(v.num, v.den, q, r);
    if (r.isNeg()) q = q - BigInt(1);
    return Rational(q);
}

Rational ceilRat(const Rational& v) {
    if (v.isNaN() || v.isInf()) return v;
    Rational neg = -v;
    return -floorRat(neg);
}

Rational roundRat(const Rational& v) {
    if (v.isNaN() || v.isInf()) return v;
    return floorRat(v + Rational(1, 2));
}

bool collectNumbers(const Exptree* listNode, std::vector<Rational>& out) {
    if (!listNode || listNode->t != Exptree::T::Func || listNode->var != op::LIST) return false;
    out.clear();
    for (const Exptree* e : listNode->child) {
        if (!isNum(e)) return false;
        out.push_back(e->num);
    }
    return true;
}

} // namespace

// ================================================================ rational fns

bool toRatFun(const Exptree* e, const std::string& x, RatFun& out) {
    if (!e) return false;
    switch (e->t) {
        case Exptree::T::Num:
            out.num = pConst(e->num);
            out.den = pConst(Rational(1));
            return true;
        case Exptree::T::Var:
            if (e->var == x) {
                out.num = pX();
                out.den = pConst(Rational(1));
                return true;
            }
            return false;
        case Exptree::T::Func: {
            const std::string& f = e->var;
            if (f == op::ADD || f == op::SUB) {
                if (e->child.size() != 2) return false;
                RatFun l, r;
                if (!toRatFun(e->child[0], x, l) || !toRatFun(e->child[1], x, r)) return false;
                Poly n = pAdd(pMul(l.num, r.den), pMul(r.num, l.den));
                Poly d = pMul(l.den, r.den);
                if (f == op::SUB) n = pAdd(pMul(l.num, r.den), pNeg(pMul(r.num, l.den)));
                out.num = n;
                out.den = d;
                return true;
            }
            if (f == op::NEG && e->child.size() == 1) {
                RatFun a;
                if (!toRatFun(e->child[0], x, a)) return false;
                a.num = pNeg(a.num);
                out = a;
                return true;
            }
            if (f == op::MUL) {
                RatFun acc;
                acc.num = pConst(Rational(1));
                acc.den = pConst(Rational(1));
                for (const Exptree* ch : e->child) {
                    RatFun a;
                    if (!toRatFun(ch, x, a)) return false;
                    acc.num = pMul(acc.num, a.num);
                    acc.den = pMul(acc.den, a.den);
                }
                out = acc;
                return true;
            }
            if (f == op::DIV && e->child.size() == 2) {
                RatFun a, b;
                if (!toRatFun(e->child[0], x, a) || !toRatFun(e->child[1], x, b)) return false;
                if (b.num.isZero()) return false;
                out.num = pMul(a.num, b.den);
                out.den = pMul(a.den, b.num);
                return true;
            }
            if (f == op::POW && e->child.size() == 2) {
                if (!isNum(e->child[1]) || !e->child[1]->num.isInt()) return false;
                const Rational& er = e->child[1]->num;
                if (er.isInf() || er.isNaN()) return false;
                int64_t n = er.num.toInt64();
                if (n > 100000 || n < -100000) return false;
                RatFun a;
                if (!toRatFun(e->child[0], x, a)) return false;
                Poly pn = pPowInt(a.num, n < 0 ? -n : n);
                Poly pd = pPowInt(a.den, n < 0 ? -n : n);
                if (n < 0) {
                    if (pn.isZero()) return false;
                    out.num = pd;
                    out.den = pn;
                } else {
                    out.num = pn;
                    out.den = pd;
                }
                return true;
            }
            return false;
        }
        default:
            return false;
    }
}

Exptree* ratFunToTree(RatFun rf, const std::string& x) {
    rf.num.trim();
    rf.den.trim();
    if (rf.num.isZero()) return mkNum(0);
    if (rf.den.isZero()) return mkFunc(op::DIV, {mkNum(1), mkNum(0)});
    if (rf.den.deg() == 0) {
        Poly q = pDivByScalar(rf.num, rf.den.a[0]);
        return fromPoly(q, x);
    }
    return mkFunc(op::DIV, {fromPoly(rf.num, x), fromPoly(rf.den, x)});
}

std::string findSingleVar(const Exptree* e) {
    std::string found;
    bool multiple = false;
    std::vector<const Exptree*> stack;
    if (e) stack.push_back(e);
    while (!stack.empty() && !multiple) {
        const Exptree* n = stack.back();
        stack.pop_back();
        if (!n) continue;
        if (n->t == Exptree::T::Var) {
            if (n->var == "pi" || n->var == "e" || n->var == "i") continue;
            if (found.empty()) found = n->var;
            else if (found != n->var) multiple = true;
            continue;
        }
        for (const Exptree* c : n->child) stack.push_back(c);
    }
    return multiple ? std::string() : found;
}

// ================================================================ hyperbolic

Exptree* simplifyHyperbolicFunc(const std::string& f, const std::vector<Exptree*>& args) {
    if (args.size() != 1) return nullptr;
    const bool isSinh = f == op::SINH, isCosh = f == op::COSH, isTanh = f == op::TANH;
    if (!isSinh && !isCosh && !isTanh) return nullptr;
    Exptree* a = args[0];
    if (isNum(a)) {
        if (a->num.isZero()) {
            g_pool().free(a);
            return isCosh ? mkNum(1) : mkNum(0);
        }
        return nullptr;
    }
    if (a->t == Exptree::T::Var) {
        // oo limits handled elsewhere
        return nullptr;
    }
    if (a->t == Exptree::T::Func && a->var == op::NEG && a->child.size() == 1) {
        Exptree* u = a->child[0];
        a->child.clear();
        g_pool().free(a);
        Exptree* folded = mkFunc(f, {u});
        if (isCosh) return folded;
        return mkFunc(op::MUL, {mkNum(-1), folded});
    }
    return nullptr;
}

// ================================================================ syntax hook

Exptree* simplifyAlgebraHook(const std::string& f, const std::vector<Exptree*>& args) {
    auto finish = [&](Exptree* res) -> Exptree* {
        if (res) for (Exptree* a : args) freeTree(a);
        return res;
    };

    // hyperbolic identities (delegate)
    if (f == op::SINH || f == op::COSH || f == op::TANH) {
        if (Exptree* h = simplifyHyperbolicFunc(f, args)) {
            // h consumed args[0] when applicable; free other args (only one)
            return h;
        }
        return nullptr;
    }

    // ---- numerator / denominator ----
    if ((f == op::NUMERATOR || f == op::DENOMINATOR) && args.size() == 1) {
        std::string x = findSingleVar(args[0]);
        Exptree* res = nullptr;
        if (!x.empty()) {
            RatFun rf;
            if (toRatFun(args[0], x, rf)) {
                rf.num.trim();
                rf.den.trim();
                Poly& p = f == op::NUMERATOR ? rf.num : rf.den;
                res = simplify(fromPoly(p, x));
            }
        }
        if (!res) {
            Exptree* e = args[0];
            bool div = e->t == Exptree::T::Func && e->var == op::DIV && e->child.size() == 2;
            if (f == op::NUMERATOR) res = div ? cloneTree(e->child[0]) : cloneTree(e);
            else res = div ? cloneTree(e->child[1]) : mkNum(1);
        }
        return finish(res);
    }

    // ---- ratsimp ----
    if (f == op::RATSIMP && (args.size() == 1 || args.size() == 2)) {
        std::string x;
        if (args.size() == 2) {
            if (args[1]->t != Exptree::T::Var) return nullptr;
            x = args[1]->var;
        } else {
            x = findSingleVar(args[0]);
        }
        if (x.empty()) return nullptr;
        RatFun rf;
        if (!toRatFun(args[0], x, rf)) return nullptr;
        Poly g = pGcd(rf.num, rf.den);
        if (g.deg() > 0) {
            Poly q1, r1, q2, r2;
            if (pDivMod(rf.num, g, q1, r1) && r1.isZero() &&
                pDivMod(rf.den, g, q2, r2) && r2.isZero()) {
                rf.num = q1;
                rf.den = q2;
            }
        }
        // normalize denominator leading coefficient to 1
        rf.den.trim();
        rf.num.trim();
        if (rf.den.isZero()) return nullptr;
        Rational lc = rf.den.a.back();
        if (!lc.isOne()) {
            rf.den = pDivByScalar(rf.den, lc);
            rf.num = pDivByScalar(rf.num, lc);
        }
        Exptree* res = simplify(ratFunToTree(rf, x));
        return finish(res);
    }

    // ---- partfrac ----
    if (f == op::PARTFRAC && args.size() == 2 && args[1]->t == Exptree::T::Var) {
        const std::string x = args[1]->var;
        RatFun rf;
        if (!toRatFun(args[0], x, rf)) return nullptr;
        PartialFrac pf;
        if (!partialFractionDecompose(rf.num, rf.den, pf)) return nullptr;
        std::vector<Exptree*> terms;
        if (!pf.quotient.isZero()) terms.push_back(fromPoly(pf.quotient, x));
        for (auto& tn : pf.terms) {
            Exptree* numE = fromPoly(tn.first, x);
            Exptree* denE = nullptr;
            // keep repeated irreducible factors as powers: (x-1)^2 not expanded
            std::vector<PolyFactor> denF = pFactor(tn.second);
            if (denF.size() == 1) {
                Poly base = pMonic(denF[0].f);
                Exptree* baseE = fromPoly(base, x);
                if (denF[0].mult == 1) denE = baseE;
                else denE = mkFunc(op::POW, {baseE, mkNum(denF[0].mult)});
            } else {
                denE = fromPoly(tn.second, x);
            }
            terms.push_back(mkFunc(op::DIV, {numE, denE}));
        }
        Exptree* res = simplify(buildAdd(terms));
        return finish(res);
    }

    // ---- trigsimp / trigexpand / trigreduce ----
    if (f == op::TRIGSIMP && args.size() == 1) {
        Exptree* e = cloneTree(args[0]);
        e = trigsimpRec(e);
        return finish(e);
    }
    if (f == op::TRIGEXPAND && args.size() == 1) {
        Exptree* e = trigExpandClone(args[0]);
        e = simplify(e);
        return finish(e);
    }
    if (f == op::TRIGREDUCE && args.size() == 1) {
        Exptree* e = cloneTree(args[0]);
        e = trigReduceRec(e);
        e = simplify(e);
        return finish(e);
    }

    // ---- elementary numeric helpers ----
    if ((f == op::FLOOR || f == op::CEILING || f == op::ROUND || f == op::SIGN) &&
        args.size() == 1) {
        if (!isNum(args[0])) return nullptr;
        Rational v = args[0]->num;
        Rational out = v;
        if (f == op::FLOOR) out = floorRat(v);
        else if (f == op::CEILING) out = ceilRat(v);
        else if (f == op::ROUND) out = roundRat(v);
        else out = Rational(v.num.isNaN() ? 0 : (v.num.isInf() ? (v.num.isNeg() ? -1 : 1) : v.sgn()));
        return finish(mkNum(out));
    }
    if ((f == op::MOD || f == op::REM || f == op::QUOTIENT) && args.size() == 2) {
        if (!isNum(args[0]) || !isNum(args[1])) return nullptr;
        if (!args[0]->num.isInt() || !args[1]->num.isInt()) return nullptr;
        if (args[0]->num.isInf() || args[0]->num.isNaN() || args[1]->num.isInf() || args[1]->num.isNaN())
            return nullptr;
        BigInt a = args[0]->num.num, b = args[1]->num.num;
        Rational out;
        if (f == op::REM) {
            if (b.isZero()) return nullptr;
            out = Rational(a % b);
        } else if (f == op::QUOTIENT) {
            if (b.isZero()) return nullptr;
            out = Rational(a / b);
        } else {  // mod: floored division remainder
            if (b.isZero()) return nullptr;
            Rational qf = floorRat(Rational(a) / Rational(b));
            BigInt q = qf.num;
            out = Rational(a - q * b);
        }
        return finish(mkNum(out));
    }
    if (f == op::FACTORIAL && args.size() == 1) {
        if (!isNum(args[0]) || !args[0]->num.isInt() || args[0]->num.isNeg()) return nullptr;
        BigInt n = args[0]->num.num;
        if (n > BigInt(2000)) return nullptr;
        int64_t ni = n.toInt64();
        BigInt r(1);
        for (int64_t i = 2; i <= ni; ++i) r = r * BigInt(i);
        return finish(mkNum(Rational(r)));
    }
    if (f == op::HARMONIC && args.size() == 1) {
        if (!isNum(args[0]) || !args[0]->num.isInt() || args[0]->num.isNeg()) return nullptr;
        int64_t n = args[0]->num.num.toInt64();
        if (n > 400) return nullptr;
        Rational r(0);
        for (int64_t i = 1; i <= n; ++i) r += Rational(1, i);
        return finish(mkNum(r));
    }

    // ---- descriptive statistics on numeric lists ----
    if ((f == op::MEAN || f == op::MEDIAN || f == op::VARIANCE || f == op::STDDEV) &&
        args.size() == 1) {
        std::vector<Rational> vals;
        if (!collectNumbers(args[0], vals) || vals.empty()) return nullptr;
        Rational res;
        if (f == op::MEAN) {
            Rational s(0);
            for (const Rational& v : vals) s += v;
            res = s / Rational((int64_t)vals.size());
        } else if (f == op::MEDIAN) {
            std::sort(vals.begin(), vals.end(),
                      [](const Rational& a, const Rational& b) { return a < b; });
            size_t n = vals.size();
            res = (n & 1) ? vals[n / 2] : (vals[n / 2 - 1] + vals[n / 2]) / Rational(2);
        } else {
            Rational s(0);
            for (const Rational& v : vals) s += v;
            Rational mean = s / Rational((int64_t)vals.size());
            Rational ss(0);
            for (const Rational& v : vals) {
                Rational d = v - mean;
                ss += d * d;
            }
            res = ss / Rational((int64_t)vals.size());
        }
        if (f == op::STDDEV) {
            Exptree* resTree = simplify(mkFunc(op::SQRT, {mkNum(res)}));
            return finish(resTree);
        }
        return finish(mkNum(res));
    }

    return nullptr;
}

} // namespace CAS
