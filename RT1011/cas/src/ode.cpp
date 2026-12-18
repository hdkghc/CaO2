/** @file /src/ode.cpp
 *  @brief Ordinary differential equation solving implementation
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
#include "cas/ode.hpp"
#include "cas/calculus.hpp"
#include "cas/poly.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

#include <algorithm>
#include <iostream>
#include <map>
#include <set>
#include <utility>

namespace CAS {

namespace {

// ---------------- local flatten helpers (consume ADD/MUL nodes) ----------------

void flattenAddNodes(Exptree* n, std::vector<Exptree*>& out) {
    if (n->t == Exptree::T::Func && n->var == op::ADD) {
        for (Exptree* ch : n->child) flattenAddNodes(ch, out);
        n->child.clear();
        g_pool().free(n);
    } else {
        out.push_back(n);
    }
}

void flattenMulNodes(Exptree* n, std::vector<Exptree*>& out) {
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        for (Exptree* ch : n->child) flattenMulNodes(ch, out);
        n->child.clear();
        g_pool().free(n);
    } else {
        out.push_back(n);
    }
}

Exptree* joinMul(std::vector<Exptree*> facs) {
    if (facs.empty()) return mkNum(1);
    Exptree* r = facs[0];
    for (size_t i = 1; i < facs.size(); ++i) r = mkFunc(op::MUL, {r, facs[i]});
    return r;
}

Exptree* joinAdd(std::vector<Exptree*> ts) {
    if (ts.empty()) return mkNum(0);
    Exptree* r = ts[0];
    for (size_t i = 1; i < ts.size(); ++i) r = mkFunc(op::ADD, {r, ts[i]});
    return r;
}

void freeVec(std::vector<Exptree*>& v) {
    for (Exptree* n : v)
        if (n) freeTree(n);
    v.clear();
}

bool zeroNode(const Exptree* n) { return !n || (isNum(n) && n->num.isZero()); }

bool freeOf(const Exptree* n, const std::string& v) {
    if (!n) return true;
    if (n->t == Exptree::T::Var) return n->var != v;
    for (const Exptree* ch : n->child)
        if (!freeOf(ch, v)) return false;
    return true;
}

/// rewrite nested DIV / negative-power factors of a product into one top-level
/// DIV(numerator, denominator); other shapes pass through unchanged
Exptree* normalizeRat(Exptree* R) {
    if (R->t == Exptree::T::Func && R->var == op::DIV) {
        Exptree* n = normalizeRat(R->child[0]);
        Exptree* d = normalizeRat(R->child[1]);
        R->child.clear();
        g_pool().free(R);
        return mkFunc(op::DIV, {n, d});
    }
    if (R->t == Exptree::T::Func && R->var == op::MUL) {
        std::vector<Exptree*> numf, denf;
        bool split = false;
        for (Exptree* ch : R->child) {
            if (ch->t == Exptree::T::Func && ch->var == op::DIV) {
                split = true;
                numf.push_back(normalizeRat(ch->child[0]));
                denf.push_back(normalizeRat(ch->child[1]));
                ch->child.clear();
                g_pool().free(ch);
            } else if (ch->t == Exptree::T::Func && ch->var == op::POW &&
                       isNum(ch->child[1]) && ch->child[1]->num.isNeg()) {
                split = true;
                Exptree* base = ch->child[0];
                Rational e = -(ch->child[1]->num);
                ch->child.clear();
                g_pool().free(ch);
                numf.push_back(mkNum(1));
                denf.push_back(simplify(mkFunc(op::POW, {base, mkNum(e)})));
            } else {
                numf.push_back(ch);
            }
        }
        R->child.clear();
        g_pool().free(R);
        if (!split) return joinMul(std::move(numf));
        Exptree* num = joinMul(std::move(numf));
        Exptree* den = joinMul(std::move(denf));
        return mkFunc(op::DIV, {num, den});
    }
    return R;
}

// ---------------- diff-node helpers ----------------

bool isDiffNode(const Exptree* n, const std::string& y, const std::string& x) {
    return n && n->t == Exptree::T::Func && n->var == op::DIFF &&
           n->child.size() >= 2 &&
           isVar(n->child[0], y.c_str()) && isVar(n->child[1], x.c_str());
}

/// order of a diff node: 1..k for diff(y,x[,n]), 0 if not a diff node
int diffOrder(const Exptree* n, const std::string& y, const std::string& x) {
    if (!isDiffNode(n, y, x)) return 0;
    if (n->child.size() == 2) return 1;
    if (n->child.size() == 3 && isNum(n->child[2]) && n->child[2]->num.isInt()) {
        int64_t k = n->child[2]->num.num.toInt64();
        if (k >= 1 && k <= 16) return (int)k;
    }
    return -1;
}

void diffOrderWalk(const Exptree* n, const std::string& y, const std::string& x,
                   int& best, bool& valid) {
    if (!n || !valid) return;
    if (n->t != Exptree::T::Func) return;
    if (n->var == op::DIFF) {
        if (n->child.size() < 2 || n->child.size() > 3 ||
            !isVar(n->child[0], y.c_str()) || !isVar(n->child[1], x.c_str())) {
            valid = false;
            return;
        }
        int o = 1;
        if (n->child.size() == 3) {
            if (!isNum(n->child[2]) || !n->child[2]->num.isInt()) { valid = false; return; }
            int64_t k = n->child[2]->num.num.toInt64();
            if (k < 1 || k > 16) { valid = false; return; }
            o = (int)k;
        }
        if (o > best) best = o;
        return;
    }
    for (const Exptree* ch : n->child) diffOrderWalk(ch, y, x, best, valid);
}

// ---------------- expression-in-y polynomial helpers ----------------
// A "y-poly" is a dense vector of coefficient trees (each free of y):
// expr = sum cs[i] * y^i.  Null entries and Num 0 both mean zero.

void polyAddInto(std::vector<Exptree*>& cs, size_t idx, Exptree* t) {
    if (cs.size() <= idx) cs.resize(idx + 1, nullptr);
    if (zeroNode(cs[idx])) {
        if (cs[idx]) {
            g_pool().free(cs[idx]);
            cs[idx] = nullptr;
        }
        cs[idx] = t;
    } else {
        cs[idx] = mkFunc(op::ADD, {cs[idx], t});
    }
}

void polyConvolve(const std::vector<Exptree*>& a, const std::vector<Exptree*>& b,
                  std::vector<Exptree*>& out) {
    for (size_t i = 0; i < a.size(); ++i) {
        if (zeroNode(a[i])) continue;
        for (size_t k = 0; k < b.size(); ++k) {
            if (zeroNode(b[k])) continue;
            polyAddInto(out, i + k,
                        mkFunc(op::MUL, {cloneTree(a[i]), cloneTree(b[k])}));
        }
    }
}

/// decompose n = sum cs[i]*y^i (coefficients cloned, y-free); false if not a
/// polynomial in y (e.g. y inside sin/exp, negative powers, ratios)
bool toYPoly(const Exptree* n, const std::string& y, std::vector<Exptree*>& cs) {
    if (freeOf(n, y)) {
        polyAddInto(cs, 0, cloneTree(n));
        return true;
    }
    if (isVar(n, y.c_str())) {
        polyAddInto(cs, 1, mkNum(1));
        return true;
    }
    if (n->t == Exptree::T::Func && n->var == op::ADD) {
        for (const Exptree* ch : n->child)
            if (!toYPoly(ch, y, cs)) return false;
        return true;
    }
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        std::vector<Exptree*> acc;
        polyAddInto(acc, 0, mkNum(1));
        for (const Exptree* ch : n->child) {
            std::vector<Exptree*> c2;
            if (!toYPoly(ch, y, c2)) {
                freeVec(acc);
                freeVec(c2);
                return false;
            }
            std::vector<Exptree*> out;
            polyConvolve(acc, c2, out);
            freeVec(acc);
            acc = std::move(out);
            freeVec(c2);
        }
        for (size_t i = 0; i < acc.size(); ++i) polyAddInto(cs, i, acc[i]);
        return true;
    }
    if (n->t == Exptree::T::Func && n->var == op::POW) {
        if (isNum(n->child[1]) && n->child[1]->num.isInt() && !n->child[1]->num.isNeg()) {
            int64_t k = n->child[1]->num.num.toInt64();
            if (k > 8) return false;  // avoid coefficient blow-up
            std::vector<Exptree*> base;
            if (!toYPoly(n->child[0], y, base)) return false;
            std::vector<Exptree*> acc;
            polyAddInto(acc, 0, mkNum(1));
            for (int64_t i = 0; i < k; ++i) {
                std::vector<Exptree*> out;
                polyConvolve(acc, base, out);
                freeVec(acc);
                acc = std::move(out);
            }
            freeVec(base);
            for (size_t i = 0; i < acc.size(); ++i) polyAddInto(cs, i, acc[i]);
            return true;
        }
        return false;
    }
    return false;
}

/**
 *  @brief Factor a y-poly as X(x) * Y(y) with rational Y coefficients.
 *  @details cs[i] are trees free of y. On success Xout is a fresh tree and
 *           yp holds the rational coefficients of Y(y) (yp is proportional
 *           to cs with the ratio computed against the first nonzero term).
 */
// split t = k * core (k numeric, core fresh tree; core = 1 for pure numbers)
Rational splitCoeff(const Exptree* t, Exptree*& core) {
    if (t->t == Exptree::T::Func && t->var == op::MUL) {
        Rational k(1);
        std::vector<Exptree*> rest;
        for (const Exptree* c : t->child) {
            if (isNum(c)) k *= c->num;
            else rest.push_back(cloneTree(c));
        }
        if (rest.empty()) {
            core = mkNum(1);
        } else {
            core = joinMul(std::move(rest));
        }
        return k;
    }
    core = cloneTree(t);
    return Rational(1);
}

bool factorXY(std::vector<Exptree*>& cs, Exptree*& Xout, Poly& yp) {
    for (Exptree*& c : cs)
        if (c) c = simplify(c);
    size_t j = cs.size();
    for (size_t i = 0; i < cs.size(); ++i) {
        if (!zeroNode(cs[i])) { j = i; break; }
    }
    if (j == cs.size()) return false;  // identically zero
    yp.a.clear();
    for (size_t i = 0; i < cs.size(); ++i) {
        if (zeroNode(cs[i])) continue;
        // ratio = (k_i / k_j) * (core_i / core_j); comparing canonical cores
        // avoids simplify's whole-subtree key mismatch (x vs MUL(-1,x))
        Exptree *coreI = nullptr, *coreJ = nullptr;
        Rational ki = splitCoeff(cs[i], coreI);
        Rational kj = splitCoeff(cs[j], coreJ);
        Rational qv;
        if (printTree(coreI) == printTree(coreJ)) {
            qv = ki / kj;
        } else {
            Exptree* q = simplify(mkFunc(op::DIV, {coreI, coreJ}));
            coreI = nullptr;
            coreJ = nullptr;
            if (!isNum(q)) {
                freeTree(q);
                return false;
            }
            qv = (ki / kj) * q->num;
            freeTree(q);
        }
        if (coreI) freeTree(coreI);
        if (coreJ) freeTree(coreJ);
        if (yp.a.size() <= i) yp.a.resize(i + 1, Rational(0));
        yp.a[i] = qv;
    }
    yp.trim();
    Xout = cloneTree(cs[j]);
    return true;
}

// ---------------- first-order: linear in y ----------------

/// decompose n = C + L*y with C, L free of y; C/L are fresh trees (or null = 0)
bool linIn(const Exptree* n, const std::string& y, Exptree*& C, Exptree*& L) {
    if (freeOf(n, y)) {
        C = cloneTree(n);
        L = mkNum(0);
        return true;
    }
    if (isVar(n, y.c_str())) {
        C = mkNum(0);
        L = mkNum(1);
        return true;
    }
    if (n->t == Exptree::T::Func && n->var == op::ADD) {
        C = mkNum(0);
        L = mkNum(0);
        for (const Exptree* ch : n->child) {
            Exptree *ci = nullptr, *li = nullptr;
            if (!linIn(ch, y, ci, li)) {
                if (ci) freeTree(ci);
                if (li) freeTree(li);
                freeTree(C);
                freeTree(L);
                return false;
            }
            if (!ci) ci = mkNum(0);
            if (!li) li = mkNum(0);
            C = mkFunc(op::ADD, {C, ci});
            L = mkFunc(op::ADD, {L, li});
        }
        return true;
    }
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        const Exptree* ych = nullptr;
        std::vector<const Exptree*> fch;
        for (const Exptree* ch : n->child) {
            if (freeOf(ch, y)) fch.push_back(ch);
            else if (!ych) ych = ch;
            else return false;  // y*y or worse
        }
        if (!ych) return false;
        Exptree *ci = nullptr, *li = nullptr;
        if (!linIn(ych, y, ci, li)) return false;
        std::vector<Exptree*> fcopy;
        for (const Exptree* ch : fch) fcopy.push_back(cloneTree(ch));
        Exptree* F = joinMul(std::move(fcopy));
        if (!ci) ci = mkNum(0);
        if (!li) li = mkNum(0);
        C = mkFunc(op::MUL, {ci, cloneTree(F)});
        L = mkFunc(op::MUL, {li, F});
        return true;
    }
    if (n->t == Exptree::T::Func && n->var == op::DIV) {
        if (!freeOf(n->child[1], y)) return false;
        Exptree *ci = nullptr, *li = nullptr;
        if (!linIn(n->child[0], y, ci, li)) return false;
        if (!ci) ci = mkNum(0);
        if (!li) li = mkNum(0);
        C = mkFunc(op::DIV, {ci, cloneTree(n->child[1])});
        L = mkFunc(op::DIV, {li, cloneTree(n->child[1])});
        return true;
    }
    return false;
}

/**
 *  @brief Solve y' = C(x) + L(x)*y.
 *  @details Homogeneous: y = c_1*exp(int L dx).  Inhomogeneous: integrating
 *           factor mu = exp(int(-L) dx), y = (int mu*C dx)/mu + c_1/mu.
 *           Consumes C and L.  Returns {} when an integral is out of reach.
 */
std::vector<Exptree*> solveLinearFirst(Exptree* C, Exptree* L,
                                       const std::string& x) {
    std::vector<Exptree*> sol;
    C = simplify(C);
    L = simplify(L);
    bool cZero = isNum(C) && C->num.isZero();
    Exptree* IL = integrate(cloneTree(L), x);           // int L dx
    Exptree* P = simplify(mkFunc(op::MUL, {mkNum(-1), L}));  // P = -L, consumes L
    if (!IL) {
        freeTree(C);
        freeTree(P);
        return {};
    }
    if (cZero) {
        freeTree(C);
        sol.push_back(simplify(
            mkFunc(op::MUL, {mkVar("c_1"), mkFunc(op::EXP, {IL})})));
        freeTree(P);
        return sol;
    }
    Exptree* IP = integrate(cloneTree(P), x);
    if (!IP) {
        freeTree(IL);
        freeTree(P);
        freeTree(C);
        return {};
    }
    Exptree* mu = simplify(mkFunc(op::EXP, {IP}));  // consumes IP
    Exptree* IC = integrate(simplify(mkFunc(op::MUL, {cloneTree(mu), C})), x);
    // C consumed by simplify(mul); mu kept for the two divisions below
    if (!IC) {
        freeTree(mu);
        freeTree(IL);
        freeTree(P);
        return {};
    }
    // divide IC by mu term-wise so each quotient can cancel exp factors
    std::vector<Exptree*> ics;
    flattenAddNodes(IC, ics);
    std::vector<Exptree*> qts;
    for (Exptree* t : ics)
        qts.push_back(simplify(mkFunc(op::DIV, {t, cloneTree(mu)})));
    Exptree* t1 = simplify(joinAdd(std::move(qts)));
    Exptree* t2 = simplify(mkFunc(op::DIV, {mkVar("c_1"), mu}));  // consumes mu
    sol.push_back(simplify(mkFunc(op::ADD, {t1, t2})));
    freeTree(IL);
    freeTree(P);
    return sol;
}

// ---------------- first-order: separable ----------------

/**
 *  @brief Solve y' = R(x,y) by separation of variables.
 *  @details Requires R = N/D with N, D polynomials in y that each factor as
 *           X(x)*Y(y).  Returns the implicit solution
 *           int(Y_D/Y_N) dy - int(X_N/X_D) dx  (= arbitrary constant).
 *           Consumes R.  Returns {} when R is not separable.
 */
std::vector<Exptree*> solveSeparable(Exptree* R, const std::string& y,
                                     const std::string& x) {
    R = normalizeRat(R);
    std::vector<Exptree*> Ncs, Dcs;
    bool ok;
    if (R->t == Exptree::T::Func && R->var == op::DIV) {
        ok = toYPoly(R->child[0], y, Ncs) && toYPoly(R->child[1], y, Dcs);
    } else {
        ok = toYPoly(R, y, Ncs);
        if (ok) Dcs.push_back(mkNum(1));
    }
    freeTree(R);
    if (!ok) {
        freeVec(Ncs);
        freeVec(Dcs);
        return {};
    }
    // numerator identically zero: y' = 0 -> y = c_1
    bool nZero = true;
    for (Exptree* c : Ncs)
        if (!zeroNode(c)) { nZero = false; break; }
    if (nZero) {
        freeVec(Ncs);
        freeVec(Dcs);
        return {mkVar("c_1")};
    }
    Exptree *Xn = nullptr, *Xd = nullptr;
    Poly YNp, YDp;
    bool f1 = factorXY(Ncs, Xn, YNp);
    bool f2 = factorXY(Dcs, Xd, YDp);
    freeVec(Ncs);
    freeVec(Dcs);
    if (!f1 || !f2) {
        if (Xn) freeTree(Xn);
        if (Xd) freeTree(Xd);
        return {};
    }
    Exptree* X = simplify(mkFunc(op::DIV, {Xn, Xd}));
    Exptree* YNt = fromPoly(YNp, y);
    Exptree* YDt = fromPoly(YDp, y);
    Exptree* ratio = simplify(mkFunc(op::DIV, {YDt, YNt}));
    Exptree* leftInt = integrate(ratio, y);   // consumes ratio (kept on failure)
    Exptree* rightInt = integrate(X, x);      // consumes X (kept on failure)
    if (!leftInt) {
        if (rightInt) freeTree(rightInt);
        freeTree(ratio);
        return {};
    }
    if (!rightInt) {
        freeTree(leftInt);
        freeTree(X);
        return {};
    }
    Exptree* imp = simplify(
        mkFunc(op::ADD, {leftInt, mkFunc(op::MUL, {mkNum(-1), rightInt})}));
    return {imp};
}

// ---------------- first-order driver ----------------

std::vector<Exptree*> dsolveFirst(Exptree* e, const std::string& y,
                                  const std::string& x) {
    // isolate the single diff factor: e = A(x,y)*y' + B(x,y)
    std::vector<Exptree*> terms;
    flattenAddNodes(e, terms);
    std::vector<Exptree*> aTs, bTs;
    bool isolable = true;
    for (Exptree* t : terms) {
        std::vector<Exptree*> facs;
        flattenMulNodes(t, facs);
        int cnt = 0;
        Exptree* D = nullptr;
        std::vector<Exptree*> rest;
        bool bad = false;
        for (Exptree* f : facs) {
            int o = diffOrder(f, y, x);
            if (o > 0) {
                cnt++;
                if (cnt > 1) rest.push_back(f);
                else D = f;
            } else if (f->t == Exptree::T::Func && f->var == op::POW &&
                       diffOrder(f->child[0], y, x) > 0) {
                bad = true;
                rest.push_back(f);
            } else {
                rest.push_back(f);
            }
        }
        if (bad || cnt > 1) {
            if (D) freeTree(D);
            freeVec(rest);
            isolable = false;
            continue;  // drain remaining terms so no node leaks
        }
        if (cnt == 1) {
            aTs.push_back(joinMul(std::move(rest)));
            freeTree(D);
        } else {
            bTs.push_back(joinMul(std::move(rest)));
        }
    }
    if (!isolable) {
        freeVec(aTs);
        freeVec(bTs);
        return {};
    }
    Exptree* A = simplify(joinAdd(std::move(aTs)));
    Exptree* B = simplify(joinAdd(std::move(bTs)));
    if (isNum(A) && A->num.isZero()) {
        freeTree(A);
        freeTree(B);
        return {};
    }
    // y' = R = -B/A
    Exptree* R = simplify(
        mkFunc(op::DIV, {mkFunc(op::MUL, {mkNum(-1), B}), A}));
    // strategy 1: linear in y
    Exptree *C = nullptr, *L = nullptr;
    if (linIn(R, y, C, L)) {
        freeTree(R);
        return solveLinearFirst(C, L, x);
    }
    // strategy 2: separable
    return solveSeparable(R, y, x);
}

// ---------------- atom decomposition (undetermined coefficients) ----------------

/**
 *  @brief Decompose a simplified sum into map<canonical core, numeric coeff>.
 *  @details Each additive term is split into a numeric coefficient and a
 *           canonical core (remaining factors sorted by printed form).
 *           Consumes e.
 */
void atomizeRec(Exptree* t, Rational coeff, std::map<std::string, Rational>& out) {
    // consumes t; distributes over sums (incl. MUL(-1, ADD) shapes) so the
    // canonical cores of operator images match the target's cores
    if (isNum(t)) {
        out[""] += coeff * t->num;
        g_pool().free(t);
        return;
    }
    if (t->t == Exptree::T::Func && t->var == op::ADD) {
        for (Exptree* ch : t->child) atomizeRec(ch, coeff, out);
        t->child.clear();
        g_pool().free(t);
        return;
    }
    if (t->t == Exptree::T::Func && t->var == op::MUL) {
        Rational k = coeff;
        std::vector<Exptree*> rest;
        for (Exptree* f : t->child) {
            if (isNum(f)) {
                k *= f->num;
                g_pool().free(f);
            } else {
                rest.push_back(f);
            }
        }
        t->child.clear();
        g_pool().free(t);
        for (size_t i = 0; i < rest.size(); ++i) {
            if (rest[i]->t == Exptree::T::Func && rest[i]->var == op::ADD) {
                Exptree* add = rest[i];
                rest.erase(rest.begin() + static_cast<long>(i));
                for (Exptree* ch : add->child) {
                    std::vector<Exptree*> r2 = rest;
                    r2.push_back(ch);
                    atomizeRec(joinMul(std::move(r2)), k, out);
                }
                add->child.clear();
                g_pool().free(add);
                return;
            }
        }
        if (rest.empty()) {
            out[""] += k;
            return;
        }
        // canonical factor order: the printed form is the normalized key, so
        // x*y and y*x collapse to the same core. Print once per factor
        // instead of once per comparison.
        std::vector<std::pair<std::string, Exptree*>> keyed;
        keyed.reserve(rest.size());
        for (Exptree* f : rest) keyed.push_back({printTree(f), f});
        std::sort(keyed.begin(), keyed.end(),
                  [](const std::pair<std::string, Exptree*>& a,
                     const std::pair<std::string, Exptree*>& b) {
                      return a.first > b.first;
                  });
        std::vector<Exptree*> ordered;
        ordered.reserve(keyed.size());
        for (auto& kv : keyed) ordered.push_back(kv.second);
        Exptree* core = joinMul(std::move(ordered));
        std::string key = printTree(core);
        freeTree(core);
        out[key] += k;
        return;
    }
    if (t->t == Exptree::T::Func && t->var == op::DIV &&
        t->child[0]->t == Exptree::T::Func && t->child[0]->var == op::ADD) {
        Exptree* add = t->child[0];
        Exptree* den = t->child[1];
        for (Exptree* ch : add->child)
            atomizeRec(mkFunc(op::DIV, {ch, cloneTree(den)}), coeff, out);
        add->child.clear();
        g_pool().free(add);
        freeTree(den);
        t->child.clear();
        g_pool().free(t);
        return;
    }
    std::string key = printTree(t);
    freeTree(t);
    out[key] += coeff;
}

std::map<std::string, Rational> atomize(Exptree* e) {
    std::map<std::string, Rational> out;
    atomizeRec(e, Rational(1), out);
    return out;
}

// apply the constant-coefficient operator a*D^2 + b*D + c to g (fresh tree)
Exptree* applyL(const Exptree* g, const Rational& a, const Rational& b,
                const Rational& c, const std::string& x) {
    Exptree* d1 = differentiate(cloneTree(g), x);
    Exptree* d2 = differentiate(cloneTree(d1), x);
    return simplify(mkFunc(op::ADD, {
        mkFunc(op::MUL, {mkNum(a), d2}),
        mkFunc(op::MUL, {mkNum(b), d1}),
        mkFunc(op::MUL, {mkNum(c), cloneTree(g)})
    }));
}

Exptree* monomialTree(int k, const std::string& x) {
    if (k == 0) return mkNum(1);
    if (k == 1) return mkVar(x);
    return simplify(mkFunc(op::POW, {mkVar(x), mkNum((int64_t)k)}));
}

Exptree* expGen(const Rational& m, int s, const std::string& x) {
    Exptree* inner = m.isOne() ? mkVar(x)
                               : mkFunc(op::MUL, {mkNum(m), mkVar(x)});
    Exptree* g = mkFunc(op::EXP, {inner});
    if (s > 0) g = mkFunc(op::MUL, {monomialTree(s, x), g});
    return g;
}

Exptree* trigGen(const Rational& m, int s, const std::string& x, bool sine) {
    Exptree* inner = m.isOne() ? mkVar(x)
                               : mkFunc(op::MUL, {mkNum(m), mkVar(x)});
    Exptree* g = mkFunc(sine ? op::SIN : op::COS, {inner});
    if (s > 0) g = mkFunc(op::MUL, {monomialTree(s, x), g});
    return g;
}

// inner of exp(k*x): k rational or fail
bool expInner(const Exptree* u, const std::string& x, Rational& m) {
    if (isVar(u, x.c_str())) {
        m = Rational(1);
        return true;
    }
    if (u->t == Exptree::T::Func && u->var == op::MUL) {
        bool gotX = false;
        m = Rational(1);
        for (const Exptree* f : u->child) {
            if (isNum(f)) m *= f->num;
            else if (isVar(f, x.c_str()) && !gotX) gotX = true;
            else return false;
        }
        return gotX;
    }
    return false;
}

// t = coeff * exp(m*x)  ->  m, true
bool matchExpTerm(const Exptree* t, const std::string& x, Rational& m) {
    if (t->t == Exptree::T::Func && t->var == op::EXP)
        return expInner(t->child[0], x, m);
    if (t->t == Exptree::T::Func && t->var == op::MUL) {
        bool found = false;
        for (const Exptree* f : t->child) {
            if (isNum(f)) continue;
            if (!found && f->t == Exptree::T::Func && f->var == op::EXP) {
                if (!expInner(f->child[0], x, m)) return false;
                found = true;
            } else {
                return false;
            }
        }
        return found;
    }
    return false;
}

// t = coeff * sin(m*x) or coeff * cos(m*x) -> m, true
bool matchTrigTerm(const Exptree* t, const std::string& x, Rational& m) {
    auto innerOk = [&](const Exptree* u) { return expInner(u, x, m); };
    if (t->t == Exptree::T::Func &&
        (t->var == op::SIN || t->var == op::COS))
        return innerOk(t->child[0]);
    if (t->t == Exptree::T::Func && t->var == op::MUL) {
        bool found = false;
        for (const Exptree* f : t->child) {
            if (isNum(f)) continue;
            if (!found && f->t == Exptree::T::Func &&
                (f->var == op::SIN || f->var == op::COS)) {
                if (!innerOk(f->child[0])) return false;
                found = true;
            } else {
                return false;
            }
        }
        return found;
    }
    return false;
}

/// basis functions for the undetermined-coefficient ansatz of one f term
bool basisFor(const Exptree* t, const Rational& a, const Rational& b,
              const Rational& c, const std::string& x,
              std::vector<Exptree*>& gens) {
    int s0 = c.isZero() ? (b.isZero() ? 2 : 1) : 0;
    Poly P;
    if (toPoly(t, x, P)) {
        int d = (int)P.deg();
        for (int k = s0; k <= s0 + d; ++k) gens.push_back(monomialTree(k, x));
        return true;
    }
    Rational m;
    if (matchExpTerm(t, x, m)) {
        int s = 0;
        Rational v = a * m * m + b * m + c;
        if (v.isZero()) s = (a * m * Rational(2) + b).isZero() ? 2 : 1;
        gens.push_back(expGen(m, s, x));
        return true;
    }
    if (matchTrigTerm(t, x, m)) {
        int s = 0;
        Rational delta = b * b - a * c * Rational(4);
        if (delta.isNeg()) {
            Rational betaSq = (-delta) / (a * a * Rational(4));
            if (betaSq == m * m) s = 1;
        }
        gens.push_back(trigGen(m, s, x, false));
        gens.push_back(trigGen(m, s, x, true));
        return true;
    }
    return false;
}

/// solve the undetermined-coefficient system for one f term against gens
Exptree* solveUndetermined(const Exptree* t, const std::vector<Exptree*>& gens,
                           const Rational& a, const Rational& b,
                           const Rational& c, const std::string& x) {
    int n = (int)gens.size();
    std::map<std::string, Rational> tgt = atomize(cloneTree(t));
    std::vector<std::map<std::string, Rational>> Lg(n);
    std::set<std::string> keys;
    for (int j = 0; j < n; ++j) {
        Lg[j] = atomize(applyL(gens[j], a, b, c, x));
        for (const auto& kv : Lg[j]) keys.insert(kv.first);
    }
    for (const auto& kv : tgt) keys.insert(kv.first);
    std::vector<std::vector<Rational>> M;
    std::vector<Rational> rhs;
    for (const auto& key : keys) {
        std::vector<Rational> row;
        for (int j = 0; j < n; ++j) {
            auto it = Lg[j].find(key);
            row.push_back(it != Lg[j].end() ? it->second : Rational(0));
        }
        auto it = tgt.find(key);
        rhs.push_back(it != tgt.end() ? it->second : Rational(0));
        M.push_back(std::move(row));
    }
    std::vector<Rational> coef = solveLinearSystem(M, rhs);
    if (coef.empty()) return nullptr;
    std::vector<Exptree*> ts;
    for (int j = 0; j < n; ++j)
        if (!coef[j].isZero())
            ts.push_back(mkFunc(op::MUL, {mkNum(coef[j]), cloneTree(gens[j])}));
    return joinAdd(std::move(ts));  // empty -> numeric 0 particular part
}

/// particular solution for f(x) (consumed); nullptr when f is unsupported
Exptree* particular(Exptree* f, const Rational& a, const Rational& b,
                    const Rational& c, const std::string& x) {
    std::vector<Exptree*> terms;
    flattenAddNodes(f, terms);
    std::vector<Exptree*> acc;
    for (Exptree* t : terms) {
        std::vector<Exptree*> gens;
        if (!basisFor(t, a, b, c, x, gens)) {
            freeTree(t);
            freeVec(gens);
            freeVec(acc);
            return nullptr;
        }
        Exptree* contrib = solveUndetermined(t, gens, a, b, c, x);
        freeTree(t);
        freeVec(gens);
        if (!contrib) {
            freeVec(acc);
            return nullptr;
        }
        acc.push_back(contrib);
    }
    return joinAdd(std::move(acc));
}

// ---------------- second-order constant coefficients ----------------

std::vector<Exptree*> dsolveSecondConst(Exptree* e, const std::string& y,
                                        const std::string& x) {
    // collect a*y'' + b*y' + c*y + F(x) = 0 with numeric a, b, c
    Rational a(0), b(0), c(0);
    std::vector<Exptree*> fTs;
    bool ok = true;
    std::vector<Exptree*> terms;
    flattenAddNodes(e, terms);
    for (Exptree* t : terms) {
        std::vector<Exptree*> facs;
        flattenMulNodes(t, facs);
        Rational k(1);
        Exptree* D = nullptr;
        int dord = 0;
        int ycount = 0;
        std::vector<Exptree*> rest;
        for (Exptree* f : facs) {
            int o = diffOrder(f, y, x);
            if (o > 0) {
                if (D) { ok = false; rest.push_back(f); }
                else { D = f; dord = o; }
            } else if (isVar(f, y.c_str())) {
                ycount++;
                g_pool().free(f);  // counted; the node itself is not stored
            } else if (isNum(f)) {
                k *= f->num;
                g_pool().free(f);
            } else {
                rest.push_back(f);
            }
        }
        for (Exptree* f : rest)
            if (!freeOf(f, y)) ok = false;  // y^2, y*diff(y,x), sin(y)...
        if (ok && ycount > 1) ok = false;
        if (ok && (D || ycount == 1)) {
            if (!rest.empty()) {
                ok = false;  // non-numeric coefficient (variable-coefficient ODE)
            } else if (D) {
                if (dord == 1) b += k;
                else if (dord == 2) a += k;
                else ok = false;
                freeTree(D);
                D = nullptr;
            } else {
                c += k;
            }
        } else if (ok) {
            // x-only term -> inhomogeneity (keep its numeric coefficient!)
            if (!k.isOne()) rest.insert(rest.begin(), mkNum(k));
            fTs.push_back(joinMul(std::move(rest)));
        }
        if (D) freeTree(D);
        if (!ok) freeVec(rest);
    }
    if (!ok || a.isZero()) {
        freeVec(fTs);
        return {};
    }
    // RHS: f = -F where F = sum fTs (equation is a*y''+b*y'+c*y+F = 0)
    Exptree* F = simplify(joinAdd(std::move(fTs)));
    bool homo = isNum(F) && F->num.isZero();
    Exptree* ftree = nullptr;
    if (!homo) {
        ftree = simplify(mkFunc(op::MUL, {mkNum(-1), F}));
    } else {
        freeTree(F);
    }

    // homogeneous solution from the characteristic equation
    Rational delta = b * b - a * c * Rational(4);
    Exptree* yh = nullptr;
    if (delta.isNeg()) {
        Rational alpha = (-b) / (a * Rational(2));
        Rational betaSq = (-delta) / (a * a * Rational(4));
        Exptree* beta = simplify(mkFunc(op::SQRT, {mkNum(betaSq)}));
        Exptree* bx = mkFunc(op::MUL, {beta, mkVar(x)});
        Exptree* sum = mkFunc(op::ADD, {
            mkFunc(op::MUL, {mkVar("c_1"), mkFunc(op::COS, {cloneTree(bx)})}),
            mkFunc(op::MUL, {mkVar("c_2"), mkFunc(op::SIN, {bx})})
        });
        if (!alpha.isZero())
            sum = mkFunc(op::MUL, {mkFunc(op::EXP, {mkFunc(op::MUL, {mkNum(alpha), mkVar(x)})}), sum});
        yh = simplify(sum);
    } else if (delta.isZero()) {
        Rational r = (-b) / (a * Rational(2));
        Exptree* sum = mkFunc(op::ADD, {
            mkVar("c_1"),
            mkFunc(op::MUL, {mkVar("c_2"), mkVar(x)})
        });
        if (!r.isZero())
            sum = mkFunc(op::MUL, {mkFunc(op::EXP, {mkFunc(op::MUL, {mkNum(r), mkVar(x)})}), sum});
        yh = simplify(sum);
    } else {
        Exptree* sq = simplify(mkFunc(op::SQRT, {mkNum(delta)}));
        Exptree* r1 = simplify(mkFunc(op::DIV, {
            mkFunc(op::ADD, {mkNum(-b), cloneTree(sq)}), mkNum(a * Rational(2))}));
        Exptree* r2 = simplify(mkFunc(op::DIV, {
            mkFunc(op::SUB, {mkNum(-b), sq}), mkNum(a * Rational(2))}));
        yh = simplify(mkFunc(op::ADD, {
            mkFunc(op::MUL, {mkVar("c_1"),
                             mkFunc(op::EXP, {mkFunc(op::MUL, {r1, mkVar(x)})})}),
            mkFunc(op::MUL, {mkVar("c_2"),
                             mkFunc(op::EXP, {mkFunc(op::MUL, {r2, mkVar(x)})})})
        }));
    }

    Exptree* yp = nullptr;
    if (!homo) {
        yp = particular(ftree, a, b, c, x);  // consumes ftree
        if (!yp) {
            freeTree(yh);
            return {};
        }
    }
    Exptree* sol = yp ? simplify(mkFunc(op::ADD, {yh, yp})) : yh;
    return {sol};
}

} // namespace

std::vector<Exptree*> dsolveZero(Exptree* e, const std::string& y,
                                 const std::string& x) {
    if (!e) return {};
    // diff(y,x) is the unknown-derivative symbol here; keep it opaque while
    // every internal simplify() call normalises the rest of the equation.
    PreserveDiffGuard diffGuard;
    e = simplify(e);
    int best = 0;
    bool valid = true;
    diffOrderWalk(e, y, x, best, valid);
    if (!valid) {
        freeTree(e);
        return {};
    }
    if (best == 1) return dsolveFirst(e, y, x);
    if (best == 2) return dsolveSecondConst(e, y, x);
    freeTree(e);
    return {};
}

std::vector<Exptree*> dsolve(Exptree* eq, const std::string& y,
                             const std::string& x) {
    if (!eq) return {};
    if (eq->t == Exptree::T::Func && eq->var == "=" && eq->child.size() == 2) {
        Exptree* d = mkFunc(op::SUB, {eq->child[0], eq->child[1]});
        eq->child.clear();
        g_pool().free(eq);
        return dsolveZero(d, y, x);
    }
    return dsolveZero(eq, y, x);
}

} // namespace CAS
