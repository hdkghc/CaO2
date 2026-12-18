/** @file /src/complex.cpp
 *  @brief Complex number arithmetic and mixed-type coercion ladder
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
#include "cas/complex.hpp"

#include "cas/simplify.hpp"

namespace CAS {

namespace {

constexpr int64_t COMPLEX_POW_MAX = 32;

bool isComplexNodeI(const Exptree* e) {
    return e && e->t == Exptree::T::Func && e->var == op::COMPLEX && e->child.size() == 2;
}

/// exact rational (re, im) when available
bool complexValue(const Exptree* e, Rational& re, Rational& im) {
    if (isNum(e)) {
        re = e->num;
        im = Rational(0);
        return true;
    }
    if (isComplexNodeI(e) && isNum(e->child[0]) && isNum(e->child[1])) {
        re = e->child[0]->num;
        im = e->child[1]->num;
        return true;
    }
    return false;
}

Exptree* mkComplexTrees(Exptree* re, Exptree* im) {
    // consumes both; collapses to re when im == 0
    if (isNum(im) && im->num.isZero()) {
        g_pool().free(im);
        return re;
    }
    return mkFunc(op::COMPLEX, {re, im});
}

/// (a1 + b1 i) * (a2 + b2 i) with exact rationals
Exptree* complexMulRat(const Rational& a1, const Rational& b1, const Rational& a2,
                       const Rational& b2) {
    return mkComplexTrees(mkNum(a1 * a2 - b1 * b2), mkNum(a1 * b2 + b1 * a2));
}

/// negate an owned tree via exact fold or symbolic -1 *
Exptree* negateTree(Exptree* t) {
    if (isNum(t)) {
        Rational v = -t->num;
        g_pool().free(t);
        return mkNum(v);
    }
    return simplify(mkFunc(op::MUL, {mkNum(-1), t}));
}

/// add two owned trees, exact-folding when both numeric
Exptree* addTrees(Exptree* a, Exptree* b) {
    if (isNum(a) && isNum(b)) {
        Rational v = a->num + b->num;
        g_pool().free(a);
        g_pool().free(b);
        return mkNum(v);
    }
    return simplify(mkFunc(op::ADD, {a, b}));
}

Exptree* mulTrees(Exptree* a, Exptree* b) {
    if (isNum(a) && isNum(b)) {
        Rational v = a->num * b->num;
        g_pool().free(a);
        g_pool().free(b);
        return mkNum(v);
    }
    return simplify(mkFunc(op::MUL, {a, b}));
}

/// elementwise complex * structure (vector or matrix); consumes both
Exptree* scaleStructureComplex(Exptree* c, Exptree* s) {
    auto elem = [&](Exptree* e) -> Exptree* {
        // complex * complex element
        Rational r1, i1, r2, i2;
        if (complexValue(c, r1, i1) && complexValue(e, r2, i2))
            return complexMulRat(r1, i1, r2, i2);
        return mulTrees(cloneTree(c), e);
    };
    Exptree* out;
    if (s->t == Exptree::T::Func && s->var == op::LIST) {
        std::vector<Exptree*> elems;
        for (Exptree* ch : s->child) elems.push_back(elem(ch));
        out = mkFuncVec(op::LIST, std::move(elems));
    } else if (s->t == Exptree::T::Func && s->var == op::MATRIX) {
        std::vector<Exptree*> rows;
        for (Exptree* row : s->child) {
            std::vector<Exptree*> elems;
            for (Exptree* ch : row->child) elems.push_back(elem(ch));
            rows.push_back(mkFuncVec(op::LIST, std::move(elems)));
        }
        out = mkFuncVec(op::MATRIX, std::move(rows));
    } else {
        out = mulTrees(cloneTree(c), s);  // plain scalar
    }
    freeTree(c);
    return out;
}

} // namespace

bool isComplexNode(const Exptree* e) { return isComplexNodeI(e); }

Exptree* simplifyComplexFunc(const std::string& f, const std::vector<Exptree*>& args) {
    // ---- construction: complex(re, im)
    if (f == op::COMPLEX && args.size() == 2) {
        // complex(0, 1) -> i ; complex(0, -1) -> -i
        if (isNum(args[0]) && args[0]->num.isZero() && isNum(args[1]) &&
            args[1]->num.isOne()) {
            g_pool().free(args[0]);
            g_pool().free(args[1]);
            return mkVar("i");
        }
        if (isNum(args[0]) && args[0]->num.isZero() && isNum(args[1]) &&
            args[1]->num == Rational(-1)) {
            g_pool().free(args[0]);
            g_pool().free(args[1]);
            return mkFunc(op::MUL, {mkNum(-1), mkVar("i")});
        }
        // complex(re, 0) -> re
        if (isNum(args[1]) && args[1]->num.isZero()) {
            g_pool().free(args[1]);
            return args[0];
        }
        return nullptr;  // keep complex(re, im)
    }
    if (f == op::CONJ && args.size() == 1) {
        if (isComplexNodeI(args[0])) {
            Exptree* im = negateTree(args[0]->child[1]);
            Exptree* re = args[0]->child[0];
            args[0]->child.clear();
            g_pool().free(args[0]);
            return mkComplexTrees(re, im);
        }
        if (isNum(args[0])) return args[0];  // conj of a real is itself
        return nullptr;
    }
    if (f == op::REALPART && args.size() == 1) {
        if (isComplexNodeI(args[0])) {
            Exptree* re = args[0]->child[0];
            args[0]->child.clear();
            g_pool().free(args[0]);
            return re;
        }
        if (isNum(args[0])) return args[0];
        return nullptr;
    }
    if (f == op::IMAGPART && args.size() == 1) {
        if (isComplexNodeI(args[0])) {
            Exptree* im = args[0]->child[1];
            args[0]->child.clear();
            g_pool().free(args[0]);
            return im;
        }
        if (isNum(args[0])) {
            g_pool().free(args[0]);
            return mkNum(0);
        }
        return nullptr;
    }
    if (f == op::ABS && args.size() == 1 && isComplexNodeI(args[0])) {
        // |a + bi| = sqrt(a^2 + b^2)
        Exptree* re = args[0]->child[0];
        Exptree* im = args[0]->child[1];
        args[0]->child.clear();
        g_pool().free(args[0]);
        return simplify(mkFunc(op::SQRT,
            {mkFunc(op::ADD, {mkFunc(op::MUL, {cloneTree(re), re}),
                              mkFunc(op::MUL, {cloneTree(im), im})})}));
    }
    return nullptr;
}

Exptree* simplifySumComplexHook(std::vector<Exptree*>& args) {
    bool any = false;
    for (Exptree* a : args) {
        if (isComplexNodeI(a)) any = true;
        // matrices are the matrix module's business
        if (a->t == Exptree::T::Func && a->var == op::MATRIX) return nullptr;
    }
    if (!any) return nullptr;

    // pre-validate vector shapes before consuming anything
    size_t vecN = 0;
    bool haveVec = false;
    for (Exptree* a : args) {
        if (a->t == Exptree::T::Func && a->var == op::LIST) {
            if (!haveVec) {
                vecN = a->child.size();
                haveVec = true;
            } else if (a->child.size() != vecN) {
                return nullptr;  // shape mismatch: keep whole sum symbolic
            }
        }
    }

    // fold all complex terms into one acc = complex(sumRe, sumIm)
    std::vector<Exptree*> res, ims;
    std::vector<size_t> vidx;
    for (size_t i = 0; i < args.size(); ++i) {
        Exptree* a = args[i];
        if (isComplexNodeI(a)) {
            res.push_back(a->child[0]);
            ims.push_back(a->child[1]);
            a->child.clear();
            g_pool().free(a);
            args[i] = nullptr;
        } else if (a->t == Exptree::T::Func && a->var == op::LIST) {
            vidx.push_back(i);  // handled below (complex -> vector broadcast)
        } else {
            res.push_back(a);   // real / symbolic scalar term
            ims.push_back(mkNum(0));
            args[i] = nullptr;
        }
    }
    Exptree* re = res.size() == 1 ? res[0] : mkFuncVec(op::ADD, std::move(res));
    Exptree* im = ims.size() == 1 ? ims[0] : mkFuncVec(op::ADD, std::move(ims));
    Exptree* acc = mkComplexTrees(simplify(re), simplify(im));

    // broadcast complex + real constants onto vectors (complex -> vector ladder)
    if (haveVec) {
        size_t n = vecN;
        Exptree* v = nullptr;
        size_t vSlot = args.size();
        for (size_t kk : vidx) {
            if (!v) {
                v = args[kk];
                vSlot = kk;
            } else {
                Exptree* w = args[kk];
                std::vector<Exptree*> elems;
                for (size_t j = 0; j < n; ++j)
                    elems.push_back(simplify(mkFunc(op::ADD,
                        {cloneTree(v->child[j]), cloneTree(w->child[j])})));
                freeTree(v);
                freeTree(w);
                v = mkFuncVec(op::LIST, std::move(elems));
            }
            args[kk] = nullptr;
        }
        std::vector<Exptree*> elems;
        for (Exptree* e : v->child)
            elems.push_back(simplify(mkFunc(op::ADD, {cloneTree(acc), e})));
        freeTree(v);
        freeTree(acc);
        args[vSlot] = mkFuncVec(op::LIST, std::move(elems));
        // compact and fall through with remaining scalar terms
        std::vector<Exptree*> kept;
        for (Exptree* a : args)
            if (a) kept.push_back(a);
        args.swap(kept);
        return nullptr;
    }

    args.clear();
    return simplify(acc);
}

Exptree* simplifyProductComplexHook(std::vector<Exptree*>& args) {
    // gather factors
    std::vector<Exptree*> complexes, structs, others;
    for (Exptree* a : args) {
        if (isComplexNodeI(a)) complexes.push_back(a);
        else if (a->t == Exptree::T::Func &&
                 (a->var == op::LIST || a->var == op::MATRIX))
            structs.push_back(a);
        else others.push_back(a);
    }
    if (complexes.empty()) return nullptr;
    if (structs.size() > 1) return nullptr;  // let the matrix hook fold structures first

    // numeric complex * numeric scalar folds exactly
    Rational are(1), aim(0);
    bool allNum = true;
    for (Exptree* c : complexes) {
        Rational r, i;
        if (complexValue(c, r, i)) {
            Rational nr = are * r - aim * i;
            Rational ni = are * i + aim * r;
            are = nr;
            aim = ni;
        } else {
            allNum = false;
        }
    }
    for (Exptree* o : others) {
        if (isNum(o)) {
            Rational nr = are * o->num;
            Rational ni = aim * o->num;
            are = nr;
            aim = ni;
        } else {
            allNum = false;
        }
    }

    if (structs.empty()) {
        if (!allNum) return nullptr;  // symbolic complex product: normal path
        for (Exptree* t : complexes) freeTree(t);
        for (Exptree* t : others) freeTree(t);
        args.clear();
        return mkComplexTrees(mkNum(are), mkNum(aim));
    }

    // exactly one vector/matrix structure: elementwise application
    Exptree* s = structs[0];
    Exptree* c;
    if (allNum) {
        for (Exptree* t : complexes) freeTree(t);
        for (Exptree* t : others) freeTree(t);
        args.clear();
        c = mkComplexTrees(mkNum(are), mkNum(aim));
    } else {
        // symbolic complex: multiply the complex factors into one tree
        Exptree* acc = complexes[0];
        for (size_t i = 1; i < complexes.size(); ++i) acc = mkFunc(op::MUL, {acc, complexes[i]});
        for (Exptree* o : others) acc = mkFunc(op::MUL, {acc, o});
        args.clear();  // ownership moved into acc / s
        c = simplify(acc);
    }
    return scaleStructureComplex(c, s);
}

Exptree* simplifyDivComplexHook(Exptree* a, Exptree* b) {
    bool ac = isComplexNodeI(a), bc = isComplexNodeI(b);
    if (!ac && !bc) return nullptr;
    Rational ar, ai, br, bi;
    // real/complex or complex/complex with exact values
    if (complexValue(a, ar, ai) && complexValue(b, br, bi)) {
        Rational den = br * br + bi * bi;
        if (den.isZero()) return nullptr;  // division by zero: keep as is
        Rational re = (ar * br + ai * bi) / den;
        Rational im = (ai * br - ar * bi) / den;
        freeTree(a);
        freeTree(b);
        return simplify(mkComplexTrees(mkNum(re), mkNum(im)));
    }
    // complex / numeric real: divide components
    if (ac && isNum(b) && !b->num.isZero()) {
        Rational inv = Rational(1) / b->num;
        Exptree* re = simplify(mkFunc(op::MUL, {mkNum(inv), a->child[0]}));
        Exptree* im = simplify(mkFunc(op::MUL, {mkNum(inv), a->child[1]}));
        a->child.clear();
        g_pool().free(a);
        g_pool().free(b);
        return mkComplexTrees(re, im);
    }
    return nullptr;
}

Exptree* simplifyPowComplexHook(Exptree* base, Exptree* exp) {
    // i^n cycle
    if (base->t == Exptree::T::Var && base->var == "i" && isNum(exp) && exp->num.isInt()) {
        int64_t n = exp->num.num.toInt64();
        if (n >= -1000 && n <= 1000) {
            g_pool().free(base);
            g_pool().free(exp);
            int m = (int)((n % 4 + 4) % 4);
            switch (m) {
                case 0: return mkNum(1);
                case 1: return mkVar("i");
                case 2: return mkNum(-1);
                default: return mkFunc(op::MUL, {mkNum(-1), mkVar("i")});
            }
        }
        return nullptr;
    }
    // complex(a, b)^n, exact numeric components, 0 <= n <= 32
    if (isComplexNodeI(base) && isNum(exp) && exp->num.isInt() && exp->num.sgn() >= 0) {
        int64_t n = exp->num.num.toInt64();
        if (n > COMPLEX_POW_MAX) return nullptr;
        Rational ar, ai;
        if (!complexValue(base, ar, ai)) return nullptr;
        g_pool().free(base);
        g_pool().free(exp);
        Rational ar2 = ar, ai2 = ai;
        for (int64_t k = 1; k < n; ++k) {
            Rational nr = ar2 * ar - ai2 * ai;
            Rational ni = ar2 * ai + ai2 * ar;
            ar2 = nr;
            ai2 = ni;
        }
        return simplify(mkComplexTrees(mkNum(ar2), mkNum(ai2)));
    }
    return nullptr;
}

} // namespace CAS
