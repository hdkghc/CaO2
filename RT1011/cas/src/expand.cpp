/** @file /src/expand.cpp
 *  @brief Polynomial expansion implementation for the CAS module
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
#include "cas/expand.hpp"

#include <algorithm>
#include <cstring>
#include <utility>
#include <vector>

#include "cas/simplify.hpp"

namespace CAS {

namespace {

// ---------------------------------------------------------------------------
// Monomial fast path
// ---------------------------------------------------------------------------
// A product in expand() is almost always a monomial: rational coefficient
// times a few variable powers. Routing those through the full simplify()
// costs ~10 heap allocations each; on (x+y)^12 that is tens of thousands.
// This fixed-capacity representation keeps the whole multiply on the stack.

constexpr int kMaxVars = 8;
constexpr int kMaxName = 16;

struct Monomial {
    Rational coeff;
    char vars[kMaxVars][kMaxName];  // owned storage: survives freeTree()
    int exps[kMaxVars];
    int n = 0;
};

/// parse a (possibly MUL-wrapped) tree into a monomial, no heap allocation
bool toMonomial(const Exptree* e, Monomial& m) {
    m.n = 0;
    m.coeff = Rational(1);
    if (!e) return false;
    const Exptree* nodes[64];
    int count = 0;
    auto collect = [&](const Exptree* n, auto& self) -> bool {
        if (!n || count >= 64) return false;
        if (n->t == Exptree::T::Func && n->var == op::MUL) {
            for (const Exptree* ch : n->child)
                if (!self(ch, self)) return false;
            return true;
        }
        nodes[count++] = n;
        return true;
    };
    if (!collect(e, collect)) return false;

    for (int i = 0; i < count; ++i) {
        const Exptree* n = nodes[i];
        if (isNum(n)) {
            m.coeff = m.coeff * n->num;
            continue;
        }
        int64_t exp = 1;
        const Exptree* base = n;
        if (n->t == Exptree::T::Func && n->var == op::POW && n->child.size() == 2 &&
            isNum(n->child[1]) && n->child[1]->num.isInt() &&
            !n->child[1]->num.isNeg()) {
            exp = n->child[1]->num.num.toInt64();
            base = n->child[0];
        }
        if (base->t != Exptree::T::Var || exp <= 0 ||
            base->var.size() >= kMaxName) return false;
        int slot = -1;
        for (int k = 0; k < m.n; ++k)
            if (std::strcmp(m.vars[k], base->var.c_str()) == 0) { slot = k; break; }
        if (slot < 0) {
            if (m.n >= kMaxVars) return false;
            slot = m.n++;
            std::strncpy(m.vars[slot], base->var.c_str(), kMaxName - 1);
            m.vars[slot][kMaxName - 1] = '\0';
            m.exps[slot] = 0;
        }
        m.exps[slot] += static_cast<int>(exp);
    }
    return !m.coeff.isZero();
}

/// build a tree from a monomial (nodes come from the pool, not the heap)
Exptree* monomialToTree(const Monomial& m) {
    if (m.n == 0) return mkNum(m.coeff);
    std::vector<Exptree*> facs;
    facs.reserve(m.n + 1);
    if (!m.coeff.isOne()) facs.push_back(mkNum(m.coeff));
    for (int k = 0; k < m.n; ++k) {
        if (m.exps[k] == 1) facs.push_back(mkVar(m.vars[k]));
        else facs.push_back(mkFunc(op::POW, {
            mkVar(m.vars[k]), mkNum(static_cast<int64_t>(m.exps[k]))}));
    }
    if (facs.size() == 1) return facs[0];
    // fold into a left-deep MUL chain without a converting allocation
    Exptree* r = facs[0];
    for (size_t i = 1; i < facs.size(); ++i) r = mkFunc(op::MUL, {r, facs[i]});
    return r;
}

/// multiply two trees when both are monomials; consumes x and y
Exptree* multiplyMonomials(Exptree* x, Exptree* y) {
    Monomial mx, my;
    if (!toMonomial(x, mx) || !toMonomial(y, my)) {
        // the caller passed owned clones; release them before declining so
        // the non-monomial fallback can start from a clean pool
        freeTree(x);
        freeTree(y);
        return nullptr;
    }
    mx.coeff = mx.coeff * my.coeff;
    for (int k = 0; k < my.n; ++k) {
        int slot = -1;
        for (int j = 0; j < mx.n; ++j)
            if (std::strcmp(mx.vars[j], my.vars[k]) == 0) { slot = j; break; }
        if (slot < 0) {
            if (mx.n >= kMaxVars) return nullptr;
            std::strncpy(mx.vars[mx.n], my.vars[k], kMaxName - 1);
            mx.vars[mx.n][kMaxName - 1] = '\0';
            mx.exps[mx.n] = my.exps[k];
            ++mx.n;
        } else {
            mx.exps[slot] += my.exps[k];
        }
    }
    freeTree(x);
    freeTree(y);
    return monomialToTree(mx);
}

// merge like terms in an accumulating term list (keeps expansion polynomial)
// consumes and returns a fresh list. Fast path: when every term is a
// monomial, merge by (variables, exponents) with no full simplify() call.
std::vector<Exptree*> mergeAcc(std::vector<Exptree*> acc) {
    if (acc.size() <= 1) return acc;

    // --- fast path: all monomials ---
    std::vector<Monomial> monos;
    monos.reserve(acc.size());
    bool allMono = true;
    for (Exptree* t : acc) {
        Monomial m;
        if (!toMonomial(t, m)) { allMono = false; break; }
        monos.push_back(m);
    }
    if (allMono) {
        // group by a canonical key: the variables sorted by name together
        // with their exponents. The key avoids the O(n^2) scan over the
        // accumulator (the dominant cost for (a+b+c+d+e+f)^6).
        std::vector<std::string> uniqKey;
        std::vector<Monomial> uniqMono;
        std::vector<Rational> uniqCoeff;
        for (const Monomial& m : monos) {
            // build the canonical key
            std::string key;
            key.reserve(m.n * (kMaxName + 8));
            int order[kMaxVars];
            for (int k = 0; k < m.n; ++k) order[k] = k;
            // insertion sort the variable slots by name (n <= 8)
            for (int i = 1; i < m.n; ++i) {
                int j = i;
                while (j > 0 && std::strcmp(m.vars[order[j - 1]], m.vars[order[j]]) > 0) {
                    int tmp = order[j - 1];
                    order[j - 1] = order[j];
                    order[j] = tmp;
                    --j;
                }
            }
            for (int k = 0; k < m.n; ++k) {
                key += m.vars[order[k]];
                key += ':';
                key += std::to_string(m.exps[order[k]]);
                key += ';';
            }
            bool found = false;
            for (size_t i = 0; i < uniqKey.size(); ++i) {
                if (uniqKey[i] == key) {
                    uniqCoeff[i] = uniqCoeff[i] + m.coeff;
                    found = true;
                    break;
                }
            }
            if (!found) {
                uniqKey.push_back(key);
                uniqMono.push_back(m);
                uniqCoeff.push_back(m.coeff);
            }
        }
        std::vector<Exptree*> out;
        out.reserve(uniqMono.size());
        for (size_t i = 0; i < uniqMono.size(); ++i) {
            if (uniqCoeff[i].isZero()) continue;
            Monomial m = uniqMono[i];
            m.coeff = uniqCoeff[i];
            out.push_back(monomialToTree(m));
        }
        for (Exptree* t : acc) freeTree(t);
        if (out.empty()) out.push_back(mkNum(0));
        return out;
    }

    // --- fallback: original simplify-based merge ---
    Exptree* sum = acc[0];
    for (size_t i = 1; i < acc.size(); ++i) sum = mkFunc(op::ADD, {sum, acc[i]});
    Exptree* s = simplify(sum);
    std::vector<Exptree*> out;
    std::vector<Exptree*> stack = {s};
    while (!stack.empty()) {
        Exptree* cur = stack.back();
        stack.pop_back();
        if (cur->t == Exptree::T::Func && cur->var == op::ADD) {
            for (auto it = cur->child.rbegin(); it != cur->child.rend(); ++it) stack.push_back(*it);
            cur->child.clear();
            g_pool().free(cur);
        } else if (cur->t == Exptree::T::Func && cur->var == op::SUB) {
            Exptree* negb = mkFunc(op::MUL, {mkNum(-1), cur->child[1]});
            Exptree* a = cur->child[0];
            cur->child.clear();
            g_pool().free(cur);
            stack.push_back(negb);
            stack.push_back(a);
        } else {
            out.push_back(cur);
        }
    }
    return out;
}

// multiply two lists of expressions (cartesian product, simplified results)
// inputs are consumed (freed)
std::vector<Exptree*> mulTermLists(std::vector<Exptree*> a, std::vector<Exptree*> b) {
    std::vector<Exptree*> out;
    out.reserve(a.size() * b.size());
        for (Exptree* x : a) {
        for (Exptree* y : b) {
            Exptree* prod;
            bool xOne = isNum(x) && x->num.isOne();
            bool yOne = isNum(y) && y->num.isOne();
            if (xOne) {
                prod = cloneTree(y);
            } else if (yOne) {
                prod = cloneTree(x);
            } else {
                // fast path: combine monomials without a full simplify()
                prod = multiplyMonomials(cloneTree(x), cloneTree(y));
                if (!prod)  // non-monomial fallback
                    prod = simplify(mkFunc(op::MUL, {cloneTree(x), cloneTree(y)}));
            }
            out.push_back(prod);
        }
    }
    for (Exptree* t : a) freeTree(t);
    for (Exptree* t : b) freeTree(t);
    return out;
}

// expand an expression into a sum of products (returns list of terms)
std::vector<Exptree*> expandTerms(Exptree* e) {
    std::vector<Exptree*> terms;
    if (e->t != Exptree::T::Func) {
        terms.push_back(e);
        return terms;
    }
    if (e->var == op::ADD) {
        for (Exptree* ch : e->child) {
            std::vector<Exptree*> sub = expandTerms(ch);
            for (Exptree* t : sub) terms.push_back(t);
        }
        e->child.clear();
        g_pool().free(e);
        return terms;
    }
    if (e->var == op::SUB) {
        // a - b: expand both sides, negate b's terms
        std::vector<Exptree*> l = expandTerms(e->child[0]);
        std::vector<Exptree*> r = expandTerms(e->child[1]);
        for (Exptree* t : l) terms.push_back(t);
        for (Exptree* t : r) terms.push_back(mkFunc(op::MUL, {mkNum(-1), t}));
        e->child.clear();
        g_pool().free(e);
        return terms;
    }
    if (e->var == op::MUL) {
        // expand each factor, then cartesian product
        std::vector<Exptree*> acc = {mkNum(1)};
        for (Exptree* f : e->child) {
            std::vector<Exptree*> fl = expandTerms(f);
            acc = mergeAcc(mulTermLists(std::move(acc), std::move(fl)));
        }
        e->child.clear();
        g_pool().free(e);
        return acc;
    }
    if (e->var == op::POW && e->child.size() == 2 && isNum(e->child[1]) &&
        e->child[1]->num.isInt() && !e->child[1]->num.isNeg()) {
        int64_t n = e->child[1]->num.num.toInt64();
        Exptree* base = e->child[0];
        g_pool().free(e->child[1]);  // exponent node is folded into n
        e->child.clear();
        g_pool().free(e);
        if (n == 0) {
            freeTree(base);
            terms.push_back(mkNum(1));
            return terms;
        }
        std::vector<Exptree*> bl = expandTerms(base);
        std::vector<Exptree*> acc = {mkNum(1)};
        for (int64_t i = 0; i < n; ++i) {
            std::vector<Exptree*> blc;
            blc.reserve(bl.size());
            for (Exptree* t : bl) blc.push_back(cloneTree(t));
            acc = mergeAcc(mulTermLists(std::move(acc), std::move(blc)));
        }
        for (Exptree* t : bl) freeTree(t);
        return acc;
    }
    // non-expanding node: expand arguments in place
    for (Exptree*& ch : e->child) {
        std::vector<Exptree*> sub = expandTerms(ch);
        if (sub.size() == 1) {
            ch = sub[0];
        } else {
            Exptree* sum = sub[0];
            for (size_t i = 1; i < sub.size(); ++i) sum = mkFunc(op::ADD, {sum, sub[i]});
            ch = simplify(sum);
        }
    }
    terms.push_back(e);
    return terms;
}

} // namespace

Exptree* expand(Exptree* e) {
    if (!e) return nullptr;
    std::vector<Exptree*> terms = expandTerms(e);
    Exptree* sum = terms[0];
    for (size_t i = 1; i < terms.size(); ++i) sum = mkFunc(op::ADD, {sum, terms[i]});
    return simplify(sum);
}

} // namespace CAS
