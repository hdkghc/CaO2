/** @file /src/simplify.cpp
 *  @brief Expression simplification implementation for the CAS module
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
#include "cas/matrix.hpp"
#include "cas/graph.hpp"
#include "cas/limit.hpp"
#include "cas/numbertheory.hpp"
#include "cas/analysis.hpp"
#include "cas/evalfunc.hpp"
#include "cas/eval.hpp"
#include "cas/simplify.hpp"
#include "cas/trig.hpp"
#include "cas/algebra.hpp"
#include "cas/factorpoly.hpp"
#include "cas/groebner.hpp"
#include "cas/latex.hpp"
#include "cas/linalg2.hpp"
#include "cas/series.hpp"
#include "cas/transforms.hpp"

#include <algorithm>
#include <map>
#include <utility>

#include "cas/printer.hpp"

namespace CAS {

namespace {

// When the ODE solver is active, diff(f, x) is an opaque derivative symbol
// and must survive simplification so diffOrderWalk can see it.
int g_preserveDiffDepth = 0;

// extract k, m such that n = k^2 * m with k maximal (m squarefree)
void factorSquares(const BigInt& n, BigInt& k, BigInt& m) {
    // Square decomposition using the number-theory factorizer (Pollard rho):
    // trial division up to sqrt(n) hung forever on 64-bit inputs.
    k = BigInt(1);
    m = n;
    if (m.sgn() <= 0 || m.isNaN() || m.isInf()) return;
    std::vector<std::pair<BigInt, int64_t>> facs = factorize(m);
    if (facs.empty()) return;  // n == 1
    k = BigInt(1);
    m = BigInt(1);
    for (const auto& pr : facs) {
        if (pr.second / 2 > 0) k = k * pr.first.pow(BigInt(pr.second / 2));
        if (pr.second & 1) m = m * pr.first;
    }
}

// simplify sqrt(r) for rational r, using p/q -> sqrt(p*q)/q
// returns nullptr when no square factor could be extracted
Exptree* simplifySqrtRat(const Rational& v) {
    if (v.isNeg()) {
        // sqrt(-r) -> sqrt(r) * i  (represent i as symbol "i")
        Exptree* inner = simplifySqrtRat(-v);
        if (!inner) return nullptr;
        return mkFunc(op::MUL, {inner, mkVar("i")});
    }
    BigInt p = v.num * v.den;
    BigInt k, m;
    factorSquares(p, k, m);
    BigInt q = v.den;
    if (k.isOne() && m == p) return nullptr;  // squarefree: nothing to do
    if (k.isOne()) {
        return mkFunc(op::SQRT, {mkNum(Rational(m, q))});
    }
    // k * sqrt(m/q)  ->  k/q' * sqrt(m*q) folded back by simplify
    Exptree* coeff = mkNum(Rational(std::move(k), q));
    Exptree* rad = mkFunc(op::SQRT, {mkNum(Rational(m * q))});
    return mkFunc(op::MUL, {coeff, rad});
}

// approximate polynomial degree of an expression (for term ordering)
int varDegree(const Exptree* n) {
    if (!n) return 0;
    if (n->t == Exptree::T::Var) return 1;
    if (n->t == Exptree::T::Num) return 0;
    if (n->var == op::POW && isNum(n->child[1]) && n->child[1]->num.isInt() &&
        !n->child[1]->num.isNeg()) {
        return varDegree(n->child[0]) * (int)n->child[1]->num.num.toInt64();
    }
    if (n->var == op::MUL || n->var == op::ADD || n->var == op::DIV) {
        int m = 0;
        for (const Exptree* ch : n->child) m = std::max(m, varDegree(ch));
        return m;
    }
    return 0;
}

Exptree* rebuildSum(std::vector<Exptree*> terms, const Rational& c) {
    // terms: non-constant simplified expressions (owned), c: constant term
    // order: degree descending, then lexicographic descending; constant last
    // cache the printed form once per term: sorting with a comparator that
    // calls printTree() would allocate a std::string on every comparison
    // (O(n log n) allocations instead of n).
    struct Keyed { std::string key; Exptree* tree; int deg; };
    std::vector<Keyed> keyed;
    keyed.reserve(terms.size());
    for (Exptree* t : terms) keyed.push_back({printTree(t), t, varDegree(t)});
    std::sort(keyed.begin(), keyed.end(),
              [](const Keyed& a, const Keyed& b) {
                  if (a.deg != b.deg) return a.deg > b.deg;
                  return a.key > b.key;
              });
    terms.clear();
    for (auto& kv : keyed) terms.push_back(kv.tree);
    std::vector<Exptree*> all;
    for (Exptree* t : terms) all.push_back(t);
    if (!c.isZero()) all.push_back(mkNum(c));
    if (all.empty()) return mkNum(0);
    if (all.size() == 1) return all[0];
    Exptree* sum = all[0];
    for (size_t i = 1; i < all.size(); ++i) sum = mkFunc(op::ADD, {sum, all[i]});
    return sum;
}

// recursively flatten nested ADD nodes into a term list (consumes ADD nodes)
void flattenAddNodes(Exptree* n, std::vector<Exptree*>& out) {
    if (n->t == Exptree::T::Func && n->var == op::ADD) {
        for (Exptree* ch : n->child) flattenAddNodes(ch, out);
        n->child.clear();
        g_pool().free(n);
    } else {
        out.push_back(n);
    }
}

// recursively flatten nested MUL nodes into a factor list (consumes MUL nodes)
void flattenMulNodes(Exptree* n, std::vector<Exptree*>& out) {
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        for (Exptree* ch : n->child) flattenMulNodes(ch, out);
        n->child.clear();
        g_pool().free(n);
    } else {
        out.push_back(n);
    }
}

Exptree* simplifySum(const std::vector<Exptree*>& argsIn) {
    // flatten nested sums first
    std::vector<Exptree*> args;
    for (Exptree* a : argsIn) flattenAddNodes(a, args);
    // fold matrix terms elementwise before like-term collection
    simplifySumMatrixHook(args);
    // complex coercion: real -> complex when a complex term is present
    if (Exptree* ch = simplifySumComplexHook(args)) return ch;
    // like-term collection: expr = c + sum coeff_i * key_i
    std::vector<std::pair<uint64_t, std::pair<Exptree*, Rational>>> items;  // hash -> (expr, coeff)
    Rational constant(0);
    for (Exptree* a : args) {
        Rational coeff(1);
        Exptree* core = nullptr;
        if (isNum(a)) {
            constant += a->num;
            g_pool().free(a);
            continue;
        }
        if (a->t == Exptree::T::Func && a->var == op::MUL) {
            // flatten nested products recursively
            std::vector<Exptree*> facs;
            flattenMulNodes(a, facs);
            Rational acc(1);
            std::vector<Exptree*> rest;
            for (Exptree* f : facs) {
                if (isNum(f)) {
                    acc *= f->num;
                    g_pool().free(f);
                } else rest.push_back(f);
            }
            coeff = acc;
            // rebuild core from rest (take ownership of remaining children)
            if (rest.empty()) {
                core = nullptr;  // pure numeric product
            } else if (rest.size() == 1) {
                core = rest[0];
            } else {
                core = rest[0];
                for (size_t i = 1; i < rest.size(); ++i) core = mkFunc(op::MUL, {core, rest[i]});
            }
            if (!core) {
                constant += acc;
                continue;
            }
        } else {
            core = a;
        }
        uint64_t key = treeHash(core);
        bool merged = false;
        for (auto& it : items) {
            if (it.first == key && sameTree(it.second.first, core)) {
                it.second.second += coeff;
                merged = true;
                freeTree(core);
                break;
            }
        }
        if (!merged) items.push_back({key, {core, coeff}});
    }
    std::vector<Exptree*> terms;
    for (auto& it : items) {
        Exptree* core = it.second.first;
        const Rational& coeff = it.second.second;
        if (coeff.isZero()) {
            freeTree(core);
            continue;
        }
        if (coeff.isOne()) {
            terms.push_back(core);
        } else {
            terms.push_back(mkFunc(op::MUL, {mkNum(coeff), core}));
        }
    }
    return rebuildSum(std::move(terms), constant);
}

Exptree* rebuildProduct(const Rational& c, std::vector<Exptree*>& numer,
                        std::vector<Exptree*>& denom) {
    if (c.isZero()) {
        // zero annihilates the product: release all factors before folding
        for (Exptree* n : numer) freeTree(n);
        for (Exptree* d : denom) freeTree(d);
        return mkNum(0);
    }
    auto sortAndJoin = [](std::vector<Exptree*>& v) -> Exptree* {
        // precompute printed keys once instead of rebuilding them on every
        // comparison (the previous comparator allocated O(n log n) strings)
        struct Keyed { std::string key; Exptree* tree; };
        std::vector<Keyed> keyed;
        keyed.reserve(v.size());
        for (Exptree* t : v) keyed.push_back({printTree(t), t});
        std::sort(keyed.begin(), keyed.end(),
                  [](const Keyed& a, const Keyed& b) { return a.key > b.key; });
        Exptree* r = keyed[0].tree;
        for (size_t i = 1; i < keyed.size(); ++i) r = mkFunc(op::MUL, {r, keyed[i].tree});
        return r;
    };
    Exptree* numTree = nullptr;
    if (!c.isOne()) numTree = mkNum(c);
    if (!numer.empty()) {
        Exptree* rest = sortAndJoin(numer);
        numTree = numTree ? mkFunc(op::MUL, {numTree, rest}) : rest;
    }
    if (denom.empty()) return numTree ? numTree : mkNum(1);
    Exptree* denTree = sortAndJoin(denom);
    if (!numTree) numTree = mkNum(1);
    return mkFunc(op::DIV, {numTree, denTree});
}

Exptree* simplifyProduct(const std::vector<Exptree*>& argsIn) {
    // flatten nested products first
    std::vector<Exptree*> flat;
    for (Exptree* a : argsIn) flattenMulNodes(a, flat);
    // complex coercion first (real -> complex -> vector elementwise)
    if (Exptree* ch = simplifyProductComplexHook(flat)) return ch;
    // fold matrix/vector factors via dot before like-factor merging
    if (Exptree* mh = simplifyProductMatrixHook(flat)) return mh;
    std::vector<Exptree*>& args = flat;
    Rational coeff(1);
    // base key -> (base expr, exponent)
    std::vector<std::pair<uint64_t, std::pair<Exptree*, Rational>>> items;
    std::vector<Exptree*> numer, denom;

    auto addFactor = [&](Exptree* base, Rational exp) {
        // structural hash instead of a printed string: no heap allocation
        uint64_t key = treeHash(base);
        for (auto& it : items) {
            if (it.first == key && sameTree(it.second.first, base)) {
                it.second.second += exp;
                freeTree(base);
                return;
            }
        }
        items.push_back({key, {base, exp}});
    };

    for (Exptree* a : args) {
        if (isNum(a)) {
            coeff *= a->num;
            g_pool().free(a);
            continue;
        }
        if (a->t == Exptree::T::Func && a->var == op::MUL) {
            for (Exptree* f : a->child) {
                if (isNum(f)) {
                    coeff *= f->num;
                    g_pool().free(f);
                } else if (f->t == Exptree::T::Func && f->var == op::POW && isNum(f->child[1])) {
                    Exptree* base = f->child[0];
                    Rational exp = f->child[1]->num;
                    g_pool().free(f->child[1]);  // exponent node is folded into exp
                    f->child.clear();
                    g_pool().free(f);
                    addFactor(base, exp);
                } else {
                    addFactor(f, Rational(1));
                }
            }
            a->child.clear();
            g_pool().free(a);
            continue;
        }
        if (a->t == Exptree::T::Func && a->var == op::POW && isNum(a->child[1])) {
            Exptree* base = a->child[0];
            Rational exp = a->child[1]->num;
            g_pool().free(a->child[1]);  // exponent node is folded into exp
            a->child.clear();
            g_pool().free(a);
            addFactor(base, exp);
            continue;
        }
        addFactor(a, Rational(1));
    }

    for (auto& it : items) {
        Exptree* base = it.second.first;
        Rational exp = it.second.second;
        if (exp.isZero()) {
            freeTree(base);
            continue;
        }
        if (exp.isNeg() && base->t == Exptree::T::Func && base->var == op::EXP) {
            // 1/exp(u) = exp(-u): keep it in the numerator
            Exptree* u = cloneTree(base->child[0]);
            freeTree(base);
            Exptree* neg = simplify(mkFunc(op::MUL, {mkNum(-1), u}));
            numer.push_back(simplify(mkFunc(op::EXP, {neg})));
            continue;
        }
        if (exp > Rational(0)) {
            if (exp.isOne()) numer.push_back(base);
            else numer.push_back(simplify(mkFunc(op::POW, {base, mkNum(exp)})));
        } else {
            Rational e = -exp;
            if (e.isOne()) denom.push_back(base);
            else denom.push_back(simplify(mkFunc(op::POW, {base, mkNum(e)})));
        }
    }
    return rebuildProduct(coeff, numer, denom);
}

bool isPerfectRoot(const BigInt& n, const BigInt& q, BigInt& root) {
    // find integer r with r^q == n (q positive integer)
    if (q.sgn() <= 0 || n.sgn() < 0) return false;
    BigInt lo(1), hi = BigInt(2).pow(BigInt((int64_t)((n.bitLen() + (int64_t)q.toInt64() - 1) / q.toInt64())));
    while (lo <= hi) {
        BigInt mid = (lo + hi) / BigInt(2);
        BigInt p3 = mid.pow(q);
        if (p3 == n) { root = mid; return true; }
        if (p3 < n) lo = mid + BigInt(1);
        else hi = mid - BigInt(1);
    }
    return false;
}

Exptree* tryFoldPow(const Rational& base, const Rational& exp) {
    // returns nullptr when no exact fold is possible
    if (exp.isInt()) {
        if (exp.num.sgn() < 0) return nullptr;  // keep 1/(b^n) form
        return mkNum(Rational(base.num.pow(exp.num), base.den.pow(exp.num)));
    }
    // rational exponent p/q: fold if base is a perfect q-th power
    if (exp.num.sgn() < 0 || exp.den.isInf() || exp.den.isNaN()) return nullptr;
    if (base.isNeg() && !exp.den.isOne()) return nullptr;
    BigInt p = base.num * base.den;
    BigInt root;
    if (isPerfectRoot(p, exp.den, root)) {
        BigInt rpRoot, rqRoot;
        bool ok = isPerfectRoot(base.num.abs(), exp.den, rpRoot) && isPerfectRoot(base.den, exp.den, rqRoot);
        if (ok) {
            Rational r(rpRoot, rqRoot);
            Rational out = r.pow(Rational(exp.num));
            if (base.isNeg() && (exp.num % BigInt(2)).isOne()) out = -out;
            return mkNum(out);
        }
    }
    return nullptr;
}

Exptree* simplifyFunc(const std::string& f, const std::vector<Exptree*>& args) {
    // matrix/vector functions first
    if (Exptree* mh = simplifyMatrixFunc(f, args)) return mh;
    // graph theory on adjacency matrices
    if (Exptree* gh = simplifyGraphFunc(f, args)) return gh;
    // complex-valued functions
    if (Exptree* ch = simplifyComplexFunc(f, args)) return ch;
    // taylor expansion hook
    if (f == op::TAYLOR) {
        if (Exptree* th = simplifyTaylorHook(args)) return th;
    }
    // limit evaluation hook (also handled earlier, before children are
    // simplified, so that the integrand keeps its original shape)
    if (f == op::LIMIT) {
        if (Exptree* lh = simplifyLimitHook(args)) return lh;
    }
    // extended algebra: rational functions, trigsimp, numeric helpers, stats
    if (Exptree* ah = simplifyAlgebraHook(f, args)) return ah;
    // polynomial factorization / resultant / divide / polynomial gcd
    if (Exptree* fh = simplifyFactorHook(f, args)) return fh;
    // Groebner bases
    if (Exptree* gh = simplifyGroebnerHook(f, args)) return gh;
    // formal series and residues
    if (Exptree* sh = simplifySeriesHook(f, args)) return sh;
    // transforms and discrete sums
    if (Exptree* th = simplifyTransformsHook(f, args)) return th;
    // extended linear algebra
    if (Exptree* lh = simplifyLinalgHook(f, args)) return lh;
    // LaTeX rendering
    if (Exptree* lx = simplifyLatexHook(f, args)) return lx;
    // number theory: primality, factorization, gcd, congruences, ...
    if (Exptree* nth = simplifyNumberTheoryHook(f, args)) return nth;
    // analysis: Sturm chains, real-root isolation, Newton iteration
    if (Exptree* ah = simplifyAnalysisHook(f, args)) return ah;
    // calculator functions in text syntax: diff/integrate/solve/dsolve/expand
    if (Exptree* ef = simplifyEvalFuncHook(f, args)) return ef;
    // exact trigonometric values (pi grid + symmetry)
    if (Exptree* th = simplifyTrigFunc(f, args)) return th;
    // exp(ln(u)) -> u and ln(exp(u)) -> u  (real-domain cancellations)
    if (args.size() == 1) {
        if ((f == op::EXP && args[0]->t == Exptree::T::Func && args[0]->var == op::LN) ||
            (f == op::LN && args[0]->t == Exptree::T::Func && args[0]->var == op::EXP)) {
            Exptree* inner = args[0]->child[0];
            args[0]->child.clear();
            g_pool().free(args[0]);
            return simplify(inner);
        }
    }
    // special constant values
    if (args.size() == 1 && isNum(args[0])) {
        const Rational& v = args[0]->num;
        if (f == op::ABS) {
            Rational r = v;
            if (r.isNeg()) r = -r;
            g_pool().free(args[0]);
            return mkNum(r);
        }
        if (v.isZero()) {
            if (f == op::LN) {
                // ln(0) diverges to -inf in the real domain
                g_pool().free(args[0]);
                Rational r;
                r.num.setInf();
                r.num = -r.num;
                return mkNum(r);
            }
            // only release the argument when the function folds to a
            // constant: otherwise the node is still needed by the generic
            // rebuild below (a freed node may be handed out again and end
            // up as its own child)
            if (f == op::SIN || f == op::TAN || f == op::SQRT || f == op::ATAN) {
                g_pool().free(args[0]);
                return mkNum(0);
            }
            if (f == op::COS || f == op::EXP) {
                g_pool().free(args[0]);
                return mkNum(1);
            }
        }
        if (v.isOne()) {
            if (f == op::SQRT || f == op::LN || f == op::EXP) {
                g_pool().free(args[0]);
                if (f == op::SQRT) return mkNum(Rational(1));
                if (f == op::LN) return mkNum(Rational(0));
                // exp(1) -> symbol e
                return mkVar("e");
            }
        }
        if (f == op::SQRT) {
            // simplifySqrtRat handles negatives too (sqrt(-r) -> i*sqrt(r))
            Exptree* r = simplifySqrtRat(v);
            g_pool().free(args[0]);
            if (!r) return mkFunc(op::SQRT, {mkNum(v)});  // no square factor: keep
            return simplify(r);
        }
    }
    Exptree* n = nullptr;
    if (args.size() == 1) n = mkFunc(f, {args[0]});
    else if (args.empty()) n = mkFunc(f, {});
    else {
        n = mkFunc(f, {args[0]});
        for (size_t i = 1; i < args.size(); ++i) n->child.push_back(args[i]);
    }
    return n;
}

} // namespace

PreserveDiffGuard::PreserveDiffGuard() : prev_(g_preserveDiffDepth > 0) {
    ++g_preserveDiffDepth;
}
PreserveDiffGuard::~PreserveDiffGuard() { --g_preserveDiffDepth; }
bool PreserveDiffGuard::active() { return g_preserveDiffDepth > 0; }

Exptree* simplify(Exptree* e) {
    if (!e) return nullptr;
    // imaginary unit literal: i -> complex(0, 1)
    if (e->t == Exptree::T::Var && e->var == "i") {
        g_pool().free(e);
        return mkFunc(op::COMPLEX, {mkNum(0), mkNum(1)});
    }
    // limit and the equation solvers: intercept before the children are
    // simplified, because the integrand must keep its original shape
    // (x/x still depends on x) and diff(y,x) must stay a diff node
    // limit/solver/top-level-calculus calls are intercepted before their
    // children are simplified, because the integrand must keep its original
    // shape (x/x still depends on x). While the ODE solver is active a diff
    // node is a *symbol* for an unknown derivative, so it must bypass the
    // evaluation hook and survive as a normal function node.
    bool earlyDiff = e->t == Exptree::T::Func &&
                  (e->var == op::DIFF || e->var == op::DIFF_ALIAS);
    if (e->t == Exptree::T::Func &&
        (e->var == op::LIMIT || e->var == op::DSOLVE || e->var == op::SOLVE ||
         e->var == op::DIFF || e->var == op::DIFF_ALIAS ||
         e->var == op::INTEGRATE || e->var == op::INTEGRATE_ALIAS ||
         e->var == op::EXPAND) &&
        !(earlyDiff && PreserveDiffGuard::active())) {
        std::vector<Exptree*> earlyArgs = std::move(e->child);
        std::string fn = e->var;
        e->child.clear();
        g_pool().free(e);
        Exptree* r = nullptr;
        // Both hooks consume earlyArgs on success (the callee takes ownership
        // of the call arguments); on failure they leave them for the rebuild.
        if (fn == op::LIMIT) r = simplifyLimitHook(earlyArgs);
        else r = simplifyTopLevelHook(fn, earlyArgs);
        if (r) return r;
        // hook declined: rebuild the call and let the normal path continue
        e = mkFuncVec(fn, std::move(earlyArgs));
    }
    if (e->t == Exptree::T::Func) {
        // long +/- chains: flatten iteratively to avoid stack overflow
        if (e->var == op::ADD || e->var == op::SUB) {
            std::vector<Exptree*> leaves;
            std::vector<Exptree*> stack = {e};
            while (!stack.empty()) {
                Exptree* cur = stack.back();
                stack.pop_back();
                if (cur->t == Exptree::T::Func && cur->var == op::ADD) {
                    for (auto it = cur->child.rbegin(); it != cur->child.rend(); ++it)
                        stack.push_back(*it);
                    cur->child.clear();
                    g_pool().free(cur);
                } else if (cur->t == Exptree::T::Func && cur->var == op::SUB) {
                    // a - b -> a + (-1)*b, expanded iteratively
                    Exptree* negb = mkFunc(op::MUL, {mkNum(-1), cur->child[1]});
                    Exptree* a = cur->child[0];
                    cur->child.clear();
                    g_pool().free(cur);
                    stack.push_back(negb);
                    stack.push_back(a);
                } else {
                    leaves.push_back(cur);
                }
            }
            for (Exptree*& l : leaves) l = simplify(l);
            return simplifySum(leaves);
        }
        for (Exptree*& ch : e->child) ch = simplify(ch);
    }
    if (e->t != Exptree::T::Func) return e;

    const std::string f = e->var;
    std::vector<Exptree*> args = std::move(e->child);
    e->child.clear();
    g_pool().free(e);

    // binary structural rewrites first
    if (f == op::SUB && args.size() == 2) {
        // a - b -> a + (-1)*b
        Exptree* a = args[0];
        Exptree* negb = mkFunc(op::MUL, {mkNum(-1), args[1]});
        args.clear();
        return simplify(mkFunc(op::ADD, {a, negb}));
    }
    if (f == op::NEG && args.size() == 1) {
        // distribute -1 over sums (y - x rather than -(x - y)), else (-1)*e
        if (args[0]->t == Exptree::T::Func && args[0]->var == op::ADD) {
            std::vector<Exptree*> leaves;
            flattenAddNodes(args[0], leaves);
            std::vector<Exptree*> neg;
            for (Exptree* ch : leaves) neg.push_back(mkFunc(op::MUL, {mkNum(-1), ch}));
            return simplifySum(neg);
        }
        return simplify(mkFunc(op::MUL, {mkNum(-1), args[0]}));
    }
    if (f == op::ADD) return simplifySum(args);
    if (f == op::MUL) return simplifyProduct(args);
    if (f == op::DIV && args.size() == 2) {
        // complex division folds (real -> complex coercion in the denominator too)
        if (isComplexNode(args[0]) || isComplexNode(args[1])) {
            if (Exptree* ch = simplifyDivComplexHook(args[0], args[1])) return ch;
        }
        if (isNum(args[0]) && isNum(args[1])) {
            if (args[1]->num.isZero()) {
                bool zeroNum = args[0]->num.isZero();
                bool negRes = args[0]->num.isNeg();
                freeTree(args[0]);
                freeTree(args[1]);
                Rational w;
                if (zeroNum) w.num.setNaN();
                else {
                    w.num.setInf();
                    if (negRes) w.num = -w.num;
                }
                return mkNum(w);
            }
            Rational q = args[0]->num / args[1]->num;
            freeTree(args[0]);
            freeTree(args[1]);
            return mkNum(q);
        }
        // move numeric denominator into numerator coefficient
        if (isNum(args[1]) && !args[1]->num.isZero()) {
            Rational inv = Rational(1) / args[1]->num;
            Exptree* numr = args[0];
            Exptree* scaled;
            if (isNum(numr)) {
                scaled = mkNum(numr->num * inv);
                g_pool().free(numr);
            } else {
                scaled = mkFunc(op::MUL, {mkNum(inv), numr});
            }
            g_pool().free(args[1]);
            return simplify(scaled);
        }
        // a/b -> a * b^-1 ; product collection rebuilds a clean fraction
        return simplify(mkFunc(op::MUL, {args[0], mkFunc(op::POW, {args[1], mkNum(-1)})}));
    }
    if (f == op::POW && args.size() == 2) {
        // i^n cycle and complex^n folding
        if (Exptree* ch = simplifyPowComplexHook(args[0], args[1])) return ch;
        // e^g -> exp(g)
        if (isVar(args[0], "e")) {
            Exptree* g = args[1];
            g_pool().free(args[0]);
            return simplify(mkFunc(op::EXP, {g}));
        }
        // (sqrt(v))^k folds for integer k >= 2
        if (args[0]->t == Exptree::T::Func && args[0]->var == op::SQRT &&
            isNum(args[0]->child[0]) && isNum(args[1]) && args[1]->num.isInt() &&
            args[1]->num.num.sgn() > 0) {
            Rational v = args[0]->child[0]->num;
            int64_t k = args[1]->num.num.toInt64();
            if (k % 2 == 0) {
                Rational out = v.pow(Rational(k / 2));
                freeTree(args[0]);
                g_pool().free(args[1]);
                return mkNum(out);
            }
            if (k >= 3) {
                Rational out = v.pow(Rational(k / 2));
                Exptree* rest = mkFunc(op::SQRT, {mkNum(v)});
                freeTree(args[0]);
                g_pool().free(args[1]);
                return simplify(mkFunc(op::MUL, {mkNum(out), rest}));
            }
        }
        if (isNum(args[0]) && isNum(args[1])) {
            Exptree* folded = tryFoldPow(args[0]->num, args[1]->num);
            if (folded) {
                freeTree(args[0]);
                freeTree(args[1]);
                return simplify(folded);
            }
        }
        if (isNum(args[1])) {
            if (args[1]->num.isOne()) {
                Exptree* b = args[0];
                g_pool().free(args[1]);
                return b;
            }
            if (args[1]->num.isZero()) {
                freeTree(args[0]);
                g_pool().free(args[1]);
                return mkNum(1);
            }
        }
        return simplifyFunc(op::POW, {args[0], args[1]});
    }
    return simplifyFunc(f, args);
}

} // namespace CAS
