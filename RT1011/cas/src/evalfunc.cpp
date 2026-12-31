/** @file /src/evalfunc.cpp
 *  @brief Syntax level entry points for the calculator functions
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
#include <string>
#include <vector>

#include "cas/calculus.hpp"
#include "cas/evalfunc.hpp"
#include "cas/expand.hpp"
#include "cas/eval.hpp"
#include "cas/ode.hpp"
#include "cas/simplify.hpp"
#include "cas/solver.hpp"

namespace CAS {

namespace {

/// build a list node from a vector of owned trees
Exptree* buildList(std::vector<Exptree*>& items) {
    return mkFuncVec(op::LIST, std::move(items));
}

/// diff(f, x[, n][, y[, m]] ...) — supports mixed partials and orders
Exptree* evalDiff(const std::vector<Exptree*>& args) {
    if (args.size() < 2) return nullptr;
    Exptree* f = cloneTree(args[0]);
    size_t i = 1;
    while (i < args.size()) {
        if (args[i]->t != Exptree::T::Var) {
            freeTree(f);
            return nullptr;
        }
        const std::string x = args[i]->var;
        ++i;
        int64_t n = 1;
        if (i < args.size() && isNum(args[i])) {
            if (!args[i]->num.isInt() || args[i]->num.isNeg() || args[i]->num.isInf() ||
                args[i]->num.isNaN()) {
                freeTree(f);
                return nullptr;
            }
            n = args[i]->num.num.toInt64();
            if (n > 1000) {
                freeTree(f);
                return nullptr;
            }
            ++i;
        }
        for (int64_t k = 0; k < n; ++k) {
            Exptree* d = differentiate(f, x);  // consumes f
            if (!d) return nullptr;
            f = d;
        }
    }
    return simplify(f);
}

/// integrate(f, x) / integrate(f, x, a, b)
Exptree* evalIntegrate(const std::vector<Exptree*>& args) {
    if (args.size() != 2 && args.size() != 4) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    const std::string x = args[1]->var;
    Exptree* f = cloneTree(args[0]);
    Exptree* r = integrate(f, x);
    if (!r) {
        freeTree(f);
        return nullptr;
    }
    r = simplify(r);
    if (args.size() == 4) {
        // definite integral: evaluate the antiderivative at both ends
        if (!isNum(args[2]) || !isNum(args[3])) {
            freeTree(r);
            return nullptr;
        }
        const Rational a = args[2]->num, b = args[3]->num;
        Exptree* at = simplify(substVar(r, x, mkNum(b)));
        Exptree* at2 = simplify(substVar(r, x, mkNum(a)));
        freeTree(r);
        if (!at || !at2) {
            if (at) freeTree(at);
            if (at2) freeTree(at2);
            return nullptr;
        }
        if (!isNum(at) || !isNum(at2)) {
            freeTree(at);
            freeTree(at2);
            return nullptr;
        }
        Rational v = at->num - at2->num;
        freeTree(at);
        freeTree(at2);
        return mkNum(v);
    }
    return r;
}

/// solve(eq, x) — the equation may use "=" or the lhs-rhs convention
Exptree* evalSolve(const std::vector<Exptree*>& args) {
    if (args.size() != 2) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    const std::string x = args[1]->var;
    Exptree* eq = cloneTree(args[0]);
    std::vector<Exptree*> roots;
    if (eq->t == Exptree::T::Func && eq->var == "=" && eq->child.size() == 2) {
        Exptree* d = mkFunc(op::SUB, {eq->child[0], eq->child[1]});
        eq->child.clear();
        g_pool().free(eq);
        roots = solveZero(d, x);
    } else {
        roots = solveZero(eq, x);
    }
    if (roots.empty()) return nullptr;
    std::vector<Exptree*> items;
    for (Exptree* r : roots) items.push_back(simplify(r));
    return buildList(items);
}

/// dsolve(eq, x, y) — independent variable first, dependent variable second
Exptree* evalDsolve(const std::vector<Exptree*>& args) {
    if (args.size() != 3) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    if (args[2]->t != Exptree::T::Var) return nullptr;
    const std::string x = args[1]->var;
    const std::string y = args[2]->var;
    Exptree* eq = cloneTree(args[0]);
    std::vector<Exptree*> sols;
    if (eq->t == Exptree::T::Func && eq->var == "=" && eq->child.size() == 2) {
        Exptree* d = mkFunc(op::SUB, {eq->child[0], eq->child[1]});
        eq->child.clear();
        g_pool().free(eq);
        sols = dsolveZero(d, y, x);
    } else {
        sols = dsolveZero(eq, y, x);
    }
    if (sols.empty()) return nullptr;
    std::vector<Exptree*> items;
    for (Exptree* s : sols) items.push_back(simplify(s));
    return buildList(items);
}

/// expand(expr)
Exptree* evalExpand(const std::vector<Exptree*>& args) {
    if (args.size() != 1) return nullptr;
    Exptree* e = cloneTree(args[0]);
    Exptree* r = expand(e);
    if (!r) {
        freeTree(e);
        return nullptr;
    }
    return simplify(r);
}

} // namespace

Exptree* simplifyEvalFuncHook(const std::string& f, const std::vector<Exptree*>& args) {
    // only the equation solvers are safe to evaluate while simplifying:
    // they inspect the raw shape of their argument (a diff node must stay
    // a diff node)
    if (f == op::SOLVE) return evalSolve(args);
    if (f == op::DSOLVE) return evalDsolve(args);
    return nullptr;
}

/// top level evaluation of diff/integrate/expand: these must not run while
/// the simplifier walks a larger expression, because a nested diff(y,x) is
/// a symbol for the ODE solver, not a request to differentiate
Exptree* simplifyTopLevelHook(const std::string& f, const std::vector<Exptree*>& args) {
    // The eval* helpers borrow their arguments (they clone what they need).
    // This is the top-level entry: on success we own and release the call
    // arguments; on failure we leave them intact so the caller can rebuild
    // the symbolic call.
    Exptree* r = nullptr;
    if (f == op::DIFF || f == op::DIFF_ALIAS) r = evalDiff(args);
    else if (f == op::INTEGRATE || f == op::INTEGRATE_ALIAS) r = evalIntegrate(args);
    else if (f == op::EXPAND) r = evalExpand(args);
    else r = simplifyEvalFuncHook(f, args);
    if (r) for (Exptree* a : args) freeTree(a);
    return r;
}

} // namespace CAS
