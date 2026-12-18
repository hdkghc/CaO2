/** @file /src/eval.cpp
 *  @brief Variable substitution and Taylor series expansion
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
#include <cstdio>

#include "cas/eval.hpp"

#include "cas/calculus.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

constexpr int64_t TAYLOR_MAX_ORDER = 20;

Rational factorial(int64_t k) {
    BigInt r(1);
    for (int64_t i = 2; i <= k; ++i) r = r * BigInt(i);
    return Rational(std::move(r));
}

} // namespace

Exptree* substVar(const Exptree* e, const std::string& x, const Exptree* repl) {
    if (e->t == Exptree::T::Var && e->var == x) return cloneTree(repl);
    if (e->t != Exptree::T::Func) return cloneTree(e);
    std::vector<Exptree*> children;
    children.reserve(e->child.size());
    for (const Exptree* ch : e->child) children.push_back(substVar(ch, x, repl));
    return mkFuncVec(e->var, std::move(children));
}

Exptree* simplifyTaylorHook(const std::vector<Exptree*>& args) {
    if (args.size() != 4) return nullptr;
    if (args[1]->t != Exptree::T::Var) return nullptr;
    if (!isNum(args[2]) || !isNum(args[3])) return nullptr;
    if (!args[3]->num.isInt() || args[3]->num.sgn() < 0 || args[3]->num.den.isOne() == false)
        return nullptr;
    int64_t n = args[3]->num.num.toInt64();
    if (n > TAYLOR_MAX_ORDER) return nullptr;
    const Rational a = args[2]->num;
    const std::string x = args[1]->var;

    // expand point for powers: (x - a)^k; a == 0 collapses to x^k
    bool atZero = a.isZero();

    Exptree* cur = cloneTree(args[0]);  // f itself, then f', f'', ...
    Exptree* sum = nullptr;             // accumulated ADD chain
    for (int64_t k = 0; k <= n; ++k) {
        if (k > 0) cur = simplify(differentiate(cur, x));
        // substVar clones the replacement, so the temporary must be released
        Exptree* repl = mkNum(a);
        Exptree* at = simplify(substVar(cur, x, repl));
        freeTree(repl);
        if (!isNum(at)) {
            // derivative is not evaluable in exact arithmetic: give up
            freeTree(at);
            freeTree(cur);
            freeTree(sum);
            return nullptr;
        }
        if (!at->num.isZero()) {
            Rational coeff = at->num / factorial(k);
            Exptree* dx;
            if (k == 0) {
                dx = nullptr;  // constant term below
            } else if (atZero) {
                dx = k == 1 ? mkVar(x) : mkFunc(op::POW, {mkVar(x), mkNum(k)});
            } else {
                Exptree* base = atZero ? mkVar(x) : mkFunc(op::SUB, {mkVar(x), mkNum(a)});
                dx = k == 1 ? base : mkFunc(op::POW, {base, mkNum(k)});
            }
            Exptree* term;
            if (!dx) {
                term = mkNum(coeff);
            } else if (coeff.isOne()) {
                term = dx;
            } else {
                term = mkFunc(op::MUL, {mkNum(coeff), dx});
            }
            term = simplify(term);
            sum = sum ? mkFunc(op::ADD, {sum, term}) : term;
        }
        g_pool().free(at);
    }
    freeTree(cur);
    for (Exptree* t : args) freeTree(t);
    Exptree* res = sum ? simplify(sum) : mkNum(0);
    return res;
}

} // namespace CAS
