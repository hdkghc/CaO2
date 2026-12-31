/** @file /src/trig.cpp
 *  @brief Exact-value trigonometric simplification (pi-multiple folding)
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
#include "cas/trig.hpp"

#include <climits>

#include "cas/simplify.hpp"

namespace CAS {

namespace {

constexpr const char* PI = "pi";

/// decompose arg into a + b*pi with rational a, b; false if other terms present
bool decomposePi(const Exptree* e, Rational& a, Rational& b) {
    if (isNum(e)) {
        a += e->num;
        return true;
    }
    if (e->t == Exptree::T::Var) {
        if (e->var == PI) {
            b += Rational(1);
            return true;
        }
        return false;
    }
    if (e->t == Exptree::T::Func && e->var == op::ADD) {
        for (const Exptree* ch : e->child)
            if (!decomposePi(ch, a, b)) return false;
        return true;
    }
    if (e->t == Exptree::T::Func && e->var == op::MUL) {
        Rational c(1);
        std::vector<const Exptree*> rest;
        for (const Exptree* ch : e->child) {
            if (isNum(ch)) c *= ch->num;
            else rest.push_back(ch);
        }
        if (rest.empty()) {
            a += c;
            return true;
        }
        if (rest.size() == 1 && rest[0]->t == Exptree::T::Var && rest[0]->var == PI) {
            b += c;
            return true;
        }
        return false;
    }
    return false;
}

// value tables for sin(pi*m/12) / cos(pi*m/12) with |m| in 0..12
// entries: 0 -> none, else numerator over 2 (times sqrt(d) when d>1)
struct TrigEntry {
    int num;  ///< value = num/den * sqrt(srad)  (num==INT_MIN marks undefined)
    int den;
    int srad;  ///< sqrt radicand (1 = none)
};

TrigEntry sinTable(int am) {
    switch (am) {
        case 0: case 12: return {0, 1, 1};
        case 2: return {1, 2, 1};
        case 3: return {1, 2, 2};
        case 4: return {1, 2, 3};
        case 6: return {1, 1, 1};
        case 8: return {1, 2, 3};
        case 9: return {1, 2, 2};
        case 10: return {1, 2, 1};
        default: return {INT_MIN, 1, 1};
    }
}

TrigEntry cosTable(int am) {
    switch (am) {
        case 0: return {1, 1, 1};
        case 2: return {1, 2, 3};
        case 3: return {1, 2, 2};
        case 4: return {1, 2, 1};
        case 6: return {0, 1, 1};
        case 8: return {-1, 2, 1};
        case 9: return {-1, 2, 2};
        case 10: return {-1, 2, 3};
        case 12: return {-1, 1, 1};
        default: return {INT_MIN, 1, 1};
    }
}

TrigEntry tanTable(int am) {
    switch (am) {
        case 0: case 12: return {0, 1, 1};
        case 2: return {1, 3, 3};
        case 3: return {1, 1, 1};
        case 4: return {1, 1, 3};
        case 8: return {-1, 1, 3};
        case 9: return {-1, 1, 1};
        case 10: return {-1, 3, 3};
        default: return {INT_MIN, 1, 1};
    }
}

Exptree* buildEntry(const TrigEntry& t) {
    Rational coeff(t.num, t.den);
    if (t.srad == 1) return mkNum(coeff);
    return simplify(mkFunc(op::MUL, {mkNum(coeff), mkFunc(op::SQRT, {mkNum((int64_t)t.srad)})}));
}

} // namespace

Exptree* simplifyTrigFunc(const std::string& f, const std::vector<Exptree*>& args) {
    bool isSin = f == op::SIN, isCos = f == op::COS, isTan = f == op::TAN;
    if (!isSin && !isCos && !isTan) return nullptr;
    if (args.size() != 1) return nullptr;

    // ---- odd/even symmetry: sin(-u) = -sin(u), cos(-u) = cos(u), tan(-u) = -tan(u)
    bool argNeg = false;
    Exptree* u = args[0];
    if (u->t == Exptree::T::Func && (u->var == op::NEG || u->var == op::MUL)) {
        Rational c(1);
        std::vector<Exptree*> rest;
        if (u->var == op::MUL) {
            for (Exptree* ch : u->child) {
                if (isNum(ch)) c *= ch->num;
                else rest.push_back(ch);
            }
        }
        if ((u->var == op::NEG) || (u->var == op::MUL && c.isNeg() && !rest.empty())) {
            argNeg = true;
            if (u->var == op::NEG) {
                u = u->child[0];
                g_pool().free(args[0]);
            } else {
                // rebuild |c| * rest: the numeric children are dropped and
                // the original product node dies with them
                for (Exptree* ch : u->child) {
                    if (isNum(ch)) g_pool().free(ch);
                }
                u->child.clear();
                g_pool().free(u);
                std::vector<Exptree*> facs;
                facs.push_back(mkNum(c.abs()));
                for (Exptree* r : rest) facs.push_back(r);
                u = facs.size() == 1 ? facs[0] : mkFuncVec(op::MUL, std::move(facs));
            }
        }
    }

    // ---- exact values on the pi grid (arg = a + b*pi)
    Rational a(0), b(0);
    if (decomposePi(u, a, b) && a.isZero()) {
        // Normalize b into (-1, 1] with a single modulo: b mod 2 computed
        // on the numerator. A repeated-subtraction loop would need O(b)
        // iterations and turns sin(2^40*pi) into an exponential-time
        // computation.
        Rational q(0);
        if (b.den.isOne()) {
            BigInt mod = BigInt(2);
            BigInt r = b.num % mod;
            if (r.isNeg()) r = r + mod;   // 0 <= r < 2
            q = Rational(r, BigInt(1));
        } else {
            BigInt mod = b.den * BigInt(2);
            BigInt r = b.num % mod;
            if (r.isNeg()) r = r + mod;   // 0 <= r < 2*den
            q = Rational(r, b.den);
        }
        // q is now in [0, 2); map it into (-1, 1]
        if (q > Rational(1)) q = q - Rational(2);
        // q*pi must land on the twelfths grid
        Rational mR = q * Rational(12);
        if (mR.isInt() && mR.den.isOne()) {
            int m = (int)mR.num.toInt64();
            if (m >= -12 && m <= 12) {
                int am = m < 0 ? -m : m;
                bool neg = m < 0;
                if (isSin) {
                    TrigEntry t = sinTable(am);
                    if (t.num != INT_MIN) {
                        if (neg && t.num != 0) t.num = -t.num;
                        if (argNeg && t.num != 0) t.num = -t.num;  // sin odd
                        freeTree(u);  // u may carry children (a product)
                        return buildEntry(t);
                    }
                } else if (isCos) {
                    TrigEntry t = cosTable(am);
                    if (t.num != INT_MIN) {  // cos even: argNeg irrelevant
                        freeTree(u);  // u may carry children (a product)
                        return buildEntry(t);
                    }
                } else {
                    TrigEntry t = tanTable(am);
                    if (t.num != INT_MIN) {
                        if (neg && t.num != 0) t.num = -t.num;
                        if (argNeg && t.num != 0) t.num = -t.num;  // tan odd
                        freeTree(u);  // u may carry children (a product)
                        return buildEntry(t);
                    }
                    // tan(pi/2): undefined — keep symbolic
                }
            }
        }
    }

    // ---- symmetry rewrite only (no exact value)
    if (argNeg) {
        Exptree* inner = mkFunc(f, {u});
        if (isCos) return simplify(inner);
        return simplify(mkFunc(op::MUL, {mkNum(-1), inner}));
    }
    return nullptr;
}

} // namespace CAS
