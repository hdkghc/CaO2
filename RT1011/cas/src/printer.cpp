/** @file /src/printer.cpp
 *  @brief Infix printer implementation for the CAS module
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
#include "cas/printer.hpp"

namespace CAS {

namespace {

// precedence levels used for parenthesization decisions
constexpr int P_ADD = 1;
constexpr int P_MUL = 2;
constexpr int P_NEG = 3;
constexpr int P_POW = 4;
constexpr int P_ATOM = 10;

bool isBinaryOp(const std::string& f) {
    return f == op::ADD || f == op::SUB || f == op::MUL || f == op::DIV || f == op::POW;
}

int precOf(const Exptree* n) {
    if (!n) return P_ATOM;
    if (n->t == Exptree::T::Num || n->t == Exptree::T::Var) return P_ATOM;
    const std::string& f = n->var;
    if (f == op::ADD || f == op::SUB) return P_ADD;
    if (f == op::MUL || f == op::DIV) return P_MUL;
    if (f == op::NEG) return P_NEG;
    if (f == op::POW) return P_POW;
    return P_ATOM;
}

/// coefficient of a MUL node (product of its numeric children); nullptr if none
const Exptree* mulCoeff(const Exptree* n) {
    for (const Exptree* c : n->child) {
        if (isNum(c)) return c;
    }
    return nullptr;
}

/// true when the node's printed value is negative at the top level
bool isNegativeNode(const Exptree* n) {
    if (isNum(n)) return n->num.isNeg();
    if (n->t == Exptree::T::Func && n->var == op::NEG) return true;
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        const Exptree* c = mulCoeff(n);
        if (c) return c->num.isNeg();
    }
    if (n->t == Exptree::T::Func && n->var == op::DIV &&
        isNum(n->child[0]) && n->child[0]->num.isNeg()) return true;
    return false;
}

std::string printRec(const Exptree* n, int parentPrec, bool isRight);

/// print node as a term of a sum: sign-separated, no leading "+"
std::string printTerm(const Exptree* n) {
    // strip a top-level minus and print "rest" (used after " - ")
    if (isNum(n)) {
        Rational v = n->num;
        return v.isNeg() ? (-v).toString() : v.toString();
    }
    if (n->t == Exptree::T::Func && n->var == op::NEG) {
        return printRec(n->child[0], P_ADD, false);
    }
    if (n->t == Exptree::T::Func && n->var == op::DIV &&
        isNum(n->child[0]) && n->child[0]->num.isNeg()) {
        // unsigned form of a fraction with negative numerator
        Rational v = -(n->child[0]->num);
        return v.toString() + "/" + printRec(n->child[1], P_MUL, true);
    }
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        const Exptree* c = mulCoeff(n);
        if (c && c->num.isNeg()) {
            // rebuild print without the sign: recurse normally, sign handled below
            std::string s = printRec(n, P_ADD, false);
            if (!s.empty() && s[0] == '-') return s.substr(1);
            if (s.size() > 1 && s[0] == '(' && s[1] == '-') return "(" + s.substr(2);
            return s;
        }
    }
    return printRec(n, P_ADD, false);
}

std::string printRec(const Exptree* n, int parentPrec, bool isRight) {
    switch (n->t) {
        case Exptree::T::Num:
            if (n->num.isInf() || n->num.isNaN())
                return n->num.toString();  // "inf" / "-inf" / "nan"
            if (n->num.isNeg() && parentPrec > 0 && !(parentPrec == P_ADD && !isRight)) {
                return "(" + n->num.toString() + ")";
            }
            return n->num.toString();
        case Exptree::T::Var:
            return n->var;
        case Exptree::T::Func: {
            const std::string& f = n->var;
            if (f == op::ADD) {
                // flatten the chain in any direction, choosing + or - per term sign
                std::vector<const Exptree*> terms;
                std::vector<const Exptree*> stack = {n};
                while (!stack.empty()) {
                    const Exptree* cur = stack.back();
                    stack.pop_back();
                    if (cur->t == Exptree::T::Func && cur->var == op::ADD) {
                        stack.push_back(cur->child[1]);
                        stack.push_back(cur->child[0]);
                    } else {
                        terms.push_back(cur);
                    }
                }
                std::string s = printRec(terms[0], parentPrec, isRight);
                for (size_t i = 1; i < terms.size(); ++i) {
                    const Exptree* t = terms[i];
                    if (isNegativeNode(t)) {
                        s += "-" + printTerm(t);
                    } else {
                        s += "+" + printRec(t, P_ADD, false);
                    }
                }
                // parenthesize when the whole sum is a right operand or under mul
                if (parentPrec > P_ADD || (parentPrec == P_ADD && isRight)) return "(" + s + ")";
                return s;
            }
            if (f == op::SUB) {
                std::string l = printRec(n->child[0], P_ADD, false);
                std::string r = printRec(n->child[1], P_ADD, true);
                std::string s = l + "-" + r;
                if (parentPrec > P_ADD || (parentPrec == P_ADD && isRight)) return "(" + s + ")";
                return s;
            }
            if (f == op::MUL) {
                // split numeric coefficient from symbolic factors
                Rational coeff(1);
                std::vector<const Exptree*> factors;
                for (const Exptree* c : n->child) {
                    if (isNum(c)) coeff *= c->num;
                    else factors.push_back(c);
                }
                std::string s;
                if (coeff.isNeg()) s += "-";
                Rational ac = coeff.abs();
                // p/q * factor with a single symbolic factor -> p*factor/q
                if (factors.size() == 1 && !ac.isOne() && !ac.den.isOne()) {
                    const Exptree* fc = factors[0];
                    if (!ac.num.isOne()) s += ac.num.toString() + "*";
                    // printRec self-parenthesizes lower-precedence factors
                    s += printRec(fc, P_MUL, false);
                    s += "/" + ac.den.toString();
                } else {
                    if (!ac.isOne() || factors.empty()) {
                        s += ac.toString();
                        if (!factors.empty()) s += "*";
                    }
                    for (size_t i = 0; i < factors.size(); ++i) {
                        if (i) s += "*";
                        // printRec self-parenthesizes lower-precedence factors
                        s += printRec(factors[i], P_MUL, false);
                    }
                }
                if (parentPrec > P_MUL || (parentPrec == P_MUL && isRight)) return "(" + s + ")";
                return s;
            }
            if (f == op::DIV) {
                std::string l;
                if (isNum(n->child[0]) && n->child[0]->num.isNeg()) {
                    l = "-" + (-n->child[0]->num).toString();
                } else {
                    l = printRec(n->child[0], P_MUL, false);
                }
                std::string r = printRec(n->child[1], P_MUL, true);
                std::string s = l + "/" + r;
                if (parentPrec > P_MUL || (parentPrec == P_MUL && isRight)) return "(" + s + ")";
                return s;
            }
            if (f == op::POW) {
                // base: printRec self-parenthesizes lower-precedence bases
                std::string base = printRec(n->child[0], P_POW, false);
                std::string e = printRec(n->child[1], P_POW, true);
                if (isNum(n->child[1]) && n->child[1]->num.isNeg()) e = "(" + e + ")";
                std::string s = base + "^" + e;
                if (parentPrec > P_POW) return "(" + s + ")";
                return s;
            }
            if (f == op::LIST) {
                // list literal: [a, b, c]
                std::string s = "[";
                for (size_t i = 0; i < n->child.size(); ++i) {
                    if (i) s += ",";
                    s += printRec(n->child[i], 0, false);
                }
                s += "]";
                return s;
            }
            if (f == op::NEG) {
                std::string a = printRec(n->child[0], P_NEG, false);
                std::string s = "-" + a;
                if (parentPrec > P_NEG) return "(" + s + ")";
                return s;
            }
            // ordinary function application
            std::string s = f + "(";
            for (size_t i = 0; i < n->child.size(); ++i) {
                if (i) s += ",";
                s += printRec(n->child[i], 0, false);
            }
            s += ")";
            return s;
        }
        default:
            return "?";
    }
}

} // namespace

std::string printTree(const Exptree* n) { return n ? printRec(n, 0, false) : std::string(""); }

} // namespace CAS
