/** @file /src/latex.cpp
 *  @brief LaTeX rendering of expression trees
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
#include "cas/latex.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace CAS {

namespace {

constexpr int LP_ADD = 1;
constexpr int LP_MUL = 2;
constexpr int LP_NEG = 3;
constexpr int LP_POW = 4;
constexpr int LP_ATOM = 10;

std::string numLatex(const Rational& v) {
    if (v.isNaN()) return "\\mathrm{nan}";
    if (v.isInf()) return v.isNeg() ? "-\\infty" : "\\infty";
    std::string n = v.num.toString();
    if (v.den.isOne()) return n;
    std::string sign = v.num.isNeg() ? "-" : "";
    if (v.num.isNeg()) n = (-v.num).toString();
    return sign + "\\frac{" + n + "}{" + v.den.toString() + "}";
}

std::string varLatex(const std::string& name) {
    if (name == "pi") return "\\pi";
    if (name == "alpha") return "\\alpha";
    if (name == "beta") return "\\beta";
    if (name == "gamma") return "\\gamma";
    if (name == "theta") return "\\theta";
    if (name == "lambda") return "\\lambda";
    if (name == "phi") return "\\phi";
    if (name == "omega") return "\\omega";
    return name;
}

std::string ltx(const Exptree* n, int parentPrec, bool isRight);

bool isNegNode(const Exptree* n) {
    if (isNum(n)) return n->num.isNeg();
    if (n->t != Exptree::T::Func) return false;
    if (n->var == op::NEG) return true;
    if (n->var == op::MUL) {
        for (const Exptree* c : n->child) {
            if (isNum(c)) return c->num.isNeg();
        }
    }
    return false;
}

/// print node without a leading minus sign; caller prepends the sign
std::string ltxAbs(const Exptree* n) {
    if (isNum(n)) {
        if (n->num.isNeg()) return numLatex(-n->num);
        return numLatex(n->num);
    }
    if (n->t == Exptree::T::Func && n->var == op::NEG && n->child.size() == 1) {
        return ltx(n->child[0], LP_ADD, false);
    }
    if (n->t == Exptree::T::Func && n->var == op::MUL) {
        Rational coeff(1);
        std::vector<const Exptree*> factors;
        for (const Exptree* c : n->child) {
            if (isNum(c)) coeff *= c->num;
            else factors.push_back(c);
        }
        if (coeff.isNeg()) coeff = -coeff;
        std::string s;
        if (!coeff.isOne() || factors.empty()) {
            s += numLatex(coeff);
            if (!factors.empty()) s += " ";
        }
        for (size_t i = 0; i < factors.size(); ++i) {
            if (i) s += " ";
            s += ltx(factors[i], LP_MUL, false);
        }
        return s;
    }
    return ltx(n, 0, false);
}

std::string funcArgsLatex(const Exptree* n) {
    std::string s;
    for (size_t i = 0; i < n->child.size(); ++i) {
        if (i) s += ", ";
        s += ltx(n->child[i], 0, false);
    }
    return s;
}

std::string ltx(const Exptree* n, int parentPrec, bool isRight) {
    if (!n) return "";
    switch (n->t) {
        case Exptree::T::Num: {
            if (n->num.isNeg() && parentPrec > 0 && !(parentPrec == LP_ADD && !isRight)) {
                return "\\left(" + numLatex(n->num) + "\\right)";
            }
            return numLatex(n->num);
        }
        case Exptree::T::Var:
            return varLatex(n->var);
        case Exptree::T::Func: {
            const std::string& f = n->var;
            if (f == op::ADD) {
                std::vector<const Exptree*> terms;
                std::vector<const Exptree*> stack = {n};
                while (!stack.empty()) {
                    const Exptree* cur = stack.back();
                    stack.pop_back();
                    if (cur->t == Exptree::T::Func && cur->var == op::ADD && cur->child.size() == 2) {
                        stack.push_back(cur->child[1]);
                        stack.push_back(cur->child[0]);
                    } else {
                        terms.push_back(cur);
                    }
                }
                std::string s;
                for (size_t i = 0; i < terms.size(); ++i) {
                    bool neg = isNegNode(terms[i]);
                    std::string part = neg ? ltxAbs(terms[i]) : ltx(terms[i], 0, false);
                    if (i == 0) {
                        s += (neg ? "-" : "") + part;
                    } else {
                        s += neg ? " - " : " + ";
                        s += part;
                    }
                }
                if (parentPrec > LP_ADD || (parentPrec == LP_ADD && isRight))
                    return "\\left(" + s + "\\right)";
                return s;
            }
            if (f == op::SUB && n->child.size() == 2) {
                std::string s = ltx(n->child[0], LP_ADD, false) + " - " + ltx(n->child[1], LP_ADD, true);
                if (parentPrec > LP_ADD || (parentPrec == LP_ADD && isRight))
                    return "\\left(" + s + "\\right)";
                return s;
            }
            if (f == op::MUL) {
                std::string s = ltxAbs(n);
                if (parentPrec > LP_MUL || (parentPrec == LP_MUL && isRight))
                    return "\\left(" + s + "\\right)";
                return s;
            }
            if (f == op::DIV && n->child.size() == 2) {
                const Exptree* num = n->child[0];
                const Exptree* den = n->child[1];
                bool neg = isNegNode(num);
                std::string ns = neg ? ltxAbs(num) : ltx(num, 0, false);
                std::string ds = ltx(den, 0, false);
                std::string s = std::string(neg ? "-" : "") + "\\frac{" + ns + "}{" + ds + "}";
                if (parentPrec > LP_MUL || (parentPrec == LP_MUL && isRight))
                    return "\\left(" + s + "\\right)";
                return s;
            }
            if (f == op::POW && n->child.size() == 2) {
                std::string base = ltx(n->child[0], LP_POW, false);
                if (!(n->child[0]->t == Exptree::T::Var ||
                      (n->child[0]->t == Exptree::T::Num && !n->child[0]->num.isNeg()))) {
                    base = "\\left(" + ltx(n->child[0], 0, false) + "\\right)";
                }
                std::string e = ltx(n->child[1], LP_POW, true);
                std::string s = base + "^{" + e + "}";
                if (parentPrec > LP_POW) return "\\left(" + s + "\\right)";
                return s;
            }
            if (f == op::NEG && n->child.size() == 1) {
                std::string s = "-" + ltx(n->child[0], LP_NEG, false);
                if (parentPrec > LP_NEG) return "\\left(" + s + "\\right)";
                return s;
            }
            if (f == op::SQRT && n->child.size() == 1) {
                return "\\sqrt{" + ltx(n->child[0], 0, false) + "}";
            }
            if (f == op::EXP && n->child.size() == 1) {
                return "e^{" + ltx(n->child[0], 0, false) + "}";
            }
            if (f == op::ABS && n->child.size() == 1) {
                return "\\left|" + ltx(n->child[0], 0, false) + "\\right|";
            }
            if (f == op::LIST) {
                std::string s = "\\left[";
                for (size_t i = 0; i < n->child.size(); ++i) {
                    if (i) s += ", ";
                    s += ltx(n->child[i], 0, false);
                }
                return s + "\\right]";
            }
            if (f == op::MATRIX) {
                std::string s = "\\begin{pmatrix}";
                for (size_t i = 0; i < n->child.size(); ++i) {
                    if (i) s += " \\\\ ";
                    const Exptree* row = n->child[i];
                    if (row->t == Exptree::T::Func && row->var == op::LIST) {
                        for (size_t j = 0; j < row->child.size(); ++j) {
                            if (j) s += " & ";
                            s += ltx(row->child[j], 0, false);
                        }
                    } else {
                        s += ltx(row, 0, false);
                    }
                }
                return s + "\\end{pmatrix}";
            }
            static const struct { const char* name; const char* tex; } kFns[] = {
                {"sin", "\\sin"}, {"cos", "\\cos"}, {"tan", "\\tan"},
                {"sinh", "\\sinh"}, {"cosh", "\\cosh"}, {"tanh", "\\tanh"},
                {"ln", "\\ln"}, {"atan", "\\arctan"}, {"asin", "\\arcsin"},
                {"acos", "\\arccos"}, {"abs", "\\left|"},
            };
            std::string fname;
            for (const auto& kv : kFns) {
                if (f == kv.name) { fname = kv.tex; break; }
            }
            if (fname.empty()) fname = "\\operatorname{" + f + "}";
            return fname + "\\left(" + funcArgsLatex(n) + "\\right)";
        }
        default:
            return "?";
    }
}

} // namespace

std::string printLatex(const Exptree* e) { return ltx(e, 0, false); }

Exptree* simplifyLatexHook(const std::string& f, const std::vector<Exptree*>& args) {
    if (f != op::TEX || args.size() != 1) return nullptr;
    std::string s = printLatex(args[0]);
    Exptree* res = mkVar(s);
    for (Exptree* a : args) freeTree(a);
    return res;
}

} // namespace CAS
