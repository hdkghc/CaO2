/** @file /src/linalg2.cpp
 *  @brief Extended linear algebra functions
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
#include "cas/linalg2.hpp"

#include <algorithm>
#include <utility>

#include "cas/matrix.hpp"
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

bool compoundMatrix(const Exptree* m, std::vector<std::vector<Rational>>& out) {
    if (!isMatrixNode(m)) return false;
    size_t cols = matCols(m);
    if (cols == 0) return false;
    out.clear();
    for (const Exptree* row : m->child) {
        if (row->child.size() != cols) return false;
        std::vector<Rational> r;
        r.reserve(cols);
        for (const Exptree* e : row->child) {
            if (!isNum(e)) return false;
            r.push_back(e->num);
        }
        out.push_back(std::move(r));
    }
    return true;
}

Exptree* buildNumericMatrix(const std::vector<std::vector<Rational>>& a) {
    std::vector<Exptree*> rows;
    for (const auto& r : a) {
        std::vector<Exptree*> elems;
        for (const Rational& v : r) elems.push_back(mkNum(v));
        rows.push_back(mkFuncVec(op::LIST, std::move(elems)));
    }
    return mkFuncVec(op::MATRIX, std::move(rows));
}

Exptree* buildNumericVector(const std::vector<Rational>& a) {
    std::vector<Exptree*> elems;
    for (const Rational& v : a) elems.push_back(mkNum(v));
    return mkFuncVec(op::LIST, std::move(elems));
}

namespace {

/// RREF of A; returns rank, pivot columns, and modifies A in place
size_t rref(std::vector<std::vector<Rational>>& A, std::vector<size_t>& pivCols) {
    pivCols.clear();
    size_t m = A.size();
    if (m == 0) return 0;
    size_t n = A[0].size();
    size_t rank = 0;
    for (size_t c = 0; c < n && rank < m; ++c) {
        size_t piv = rank;
        while (piv < m && A[piv][c].isZero()) ++piv;
        if (piv == m) continue;
        std::swap(A[rank], A[piv]);
        Rational inv = Rational(1) / A[rank][c];
        for (size_t j = c; j < n; ++j) A[rank][j] *= inv;
        for (size_t i = 0; i < m; ++i) {
            if (i == rank || A[i][c].isZero()) continue;
            Rational f = A[i][c];
            for (size_t j = c; j < n; ++j) A[i][j] -= f * A[rank][j];
        }
        pivCols.push_back(c);
        ++rank;
    }
    return rank;
}

std::vector<std::vector<Rational>> matMul(const std::vector<std::vector<Rational>>& A,
                                          const std::vector<std::vector<Rational>>& B) {
    if (A.empty() || B.empty()) return {};
    size_t n = A.size(), k = B.size(), m = B[0].size();
    if (A[0].size() != k) return {};
    std::vector<std::vector<Rational>> C(n, std::vector<Rational>(m, Rational(0)));
    for (size_t i = 0; i < n; ++i)
        for (size_t t = 0; t < k; ++t) {
            if (A[i][t].isZero()) continue;
            for (size_t j = 0; j < m; ++j) C[i][j] += A[i][t] * B[t][j];
        }
    return C;
}

std::vector<std::vector<Rational>> matIdentity(size_t n) {
    std::vector<std::vector<Rational>> I(n, std::vector<Rational>(n, Rational(0)));
    for (size_t i = 0; i < n; ++i) I[i][i] = Rational(1);
    return I;
}

bool matInverse(const std::vector<std::vector<Rational>>& A,
                std::vector<std::vector<Rational>>& inv) {
    size_t n = A.size();
    if (n == 0) return false;
    for (const auto& r : A)
        if (r.size() != n) return false;
    std::vector<std::vector<Rational>> aug(n, std::vector<Rational>(2 * n, Rational(0)));
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) aug[i][j] = A[i][j];
        aug[i][n + i] = Rational(1);
    }
    for (size_t c = 0; c < n; ++c) {
        size_t piv = c;
        while (piv < n && aug[piv][c].isZero()) ++piv;
        if (piv == n) return false;
        std::swap(aug[c], aug[piv]);
        Rational d = aug[c][c];
        for (size_t j = 0; j < 2 * n; ++j) aug[c][j] /= d;
        for (size_t i = 0; i < n; ++i) {
            if (i == c || aug[i][c].isZero()) continue;
            Rational f = aug[i][c];
            for (size_t j = 0; j < 2 * n; ++j) aug[i][j] -= f * aug[c][j];
        }
    }
    inv.assign(n, std::vector<Rational>(n, Rational(0)));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) inv[i][j] = aug[i][n + j];
    return true;
}

// ---- linear expression extraction for linsolve ----

struct LinForm {
    std::vector<Rational> coeff;
    Rational c;
};

bool linAdd(const LinForm& a, const LinForm& b, int sgn, LinForm& out) {
    out.coeff.assign(a.coeff.size(), Rational(0));
    for (size_t i = 0; i < a.coeff.size(); ++i) out.coeff[i] = a.coeff[i] + (sgn > 0 ? b.coeff[i] : -b.coeff[i]);
    out.c = a.c + (sgn > 0 ? b.c : -b.c);
    return true;
}

bool linearize(const Exptree* e, const std::vector<std::string>& vars, LinForm& out) {
    size_t n = vars.size();
    out.coeff.assign(n, Rational(0));
    out.c = Rational(0);
    if (!e) return false;
    if (e->t == Exptree::T::Num) {
        out.c = e->num;
        return true;
    }
    if (e->t == Exptree::T::Var) {
        for (size_t i = 0; i < n; ++i)
            if (vars[i] == e->var) { out.coeff[i] = Rational(1); return true; }
        return false;
    }
    if (e->t != Exptree::T::Func) return false;
    const std::string& f = e->var;
    if (f == op::ADD || f == op::SUB) {
        if (e->child.size() != 2) return false;
        LinForm a, b;
        if (!linearize(e->child[0], vars, a) || !linearize(e->child[1], vars, b)) return false;
        return linAdd(a, b, f == op::ADD ? 1 : -1, out);
    }
    if (f == op::NEG && e->child.size() == 1) {
        LinForm a;
        if (!linearize(e->child[0], vars, a)) return false;
        out.coeff = a.coeff;
        for (Rational& v : out.coeff) v = -v;
        out.c = -a.c;
        return true;
    }
    if (f == op::MUL) {
        // at most one non-constant factor
        LinForm acc;
        acc.coeff.assign(n, Rational(0));
        acc.c = Rational(1);
        bool hasVar = false;
        for (const Exptree* ch : e->child) {
            LinForm a;
            if (!linearize(ch, vars, a)) return false;
            bool aVar = false;
            for (const Rational& v : a.coeff) if (!v.isZero()) { aVar = true; break; }
            if (aVar) {
                if (hasVar) return false;
                hasVar = true;
                for (size_t i = 0; i < n; ++i) acc.coeff[i] = a.coeff[i] * acc.c;
                acc.c = a.c * acc.c;
                hasVar = true;
            } else {
                for (Rational& v : acc.coeff) v *= a.c;
                acc.c *= a.c;
            }
        }
        out = acc;
        return true;
    }
    if (f == op::DIV && e->child.size() == 2) {
        LinForm a, b;
        if (!linearize(e->child[0], vars, a) || !linearize(e->child[1], vars, b)) return false;
        for (const Rational& v : b.coeff) if (!v.isZero()) return false;
        if (b.c.isZero()) return false;
        for (Rational& v : a.coeff) v /= b.c;
        a.c /= b.c;
        out = a;
        return true;
    }
    if (f == op::POW && e->child.size() == 2) {
        if (!isNum(e->child[1])) return false;
        Rational er = e->child[1]->num;
        if (er.isOne()) return linearize(e->child[0], vars, out);
        if (er.isZero()) { out.c = Rational(1); return true; }
        return false;
    }
    return false;
}

} // namespace

Exptree* simplifyLinalgHook(const std::string& f, const std::vector<Exptree*>& args) {
    auto finish = [&](Exptree* res) -> Exptree* {
        if (res) for (Exptree* a : args) freeTree(a);
        return res;
    };

    if (f == op::TRACE && args.size() == 1) {
        std::vector<std::vector<Rational>> A;
        if (!compoundMatrix(args[0], A) || A.empty() || A.size() != A[0].size()) return nullptr;
        Rational s(0);
        for (size_t i = 0; i < A.size(); ++i) s += A[i][i];
        return finish(mkNum(s));
    }

    if (f == op::CHARPOLY && (args.size() == 1 || args.size() == 2)) {
        std::string x = "x";
        if (args.size() == 2) {
            if (args[1]->t != Exptree::T::Var) return nullptr;
            x = args[1]->var;
        }
        std::vector<std::vector<Rational>> A;
        if (!compoundMatrix(args[0], A) || A.empty() || A.size() != A[0].size()) return nullptr;
        size_t n = A.size();
        // Faddeev-LeVerrier
        std::vector<std::vector<Rational>> B = matIdentity(n);
        std::vector<Rational> c(n + 1, Rational(0));
        c[0] = Rational(1);
        for (size_t k = 1; k <= n; ++k) {
            auto AB = matMul(A, B);
            Rational tr(0);
            for (size_t i = 0; i < n; ++i) tr += AB[i][i];
            c[k] = -tr / Rational((int64_t)k);
            for (size_t i = 0; i < n; ++i) AB[i][i] += c[k];
            B = std::move(AB);
        }
        Poly p;
        p.a.assign(n + 1, Rational(0));
        for (size_t k = 0; k <= n; ++k) p.a[n - k] = c[k];
        p.trim();
        return finish(simplify(fromPoly(p, x)));
    }

    if (f == op::NULLSPACE && args.size() == 1) {
        std::vector<std::vector<Rational>> A;
        if (!compoundMatrix(args[0], A) || A.empty()) return nullptr;
        size_t n = A[0].size();
        std::vector<size_t> piv;
        size_t rank = rref(A, piv);
        std::vector<Exptree*> basis;
        for (size_t c = 0; c < n; ++c) {
            if (std::find(piv.begin(), piv.end(), c) != piv.end()) continue;
            std::vector<Rational> v(n, Rational(0));
            v[c] = Rational(1);
            for (size_t r = 0; r < rank; ++r) v[piv[r]] = -A[r][c];
            basis.push_back(buildNumericVector(v));
        }
        return finish(mkFuncVec(op::LIST, std::move(basis)));
    }

    if (f == op::COLUMNSPACE && args.size() == 1) {
        std::vector<std::vector<Rational>> A;
        if (!compoundMatrix(args[0], A) || A.empty()) return nullptr;
        size_t rows = A.size();
        std::vector<std::vector<Rational>> C = A;
        std::vector<size_t> piv;
        rref(C, piv);
        std::vector<Exptree*> basis;
        for (size_t c : piv) {
            std::vector<Rational> v(rows);
            for (size_t r = 0; r < rows; ++r) v[r] = A[r][c];
            basis.push_back(buildNumericVector(v));
        }
        return finish(mkFuncVec(op::LIST, std::move(basis)));
    }

    if (f == op::ROWSPACE && args.size() == 1) {
        std::vector<std::vector<Rational>> A;
        if (!compoundMatrix(args[0], A) || A.empty()) return nullptr;
        std::vector<size_t> piv;
        size_t rank = rref(A, piv);
        std::vector<Exptree*> basis;
        for (size_t r = 0; r < rank; ++r) basis.push_back(buildNumericVector(A[r]));
        return finish(mkFuncVec(op::LIST, std::move(basis)));
    }

    if (f == op::LINSOLVE && args.size() == 2) {
        if (args[0]->t != Exptree::T::Func || args[0]->var != op::LIST) return nullptr;
        if (args[1]->t != Exptree::T::Func || args[1]->var != op::LIST) return nullptr;
        std::vector<std::string> vars;
        for (Exptree* v : args[1]->child) {
            if (v->t != Exptree::T::Var) return nullptr;
            vars.push_back(v->var);
        }
        size_t n = vars.size();
        if (n == 0) return nullptr;
        std::vector<std::vector<Rational>> sys;
        std::vector<Rational> rhs;
        for (Exptree* eqNode : args[0]->child) {
            const Exptree* lhs = eqNode;
            const Exptree* right = nullptr;
            if (eqNode->t == Exptree::T::Func && eqNode->var == "=" && eqNode->child.size() == 2) {
                lhs = eqNode->child[0];
                right = eqNode->child[1];
            }
            LinForm lf, rf;
            if (!linearize(lhs, vars, lf)) return nullptr;
            if (right) {
                if (!linearize(right, vars, rf)) return nullptr;
                for (size_t i = 0; i < n; ++i) lf.coeff[i] -= rf.coeff[i];
                lf.c -= rf.c;
            }
            for (const Rational& v : lf.coeff) if (v.isNaN() || v.isInf()) return nullptr;
            sys.push_back(lf.coeff);
            rhs.push_back(-lf.c);
        }
        size_t m = sys.size();
        std::vector<std::vector<Rational>> aug(m, std::vector<Rational>(n + 1, Rational(0)));
        for (size_t i = 0; i < m; ++i) {
            for (size_t j = 0; j < n; ++j) aug[i][j] = sys[i][j];
            aug[i][n] = rhs[i];
        }
        std::vector<size_t> piv;
        // RREF on coefficient part only: temporarily strip last col? implement manually
        size_t rank = 0;
        for (size_t c = 0; c < n && rank < m; ++c) {
            size_t p = rank;
            while (p < m && aug[p][c].isZero()) ++p;
            if (p == m) continue;
            std::swap(aug[rank], aug[p]);
            Rational inv = Rational(1) / aug[rank][c];
            for (size_t j = c; j <= n; ++j) aug[rank][j] *= inv;
            for (size_t i = 0; i < m; ++i) {
                if (i == rank || aug[i][c].isZero()) continue;
                Rational fac = aug[i][c];
                for (size_t j = c; j <= n; ++j) aug[i][j] -= fac * aug[rank][j];
            }
            piv.push_back(c);
            ++rank;
        }
        for (size_t i = rank; i < m; ++i)
            if (!aug[i][n].isZero()) {
                // inconsistent
                std::vector<Exptree*> none;
                return finish(mkFuncVec(op::LIST, std::move(none)));
            }
        // free variables as r1, r2, ...
        std::vector<int> freeIndex(n, -1);
        int freeCnt = 0;
        for (size_t c = 0; c < n; ++c) {
            if (std::find(piv.begin(), piv.end(), c) == piv.end()) freeIndex[c] = freeCnt++;
        }
        std::vector<Exptree*> eqs;
        for (size_t c = 0; c < n; ++c) {
            auto it = std::find(piv.begin(), piv.end(), c);
            if (it == piv.end()) continue;
            size_t r = (size_t)(it - piv.begin());
            // value = rhs - sum_free aug[r][f] * rvar
            Exptree* val = mkNum(aug[r][n]);
            for (size_t fc = 0; fc < n; ++fc) {
                if (freeIndex[fc] < 0 || aug[r][fc].isZero()) continue;
                std::string fname = "r" + std::to_string(freeIndex[fc] + 1);
                Exptree* term = mkFunc(op::MUL, {mkNum(aug[r][fc]), mkVar(fname)});
                val = mkFunc(op::SUB, {val, term});
            }
            Exptree* varNode = mkVar(vars[c]);
            eqs.push_back(mkFunc("=", {varNode, simplify(val)}));
        }
        return finish(mkFuncVec(op::LIST, std::move(eqs)));
    }

    if (f == op::MATPOW && args.size() == 2) {
        std::vector<std::vector<Rational>> A;
        if (!compoundMatrix(args[0], A) || A.empty() || A.size() != A[0].size()) return nullptr;
        if (!isNum(args[1]) || !args[1]->num.isInt() || args[1]->num.isNaN() || args[1]->num.isInf())
            return nullptr;
        int64_t e = args[1]->num.num.toInt64();
        size_t n = A.size();
        std::vector<std::vector<Rational>> base = A;
        if (e < 0) {
            if (!matInverse(A, base)) return nullptr;
            e = -e;
            if (e < 0) return nullptr;
        }
        auto acc = matIdentity(n);
        while (e > 0) {
            if (e & 1) acc = matMul(acc, base);
            e >>= 1;
            if (e) base = matMul(base, base);
        }
        return finish(buildNumericMatrix(acc));
    }

    return nullptr;
}

} // namespace CAS
