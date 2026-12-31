/** @file /src/matrix.cpp
 *  @brief Vector and matrix evaluation for the CAS module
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
#include "cas/matrix.hpp"

#include "cas/simplify.hpp"

namespace CAS {

namespace {

bool isList(const Exptree* e) {
    return e && e->t == Exptree::T::Func && e->var == op::LIST;
}

Exptree* clone(const Exptree* n) { return cloneTree(n); }

// ---------------------------------------------------------------- extraction

/// rational value of a numeric element node, nullptr otherwise
const Rational* elemVal(const Exptree* e) {
    if (e && isNum(e)) return &e->num;
    return nullptr;
}

/// dense rational view of a rectangular numeric matrix; false if any element symbolic
bool denseMatrix(const Exptree* m, std::vector<std::vector<Rational>>& out) {
    if (!isMatrixNode(m)) return false;
    size_t cols = matCols(m);
    if (cols == 0) return false;
    out.clear();
    for (const Exptree* row : m->child) {
        std::vector<Rational> r;
        r.reserve(cols);
        for (const Exptree* e : row->child) {
            const Rational* v = elemVal(e);
            if (!v) return false;
            r.push_back(*v);
        }
        out.push_back(std::move(r));
    }
    return true;
}

bool denseVector(const Exptree* v, std::vector<Rational>& out) {
    if (!isVectorNode(v)) return false;
    out.clear();
    for (const Exptree* e : v->child) {
        const Rational* r = elemVal(e);
        if (!r) return false;
        out.push_back(*r);
    }
    return true;
}

// ---------------------------------------------------------------- builders

Exptree* buildNumMatrix(const std::vector<std::vector<Rational>>& a) {
    std::vector<Exptree*> rows;
    for (const auto& r : a) {
        std::vector<Exptree*> elems;
        for (const Rational& v : r) elems.push_back(mkNum(v));
        rows.push_back(mkFuncVec(op::LIST, std::move(elems)));
    }
    return mkFuncVec(op::MATRIX, std::move(rows));
}

Exptree* buildNumVector(const std::vector<Rational>& a) {
    std::vector<Exptree*> elems;
    for (const Rational& v : a) elems.push_back(mkNum(v));
    return mkFuncVec(op::LIST, std::move(elems));
}

/// deep-build a symbolic matrix/list clone (elements may be arbitrary trees)
Exptree* buildSymMatrix(const std::vector<std::vector<Exptree*>>& elems) {
    std::vector<Exptree*> rows;
    for (const auto& r : elems) {
        std::vector<Exptree*> rowElems;
        for (Exptree* e : r) rowElems.push_back(e);
        rows.push_back(mkFuncVec(op::LIST, std::move(rowElems)));
    }
    return mkFuncVec(op::MATRIX, std::move(rows));
}

// ---------------------------------------------------------------- arithmetic

/// extract rational entries of a row list, nullptr if symbolic

/// elementwise a + b (both matrices, same shape); consumes both
Exptree* addMatrices(Exptree* a, Exptree* b) {
    std::vector<std::vector<Exptree*>> out;
    for (size_t i = 0; i < a->child.size(); ++i) {
        std::vector<Exptree*> row;
        const auto& ra = a->child[i]->child;
        const auto& rb = b->child[i]->child;
        for (size_t j = 0; j < ra.size(); ++j) {
            row.push_back(simplify(mkFunc(op::ADD, {clone(ra[j]), clone(rb[j])})));
        }
        out.push_back(std::move(row));
    }
    freeTree(a);
    freeTree(b);
    return buildSymMatrix(out);
}

/// scale a vector or matrix by a rational scalar (consumes m)
Exptree* scaleMatrix(Exptree* m, const Rational& c) {
    if (isVectorNode(m)) {
        bool allNum = true;
        for (const Exptree* e : m->child)
            if (!isNum(e)) { allNum = false; break; }
        if (allNum) {
            std::vector<Rational> d;
            denseVector(m, d);
            for (Rational& v : d) v = v * c;
            freeTree(m);
            return buildNumVector(d);
        }
        if (c.isOne()) return m;
        return mkFunc(op::MUL, {mkNum(c), m});
    }
    bool allNum = true;
    for (const Exptree* row : m->child)
        for (const Exptree* e : row->child)
            if (!isNum(e)) { allNum = false; break; }
    if (allNum) {
        std::vector<std::vector<Rational>> d;
        denseMatrix(m, d);
        for (auto& r : d)
            for (Rational& v : r) v = v * c;
        freeTree(m);
        return buildNumMatrix(d);
    }
    if (c.isOne()) return m;
    return mkFunc(op::MUL, {mkNum(c), m});  // caller returns as-is (no re-simplify)
}

/**
 *  @brief dot(A, B): vector·vector -> scalar, matrix·vector -> vector,
 *         vector·matrix -> vector, matrix·matrix -> matrix.
 *  Consumes both arguments on success; returns nullptr leaving them intact
 *  when shapes are incompatible.
 */
Exptree* dotEval(Exptree* a, Exptree* b) {
    bool av = isVectorNode(a), bv = isVectorNode(b);
    bool am = isMatrixNode(a), bm = isMatrixNode(b);

    if (av && bv) {
        if (a->child.size() != b->child.size()) return nullptr;
        Exptree* sum = nullptr;
        for (size_t i = 0; i < a->child.size(); ++i) {
            Exptree* prod = mkFunc(op::MUL, {clone(a->child[i]), clone(b->child[i])});
            sum = sum ? mkFunc(op::ADD, {sum, prod}) : prod;
        }
        freeTree(a);
        freeTree(b);
        return simplify(sum ? sum : mkNum(0));
    }
    if (am && bv) {
        size_t n = matCols(a);
        if (n == 0 || a->child[0]->child.size() != b->child.size()) return nullptr;
        std::vector<Exptree*> out;
        for (Exptree* row : a->child) {
            Exptree* sum = nullptr;
            for (size_t j = 0; j < n; ++j) {
                Exptree* prod = mkFunc(op::MUL, {clone(row->child[j]), clone(b->child[j])});
                sum = sum ? mkFunc(op::ADD, {sum, prod}) : prod;
            }
            out.push_back(sum ? simplify(sum) : mkNum(0));
        }
        freeTree(a);
        freeTree(b);
        return mkFuncVec(op::LIST, std::move(out));
    }
    if (av && bm) {
        size_t m = a->child.size();
        if (matRows(b) != m) return nullptr;
        size_t p = matCols(b);
        if (p == 0) return nullptr;
        std::vector<Exptree*> out;
        for (size_t j = 0; j < p; ++j) {
            Exptree* sum = nullptr;
            for (size_t i = 0; i < m; ++i) {
                Exptree* prod =
                    mkFunc(op::MUL, {clone(a->child[i]), clone(b->child[i]->child[j])});
                sum = sum ? mkFunc(op::ADD, {sum, prod}) : prod;
            }
            out.push_back(sum ? simplify(sum) : mkNum(0));
        }
        freeTree(a);
        freeTree(b);
        return mkFuncVec(op::LIST, std::move(out));
    }
    if (am && bm) {
        size_t n = matCols(a);
        size_t p = matCols(b);
        if (n == 0 || p == 0 || matRows(b) != n) return nullptr;
        std::vector<std::vector<Exptree*>> out;
        for (Exptree* row : a->child) {
            std::vector<Exptree*> orow;
            for (size_t j = 0; j < p; ++j) {
                Exptree* sum = nullptr;
                for (size_t k = 0; k < n; ++k) {
                    Exptree* prod = mkFunc(op::MUL, {clone(row->child[k]),
                                                     clone(b->child[k]->child[j])});
                    sum = sum ? mkFunc(op::ADD, {sum, prod}) : prod;
                }
                orow.push_back(sum ? simplify(sum) : mkNum(0));
            }
            out.push_back(std::move(orow));
        }
        freeTree(a);
        freeTree(b);
        return buildSymMatrix(out);
    }
    (void)0;
    return nullptr;  // scalar·scalar handled by the normal product path
}

// ---------------------------------------------------------------- det / rank / invert

/// Bareiss fraction-free determinant over the rationals
Rational bareissDet(std::vector<std::vector<Rational>> a) {
    size_t n = a.size();
    if (n == 0) return Rational(0);
    Rational sign(1);
    Rational prev(1);
    for (size_t k = 0; k + 1 < n; ++k) {
        if (a[k][k].isZero()) {
            size_t p = n;
            for (size_t i = k + 1; i < n; ++i)
                if (!a[i][k].isZero()) { p = i; break; }
            if (p == n) return Rational(0);
            std::swap(a[k], a[p]);
            sign = -sign;
        }
        for (size_t i = k + 1; i < n; ++i)
            for (size_t j = k + 1; j < n; ++j)
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) / prev;
        prev = a[k][k];
    }
    return sign * a[n - 1][n - 1];
}

/// numeric inverse via Gauss-Jordan on [A | I]; nullptr when singular
Exptree* invertNumeric(const std::vector<std::vector<Rational>>& a) {
    size_t n = a.size();
    std::vector<std::vector<Rational>> w = a;
    // augmented identity
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) w[i].push_back(i == j ? Rational(1) : Rational(0));
    }
    for (size_t k = 0; k < n; ++k) {
        size_t p = n;
        for (size_t i = k; i < n; ++i)
            if (!w[i][k].isZero()) { p = i; break; }
        if (p == n) return nullptr;  // singular
        if (p != k) std::swap(w[k], w[p]);
        Rational piv = w[k][k];
        for (size_t j = 0; j < 2 * n; ++j) w[k][j] = w[k][j] / piv;
        for (size_t i = 0; i < n; ++i) {
            if (i == k || w[i][k].isZero()) continue;
            Rational f = w[i][k];
            for (size_t j = 0; j < 2 * n; ++j) w[i][j] = w[i][j] - f * w[k][j];
        }
    }
    std::vector<std::vector<Rational>> inv;
    for (size_t i = 0; i < n; ++i)
        inv.push_back(std::vector<Rational>(w[i].begin() + n, w[i].end()));
    return buildNumMatrix(inv);
}

/// classical adjugate: adj(A) = det(A) * A^-1 (numeric, nonsingular only)
Exptree* adjointNumeric(const std::vector<std::vector<Rational>>& a) {
    Rational d = bareissDet(a);
    if (d.isZero()) return nullptr;
    Exptree* inv = invertNumeric(a);
    if (!inv) return nullptr;
    std::vector<std::vector<Rational>> dinv;
    denseMatrix(inv, dinv);
    freeTree(inv);
    for (size_t i = 0; i < dinv.size(); ++i)
        for (size_t j = 0; j < dinv[i].size(); ++j) dinv[i][j] = dinv[i][j] * d;
    return buildNumMatrix(dinv);
}

size_t rankNumeric(std::vector<std::vector<Rational>> a) {
    size_t m = a.size();
    size_t n = m ? a[0].size() : 0;
    size_t rank = 0;
    for (size_t col = 0; col < n && rank < m; ++col) {
        size_t p = m;
        for (size_t i = rank; i < m; ++i)
            if (!a[i][col].isZero()) { p = i; break; }
        if (p == m) continue;
        std::swap(a[rank], a[p]);
        for (size_t i = rank + 1; i < m; ++i) {
            if (a[i][col].isZero()) continue;
            Rational f = a[i][col] / a[rank][col];
            for (size_t j = col; j < n; ++j) a[i][j] = a[i][j] - f * a[rank][j];
        }
        ++rank;
    }
    return rank;
}

// ---------------------------------------------------------------- helpers for hooks

Exptree* transposeTree(const Exptree* m) {
    if (isVectorNode(m)) {
        // column vector: [a,b,c] -> matrix([a],[b],[c])
        std::vector<Exptree*> rows;
        for (const Exptree* e : m->child) {
            std::vector<Exptree*> row;
            row.push_back(clone(e));
            rows.push_back(mkFuncVec(op::LIST, std::move(row)));
        }
        return mkFuncVec(op::MATRIX, std::move(rows));
    }
    if (!isMatrixNode(m)) return nullptr;
    size_t cols = matCols(m);
    if (cols == 0) return nullptr;
    std::vector<std::vector<Exptree*>> out(cols);
    for (const Exptree* row : m->child)
        for (size_t j = 0; j < cols; ++j) out[j].push_back(clone(row->child[j]));
    return buildSymMatrix(out);
}

// ---------------------------------------------------------------- eigenvalues

/// Faddeev–LeVerrier: monic char poly coeffs c1..cn (λ^n + c1 λ^(n-1) + ... + cn)
std::vector<Rational> charPolyCoeffs(const std::vector<std::vector<Rational>>& A) {
    size_t n = A.size();
    std::vector<std::vector<Rational>> M(n, std::vector<Rational>(n, Rational(0)));
    for (size_t i = 0; i < n; ++i) M[i][i] = Rational(1);  // M_0 = I
    std::vector<Rational> c(n + 1, Rational(0));
    c[0] = Rational(1);
    for (size_t k = 1; k <= n; ++k) {
        // AM = A * M_{k-1}
        std::vector<std::vector<Rational>> AM(n, std::vector<Rational>(n, Rational(0)));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) {
                Rational s(0);
                for (size_t l = 0; l < n; ++l) s += A[i][l] * M[l][j];
                AM[i][j] = s;
            }
        Rational tr(0);
        for (size_t i = 0; i < n; ++i) tr += AM[i][i];
        c[k] = Rational(-1) * tr / Rational((int64_t)k);
        for (size_t i = 0; i < n; ++i) AM[i][i] += c[k];
        M = std::move(AM);
    }
    return c;
}

Rational evalPoly(const std::vector<Rational>& c, const Rational& lam) {
    // c[0..n], monic: lam^n + c[1] lam^(n-1) + ... + c[n]
    Rational acc = c[0];
    for (size_t i = 1; i < c.size(); ++i) acc = acc * lam + c[i];
    return acc;
}

/// rational r is a perfect square of a rational; outputs the root
bool isPerfectSquareRat(const Rational& r, Rational& root) {
    if (r.sgn() < 0 || r.isInf() || r.isNaN()) return false;
    BigInt rn = BigInt::isqrt(r.num);
    if (rn * rn != r.num) return false;
    BigInt rd = BigInt::isqrt(r.den);
    if (rd * rd != r.den) return false;
    root = Rational(std::move(rn), std::move(rd));
    return true;
}

/// Gershgorin bound: max_i (|a_ii| + sum_j!=i |a_ij|)
Rational gershgorinBound(const std::vector<std::vector<Rational>>& A) {
    Rational b(0);
    for (const auto& row : A) {
        Rational s(0);
        for (size_t j = 0; j < row.size(); ++j) {
            Rational v = row[j].abs();
            s += v;
        }
        if (s > b) b = s;
    }
    return b;
}

/// roots of a monic quadratic lam^2 + p*lam + q as expression trees
std::vector<Exptree*> quadraticRootsExpr(const Rational& p, const Rational& q) {
    Rational disc = p * p - Rational(4) * q;
    std::vector<Exptree*> out;
    out.push_back(simplify(mkFunc(op::DIV, {mkFunc(op::ADD, {mkNum(-p), mkFunc(op::SQRT, {mkNum(disc)})}),
                                            mkNum(2)})));
    out.push_back(simplify(mkFunc(op::DIV, {mkFunc(op::SUB, {mkNum(-p), mkFunc(op::SQRT, {mkNum(disc)})}),
                                            mkNum(2)})));
    return out;
}

/// exact rational eigenvalues (with multiplicity) of a numeric square matrix;
/// empty when any eigenvalue is irrational
std::vector<Rational> rationalEigenvalues(const std::vector<std::vector<Rational>>& A) {
    size_t n = A.size();
    std::vector<Rational> c = charPolyCoeffs(A);
    std::vector<Rational> lams;
    if (n == 2) {
        Rational disc = c[1] * c[1] - Rational(4) * c[2];
        Rational root;
        if (isPerfectSquareRat(disc, root)) {
            Rational p = c[1];
            lams.push_back((-p + root) / Rational(2));
            lams.push_back((-p - root) / Rational(2));
        }
        return lams;
    }
    if (n == 3) {
        // integer root scan within the Gershgorin bound
        Rational B = gershgorinBound(A);
        int64_t bound = B.isInt() ? B.num.toInt64() : B.num.toInt64() + 1;
        Rational r;
        bool found = false;
        for (int64_t lam = -bound; lam <= bound && !found; ++lam) {
            if (evalPoly(c, Rational(lam)).isZero()) {
                r = Rational(lam);
                found = true;
            }
        }
        if (!found) return lams;
        lams.push_back(r);
        // deflate: lam^3 + c1 lam^2 + c2 lam + c3 = (lam - r)(lam^2 + p lam + q)
        Rational p = c[1] + r;
        Rational q = c[2] + p * r;
        Rational disc = p * p - Rational(4) * q;
        Rational root;
        if (isPerfectSquareRat(disc, root)) {
            lams.push_back((-p + root) / Rational(2));
            lams.push_back((-p - root) / Rational(2));
        } else {
            lams.clear();  // irrational eigenvalues: skip entirely
        }
        return lams;
    }
    return lams;
}

/// basis of the nullspace of a numeric square matrix (RREF with free columns)
std::vector<std::vector<Rational>> nullspaceBasis(std::vector<std::vector<Rational>> w) {
    size_t n = w.size();
    size_t m = n ? w[0].size() : 0;
    size_t rank = 0;
    for (size_t col = 0; col < m && rank < n; ++col) {
        size_t p = n;
        for (size_t i = rank; i < n; ++i)
            if (!w[i][col].isZero()) { p = i; break; }
        if (p == n) continue;
        std::swap(w[rank], w[p]);
        Rational piv = w[rank][col];
        for (size_t j = 0; j < m; ++j) w[rank][j] = w[rank][j] / piv;
        for (size_t i = 0; i < n; ++i) {
            if (i == rank || w[i][col].isZero()) continue;
            Rational f = w[i][col];
            for (size_t j = 0; j < m; ++j) w[i][j] = w[i][j] - f * w[rank][j];
        }
        ++rank;
    }
    std::vector<size_t> pivotCols;
    for (size_t i = 0; i < rank; ++i) {
        for (size_t j = 0; j < m; ++j)
            if (!w[i][j].isZero()) { pivotCols.push_back(j); break; }
    }
    std::vector<std::vector<Rational>> basis;
    for (size_t freeCol = 0; freeCol < m; ++freeCol) {
        bool isPivot = false;
        for (size_t pc : pivotCols)
            if (pc == freeCol) { isPivot = true; break; }
        if (isPivot) continue;
        std::vector<Rational> v(m, Rational(0));
        v[freeCol] = Rational(1);
        for (size_t i = 0; i < rank; ++i) v[pivotCols[i]] = -w[i][freeCol];
        basis.push_back(std::move(v));
    }
    return basis;
}

} // namespace

// ---------------------------------------------------------------- predicates

bool isMatrixNode(const Exptree* e) {
    if (!e || e->t != Exptree::T::Func || e->var != op::MATRIX || e->child.empty())
        return false;
    for (const Exptree* row : e->child)
        if (!isList(row)) return false;
    return true;
}

bool isVectorNode(const Exptree* e) {
    return isList(e);
}

size_t matRows(const Exptree* m) {
    return isMatrixNode(m) ? m->child.size() : 0;
}

size_t matCols(const Exptree* m) {
    if (!isMatrixNode(m)) return 0;
    size_t c = m->child[0]->child.size();
    for (const Exptree* row : m->child)
        if (row->child.size() != c) return 0;  // ragged
    return c;
}

// ---------------------------------------------------------------- function hook

Exptree* simplifyMatrixFunc(const std::string& f, const std::vector<Exptree*>& args) {
    // ---- ident(n) -> identity matrix
    if (f == op::IDENT && args.size() == 1 && isNum(args[0]) && args[0]->num.isInt() &&
        args[0]->num.sgn() > 0 && args[0]->num.den.isOne()) {
        int64_t n = args[0]->num.num.toInt64();
        g_pool().free(args[0]);
        if (n <= 0 || n > 64) return mkFunc(op::IDENT, {mkNum(n)});
        std::vector<std::vector<Rational>> a(n, std::vector<Rational>(n, Rational(0)));
        for (size_t i = 0; i < (size_t)n; ++i) a[i][i] = Rational(1);
        return buildNumMatrix(a);
    }

    // ---- det(M)
    if (f == op::DET && args.size() == 1) {
        if (isNum(args[0])) {  // det(scalar) = scalar
            Exptree* r = args[0];
            return r;
        }
        std::vector<std::vector<Rational>> d;
        if (isMatrixNode(args[0]) && matRows(args[0]) == matCols(args[0]) &&
            denseMatrix(args[0], d)) {
            freeTree(args[0]);
            return mkNum(bareissDet(d));
        }
        return nullptr;  // symbolic det stays
    }

    // ---- transpose(M) works on symbolic entries too
    if (f == op::TRANSPOSE && args.size() == 1) {
        Exptree* r = transposeTree(args[0]);
        if (r) {
            freeTree(args[0]);
            return r;
        }
        return nullptr;
    }

    // ---- numeric-only functions
    auto numericSquare = [&](std::vector<std::vector<Rational>>& d) -> bool {
        return args.size() == 1 && isMatrixNode(args[0]) &&
               matRows(args[0]) == matCols(args[0]) && matRows(args[0]) > 0 &&
               denseMatrix(args[0], d);
    };

    if (f == op::INVERT && args.size() == 1) {
        std::vector<std::vector<Rational>> d;
        if (numericSquare(d)) {
            Exptree* inv = invertNumeric(d);
            if (!inv) return nullptr;  // singular: keep invert(M) symbolic
            freeTree(args[0]);
            return inv;
        }
        return nullptr;
    }
    if (f == op::ADJOINT && args.size() == 1) {
        std::vector<std::vector<Rational>> d;
        if (numericSquare(d)) {
            freeTree(args[0]);
            Exptree* adj = adjointNumeric(d);
            if (!adj) return mkFunc(op::ADJOINT, {buildNumMatrix(d)});
            return adj;
        }
        return nullptr;
    }
    if (f == op::RANK && args.size() == 1) {
        std::vector<std::vector<Rational>> d;
        if (isMatrixNode(args[0]) && matCols(args[0]) > 0 && denseMatrix(args[0], d)) {
            freeTree(args[0]);
            return mkNum((int64_t)rankNumeric(std::move(d)));
        }
        return nullptr;
    }

    // ---- dot / cross / norm / angle
    if (f == op::DOT && args.size() == 2) {
        // scalar·scalar folds through the normal product path instead
        Exptree* r = dotEval(args[0], args[1]);
        return r;  // nullptr keeps dot symbolic with args intact
    }
    if (f == op::CROSS && args.size() == 2) {
        std::vector<Rational> a, b;
        if (denseVector(args[0], a) && denseVector(args[1], b)) {
            if (a.size() == 2 && b.size() == 2) {
                Rational z = a[0] * b[1] - a[1] * b[0];
                freeTree(args[0]);
                freeTree(args[1]);
                return mkNum(z);
            }
            if (a.size() == 3 && b.size() == 3) {
                std::vector<Rational> c = {a[1] * b[2] - a[2] * b[1],
                                           a[2] * b[0] - a[0] * b[2],
                                           a[0] * b[1] - a[1] * b[0]};
                freeTree(args[0]);
                freeTree(args[1]);
                return buildNumVector(c);
            }
        }
        return nullptr;
    }
    if (f == op::NORM && args.size() == 1 && isVectorNode(args[0])) {
        // norm(v) = sqrt(sum e_i^2); perfect squares fold through simplify
        Exptree* sum = nullptr;
        for (const Exptree* e : args[0]->child) {
            Exptree* sq = mkFunc(op::MUL, {clone(e), clone(e)});
            sum = sum ? mkFunc(op::ADD, {sum, sq}) : sq;
        }
        freeTree(args[0]);
        if (!sum) return mkNum(0);
        return simplify(mkFunc(op::SQRT, {sum}));
    }
    if (f == op::ANGLE && args.size() == 2 && isVectorNode(args[0]) && isVectorNode(args[1]) &&
        args[0]->child.size() == args[1]->child.size()) {
        // angle(a,b) = acos(dot/(|a|*|b|))
        // the argument nodes are owned by the caller: clone them before
        // handing them to a function that consumes its arguments
        Exptree* d = dotEval(clone(args[0]), clone(args[1]));
        if (!d) return nullptr;
        Exptree* na = simplify(mkFunc(op::NORM, {clone(args[0])}));
        Exptree* nb = simplify(mkFunc(op::NORM, {clone(args[1])}));
        Exptree* den = simplify(mkFunc(op::MUL, {na, nb}));
        return simplify(mkFunc(op::ACOS, {mkFunc(op::DIV, {d, den})}));
    }

    // ---- eigenvals: 2x2 via trace/det, 3x3 via char poly + rational root
    if (f == op::EIGENVALS && args.size() == 1) {
        std::vector<std::vector<Rational>> d;
        if (numericSquare(d) && d.size() == 2) {
            freeTree(args[0]);
            Rational tr = d[0][0] + d[1][1];
            Rational det = d[0][0] * d[1][1] - d[0][1] * d[1][0];
            Rational disc = tr * tr - Rational(4) * det;
            std::vector<Exptree*> roots = quadraticRootsExpr(-tr, det);
            return mkFuncVec(op::LIST, std::move(roots));
        }
        if (numericSquare(d) && d.size() == 3) {
            freeTree(args[0]);
            std::vector<Rational> c = charPolyCoeffs(d);
            Rational B = gershgorinBound(d);
            int64_t bound = B.isInt() ? B.num.toInt64() : B.num.toInt64() + 1;
            Rational r;
            bool found = false;
            for (int64_t lam = -bound; lam <= bound && !found; ++lam) {
                if (evalPoly(c, Rational(lam)).isZero()) {
                    r = Rational(lam);
                    found = true;
                }
            }
            if (!found) return mkFunc(op::EIGENVALS, {buildNumMatrix(d)});
            // deflate: (lam - r)(lam^2 + p lam + q)
            Rational p = c[1] + r;
            Rational q = c[2] + p * r;
            std::vector<Exptree*> roots = quadraticRootsExpr(p, q);
            std::vector<Exptree*> all = {mkNum(r), roots[0], roots[1]};
            return mkFuncVec(op::LIST, std::move(all));
        }
        return nullptr;
    }

    // ---- eigenvecs: basis vectors for exact rational eigenvalues
    if (f == op::EIGENVECS && args.size() == 1) {
        std::vector<std::vector<Rational>> d;
        if (numericSquare(d)) {
            std::vector<Rational> lams = rationalEigenvalues(d);
            if (lams.empty()) return nullptr;
            freeTree(args[0]);
            // distinct eigenvalues in discovery order
            std::vector<Rational> uniq;
            for (const Rational& l : lams) {
                bool seen = false;
                for (const Rational& u : uniq)
                    if (u == l) { seen = true; break; }
                if (!seen) uniq.push_back(l);
            }
            std::vector<Exptree*> vecs;
            for (const Rational& lam : uniq) {
                // A - lam*I
                size_t n = d.size();
                std::vector<std::vector<Rational>> shifted = d;
                for (size_t i = 0; i < n; ++i) shifted[i][i] = shifted[i][i] - lam;
                for (auto& v : nullspaceBasis(std::move(shifted)))
                    vecs.push_back(buildNumVector(v));
            }
            if (vecs.empty()) return nullptr;
            return mkFuncVec(op::LIST, std::move(vecs));
        }
        return nullptr;
    }

    return nullptr;
}

// ---------------------------------------------------------------- sum hook

Exptree* simplifySumMatrixHook(std::vector<Exptree*>& args) {
    // classify terms
    std::vector<size_t> midx, vidx;
    for (size_t i = 0; i < args.size(); ++i) {
        if (isMatrixNode(args[i])) midx.push_back(i);
        else if (isVectorNode(args[i])) vidx.push_back(i);
    }
    if (midx.empty() && vidx.empty()) return nullptr;

    if (!midx.empty()) {
        size_t rows = matRows(args[midx[0]]);
        size_t cols = matCols(args[midx[0]]);
        if (rows == 0 || cols == 0) return nullptr;
        // pre-validate: every matrix same shape, every vector same length
        for (size_t kk = 1; kk < midx.size(); ++kk)
            if (matRows(args[midx[kk]]) != rows || matCols(args[midx[kk]]) != cols)
                return nullptr;
        for (size_t kk : vidx)
            if (args[kk]->child.size() != cols) return nullptr;
        // consume: fold matrices, broadcast vectors over rows, add constants
        Exptree* m = args[midx[0]];
        args[midx[0]] = nullptr;
        for (size_t kk = 1; kk < midx.size(); ++kk) {
            m = addMatrices(m, args[midx[kk]]);
            args[midx[kk]] = nullptr;
        }
        for (size_t kk : vidx) {
            Exptree* v = args[kk];
            args[kk] = nullptr;
            // vector -> matrix: each row gets the vector added
            std::vector<std::vector<Exptree*>> out;
            for (Exptree* row : m->child) {
                std::vector<Exptree*> elems;
                for (size_t j = 0; j < cols; ++j)
                    elems.push_back(simplify(mkFunc(op::ADD,
                        {cloneTree(row->child[j]), cloneTree(v->child[j])})));
                out.push_back(std::move(elems));
            }
            freeTree(m);
            freeTree(v);
            m = buildSymMatrix(out);
        }
        // real -> matrix broadcast: numeric constants
        Rational c(0);
        for (size_t i = 0; i < args.size(); ++i) {
            if (args[i] && isNum(args[i])) {
                c += args[i]->num;
                g_pool().free(args[i]);
                args[i] = nullptr;
            }
        }
        if (!c.isZero()) {
            std::vector<std::vector<Exptree*>> out;
            for (Exptree* row : m->child) {
                std::vector<Exptree*> elems;
                for (Exptree* e : row->child)
                    elems.push_back(simplify(mkFunc(op::ADD, {cloneTree(e), mkNum(c)})));
                out.push_back(std::move(elems));
            }
            freeTree(m);
            m = buildSymMatrix(out);
        }
        args[midx[0]] = m;
    } else {
        // vectors only: fold vectors of equal length, broadcast constants
        size_t n = args[vidx[0]]->child.size();
        for (size_t kk = 1; kk < vidx.size(); ++kk)
            if (args[vidx[kk]]->child.size() != n) return nullptr;
        Exptree* v = args[vidx[0]];
        args[vidx[0]] = nullptr;
        for (size_t kk = 1; kk < vidx.size(); ++kk) {
            Exptree* w = args[vidx[kk]];
            args[vidx[kk]] = nullptr;
            std::vector<Exptree*> elems;
            for (size_t j = 0; j < n; ++j)
                elems.push_back(simplify(mkFunc(op::ADD,
                    {cloneTree(v->child[j]), cloneTree(w->child[j])})));
            freeTree(v);
            freeTree(w);
            v = mkFuncVec(op::LIST, std::move(elems));
        }
        Rational c(0);
        for (size_t i = 0; i < args.size(); ++i) {
            if (args[i] && isNum(args[i])) {
                c += args[i]->num;
                g_pool().free(args[i]);
                args[i] = nullptr;
            }
        }
        if (!c.isZero()) {
            std::vector<Exptree*> elems;
            for (Exptree* e : v->child)
                elems.push_back(simplify(mkFunc(op::ADD, {cloneTree(e), mkNum(c)})));
            freeTree(v);
            v = mkFuncVec(op::LIST, std::move(elems));
        }
        args[vidx[0]] = v;
    }
    // compact
    std::vector<Exptree*> kept;
    for (Exptree* a : args)
        if (a) kept.push_back(a);
    args.swap(kept);
    return nullptr;  // fall through to like-term collection
}

// ---------------------------------------------------------------- product hook

Exptree* simplifyProductMatrixHook(std::vector<Exptree*>& args) {
    // first matrix/vector factor
    size_t first = args.size();
    for (size_t i = 0; i < args.size(); ++i) {
        if (isMatrixNode(args[i]) || isVectorNode(args[i])) { first = i; break; }
    }
    if (first == args.size()) return nullptr;

    // fold the chain of matrix/vector factors via dot
    Exptree* acc = args[first];
    std::vector<size_t> consumed = {first};
    bool mismatch = false;
    for (size_t i = first + 1; i < args.size(); ++i) {
        if (!isMatrixNode(args[i]) && !isVectorNode(args[i])) continue;
        Exptree* r = dotEval(acc, args[i]);
        if (!r) {
            mismatch = true;
            break;
        }
        acc = r;
        consumed.push_back(i);
    }
    if (mismatch || consumed.size() < 1) return nullptr;  // keep product symbolic

    // remove consumed chain factors
    args[first] = nullptr;
    for (size_t k = 1; k < consumed.size(); ++k) args[consumed[k]] = nullptr;

    // fold numeric scalars into the matrix/vector elementwise
    Rational coeff(1);
    std::vector<Exptree*> plain;
    for (Exptree* a : args) {
        if (!a) continue;
        if (isNum(a)) {
            coeff *= a->num;
            g_pool().free(a);
        } else {
            plain.push_back(a);
        }
    }
    if (!coeff.isOne()) acc = scaleMatrix(acc, coeff);

    if (plain.empty()) {
        args.clear();
        return acc;
    }
    // scalar factors remain (e.g. 2 * x * M): build a plain MUL node
    Exptree* r = plain[0];
    for (size_t i = 1; i < plain.size(); ++i) r = mkFunc(op::MUL, {r, plain[i]});
    args.clear();
    return mkFunc(op::MUL, {r, acc});
}

} // namespace CAS
