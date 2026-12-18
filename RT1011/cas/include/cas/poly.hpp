/** @file /include/cas/poly.hpp
 *  @brief Univariate polynomial utilities (dense rational coefficients)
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
#ifndef _CAS_POLY_HPP_
#define _CAS_POLY_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @struct Poly
 *  @brief Dense univariate polynomial: a[i] is the coefficient of x^i.
 */
struct Poly {
    std::vector<Rational> a;

    size_t deg() const { return a.empty() ? 0 : a.size() - 1; }  // deg(0) = 0
    bool isZero() const { return a.empty(); }
    void trim() { while (!a.empty() && a.back().isZero()) a.pop_back(); }
};

/// convert an expression to a polynomial in variable x; false if not polynomial
bool toPoly(const Exptree* e, const std::string& x, Poly& out);
/// build an expression tree from a polynomial
Exptree* fromPoly(const Poly& p, const std::string& x);

Poly pAdd(const Poly& a, const Poly& b);
Poly pSub(const Poly& a, const Poly& b);
Poly pMul(const Poly& a, const Poly& b);
/// q = a / b, r = a % b (b nonzero); returns false on division by zero poly
bool pDivMod(const Poly& a, const Poly& b, Poly& q, Poly& r);
/// monic-normalized GCD via Euclid over Q
Poly pGcd(const Poly& a, const Poly& b);
Poly pDeriv(const Poly& a);
/// primitive part scaled to integer coefficients; returns false if zero
bool toPrimitive(const Poly& p, std::vector<BigInt>& out, BigInt& factor);

/// solve dense linear system A x = b over Q; empty result if singular
std::vector<Rational> solveLinearSystem(std::vector<std::vector<Rational>> A, std::vector<Rational> b);

} // namespace CAS

#endif // _CAS_POLY_HPP_
