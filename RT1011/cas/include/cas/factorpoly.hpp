/** @file /include/cas/factorpoly.hpp
 *  @brief Univariate polynomial algebra: square-free decomposition, exact
 *         factorization over Q (Berlekamp + Zassenhaus), resultant and
 *         partial fractions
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
#ifndef _CAS_FACTORPOLY_HPP_
#define _CAS_FACTORPOLY_HPP_

#include <utility>
#include <vector>

#include "cas/exptree.hpp"
#include "cas/poly.hpp"

namespace CAS {

struct PolyFactor {
    Poly f;        ///< primitive integer factor with positive leading coefficient
    int64_t mult;  ///< multiplicity
};

/// monic normalisation (divide by leading coefficient); zero stays zero
Poly pMonic(const Poly& p);

/// square-free part p / gcd(p, p')
Poly pSquareFreePart(const Poly& p);

/// square-free decomposition into monic factors with multiplicity
std::vector<PolyFactor> pSquareFreeFactors(const Poly& p);

/// complete factorization over Q; factors are primitive integer polynomials
/// with positive leading coefficient (sorted deterministically)
std::vector<PolyFactor> pFactor(const Poly& p);

/// resultant of two polynomials (zero if either is zero)
Rational pResultant(const Poly& a, const Poly& b);

struct PartialFrac {
    Poly quotient;
    /// proper fraction terms (numerator, denominator), denominator irreducible power
    std::vector<std::pair<Poly, Poly>> terms;
};

/// partial fraction decomposition over Q; false if denominator is zero
bool partialFractionDecompose(const Poly& num, const Poly& den, PartialFrac& out);

/**
 *  @brief Hook for polynomial algebra calls in the calculator language.
 *  @details factorpoly(f, x), sqfr(f, x), resultant(f, g, x),
 *           divide(f, g, x), and gcd of polynomials.
 *  @return result when handled (args consumed), nullptr otherwise.
 */
Exptree* simplifyFactorHook(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_FACTORPOLY_HPP_
