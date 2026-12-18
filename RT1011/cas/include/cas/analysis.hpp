/** @file /include/cas/analysis.hpp
 *  @brief Numerical and symbolic analysis: Sturm chains, root isolation,
 *         Newton iteration and vector calculus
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
#ifndef _CAS_ANALYSIS_HPP_
#define _CAS_ANALYSIS_HPP_

#include <vector>

#include "cas/poly.hpp"

namespace CAS {

/**
 * @brief Sturm chain of a squarefree poly: p, p', -rem(p,p'), ...
 */
std::vector<Poly> sturmChain(const Poly& p);

/**
 * @brief Number of distinct real roots of p in the half-open interval (lo, hi].
 *        Both ends are Rational; multiplicities are collapsed to 1.
 */
int sturmCount(const std::vector<Poly>& chain, const Rational& lo, const Rational& hi);

/**
 * @brief Isolate all distinct real roots of p into rational intervals.
 *        Each interval [a,b] contains exactly one root; b-a <= 1/2^digits.
 */
std::vector<std::pair<Rational, Rational>> isolateRealRoots(const Poly& p, int digits = 20);

/**
 * @brief Hook for analysis calls in the calculator language:
 *        sturm(p, x) and realroots(p, x[, digits]).
 */
Exptree* simplifyAnalysisHook(const std::string& f,
                              const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_ANALYSIS_HPP_
