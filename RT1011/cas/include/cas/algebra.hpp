/** @file /include/cas/algebra.hpp
 *  @brief Algebraic helpers: rational functions, partfrac, trig simplification,
 *         elementary numeric functions and descriptive statistics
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
#ifndef _CAS_ALGEBRA_HPP_
#define _CAS_ALGEBRA_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"
#include "cas/poly.hpp"

namespace CAS {

/// rational function num(x)/den(x) unnormalised (den may share factors)
struct RatFun {
    Poly num;
    Poly den;
};

/// convert an expression to a rational function in x; false on failure
bool toRatFun(const Exptree* e, const std::string& x, RatFun& out);

/// cancel gcd and build the expression tree num/den (not simplified)
Exptree* ratFunToTree(RatFun rf, const std::string& x);

/// find the single free variable of e (excluding pi/e/i); "" if none/multiple
std::string findSingleVar(const Exptree* e);

/**
 *  @brief Hook for algebra / elementary / statistics functions.
 *  @details Handles numerator, denominator, ratsimp, partfrac, trigsimp,
 *           trigexpand, trigreduce, floor, ceiling, round, mod, rem,
 *           quotient, sign, factorial, harmonic, sinh/cosh/tanh identities,
 *           mean, median, variance, stddev.
 *  @return result when handled (args consumed), nullptr otherwise.
 */
Exptree* simplifyAlgebraHook(const std::string& f, const std::vector<Exptree*>& args);

/// elementary hyperbolic simplification shared with the main simplifier
Exptree* simplifyHyperbolicFunc(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_ALGEBRA_HPP_
