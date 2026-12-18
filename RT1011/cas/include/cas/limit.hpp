/** @file /include/cas/limit.hpp
 *  @brief Limit evaluation for the CAS module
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
#ifndef _CAS_LIMIT_HPP_
#define _CAS_LIMIT_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/// direction of approach for a one-sided limit
enum class LimitDir { TwoSided, Right, Left };

/**
 *  @brief Compute lim(f, x -> a).
 *  @param f     expression (consumed on success, kept on failure)
 *  @param var   the variable that approaches the limit
 *  @param a     the limit point; may be an infinity (Rational with inf)
 *  @param dir   one-sided or two-sided
 *  @return the limit value when it can be determined exactly (args consumed),
 *          nullptr when the limit stays unevaluated (f left untouched).
 */
Exptree* computeLimit(Exptree* f, const std::string& var, const Rational& a,
                       LimitDir dir);

/**
 *  @brief Hook for lim(f, x, a[, dir]) calls.
 *  @details Accepts the point as a number, an infinity, or the symbol
 *           'inf'/'-inf', and the optional direction as "+"/"-"/"plus"/"minus".
 *           The integrand is taken *unsimplified* so that a limit such as
 *           lim(x/x, x, inf) still sees its dependence on x.
 *  @return limit value when determined (args consumed), nullptr to keep the
 *          lim(...) call symbolic.
 */
Exptree* simplifyLimitHook(const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_LIMIT_HPP_
