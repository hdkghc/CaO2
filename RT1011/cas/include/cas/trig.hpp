/** @file /include/cas/trig.hpp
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
#ifndef _CAS_TRIG_HPP_
#define _CAS_TRIG_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @brief Hook for sin/cos/tan argument folding.
 *  @details Handles: odd/even symmetry (sin(-x) = -sin(x), cos(-x) = cos(x)),
 *           and exact values at rational multiples of pi in twelfths
 *           (sin(pi/6) = 1/2, cos(pi/4) = sqrt(2)/2, tan(pi/3) = sqrt(3), ...).
 *  @return simplified tree when folded (args consumed), nullptr otherwise
 *          (args untouched, function stays symbolic).
 */
Exptree* simplifyTrigFunc(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_TRIG_HPP_
