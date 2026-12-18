/** @file /include/cas/solver.hpp
 *  @brief Equation solving for the CAS module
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
#ifndef _CAS_SOLVER_HPP_
#define _CAS_SOLVER_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @brief Solve expr == 0 for variable x.
 *  @details Consumes the input tree. Strategy ladder:
 *             1. linear equation          -> exact rational root
 *             2. quadratic equation       -> rational or radical roots
 *             3. polynomial with rational roots -> factor and recurse
 *           Returns the list of root expressions (each owned by the caller);
 *           empty list means no closed-form strategy applied.
 */
std::vector<Exptree*> solveZero(Exptree* e, const std::string& x);

/// convenience wrapper for equation trees: solve lhs = rhs
std::vector<Exptree*> solveEquation(Exptree* eq, const std::string& x);

} // namespace CAS

#endif // _CAS_SOLVER_HPP_
