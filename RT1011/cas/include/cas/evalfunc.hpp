/** @file /include/cas/evalfunc.hpp
 *  @brief Syntax level entry points for the calculator functions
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
#ifndef _CAS_EVALFUNC_HPP_
#define _CAS_EVALFUNC_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @brief Hook for the calculator functions in text syntax.
 *  @details Handles diff(f, x[, n]), integrate(f, x[, a, b]), solve(eq, x),
 *           dsolve(eq, x, y) and expand(f). The hardware builds its AST
 *           directly, so this path mainly serves the text front end and the
 *           command line.
 *  @return result tree when handled (args consumed), nullptr to keep the
 *          call symbolic.
 */
Exptree* simplifyEvalFuncHook(const std::string& f, const std::vector<Exptree*>& args);

/**
 *  @brief Top level evaluation of diff/integrate/expand.
 *  @details These run only when the call is the whole expression: a nested
 *           diff(y,x) is a symbol for the ODE solver, not a differentiation
 *           request.
 */
Exptree* simplifyTopLevelHook(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_EVALFUNC_HPP_
