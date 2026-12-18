/** @file /include/cas/eval.hpp
 *  @brief Variable substitution and Taylor series expansion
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
#ifndef _CAS_EVAL_HPP_
#define _CAS_EVAL_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/// deep clone of e with every Var(x) replaced by a clone of repl
Exptree* substVar(const Exptree* e, const std::string& x, const Exptree* repl);

/**
 *  @brief Hook for taylor(expr, x, a, n) calls.
 *  @details Builds the Maclaurin/Taylor polynomial sum_k f^(k)(a)/k! (x-a)^k
 *           by repeated symbolic differentiation followed by exact evaluation
 *           at a. Requires every derivative to evaluate to a rational at a
 *           (e.g. a = 0 for sin/cos/exp); otherwise stays symbolic.
 *  @return expanded polynomial when possible (args consumed), nullptr to keep
 *          the taylor(...) call symbolic.
 */
Exptree* simplifyTaylorHook(const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_EVAL_HPP_
