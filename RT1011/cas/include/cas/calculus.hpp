/** @file /include/cas/calculus.hpp
 *  @brief Differentiation and symbolic integration for the CAS module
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
#ifndef _CAS_CALCULUS_HPP_
#define _CAS_CALCULUS_HPP_

#include "cas/exptree.hpp"

namespace CAS {

/// symbolic derivative with respect to variable x; consumes the input tree
Exptree* differentiate(Exptree* e, const std::string& x);

/**
 *  @brief Symbolic integration with respect to variable x.
 *  @details Consumes the input tree. Strategy ladder:
 *             1. polynomial term-wise integration
 *             2. rational function: partial fraction decomposition
 *             3. table lookups with linear substitution (a*x+b inner)
 *             4. u-substitution for f(g(x))*g'(x) patterns
 *             5. integration by parts (x^n * ln/exp/trig)
 *           Returns nullptr if no strategy applies (caller keeps input).
 */
Exptree* integrate(Exptree* e, const std::string& x);

} // namespace CAS

#endif // _CAS_CALCULUS_HPP_
