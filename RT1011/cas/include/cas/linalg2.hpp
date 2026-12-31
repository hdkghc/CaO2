/** @file /include/cas/linalg2.hpp
 *  @brief Extended linear algebra: trace, charpoly, spaces, linsolve, matpow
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
#ifndef _CAS_LINALG2_HPP_
#define _CAS_LINALG2_HPP_

#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

// dense rational matrix helpers shared by the hook
bool compoundMatrix(const Exptree* m, std::vector<std::vector<Rational>>& out);
Exptree* buildNumericMatrix(const std::vector<std::vector<Rational>>& a);
Exptree* buildNumericVector(const std::vector<Rational>& a);

/**
 *  @brief Hook for trace / charpoly / nullspace / columnspace / rowspace /
 *         linsolve / matpow.
 *  @return result when handled (args consumed), nullptr otherwise.
 */
Exptree* simplifyLinalgHook(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_LINALG2_HPP_
