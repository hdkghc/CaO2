/** @file /include/cas/transforms.hpp
 *  @brief Laplace transforms, symbolic sums/products, Bernoulli numbers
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
#ifndef _CAS_TRANSFORMS_HPP_
#define _CAS_TRANSFORMS_HPP_

#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/// n-th Bernoulli number (B_1 = -1/2 convention)
Rational bernoulliNumber(int64_t n);

/**
 *  @brief Hook for laplace / ilt / sum / product / bernoulli.
 *  @return result when handled (args consumed), nullptr otherwise.
 */
Exptree* simplifyTransformsHook(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_TRANSFORMS_HPP_
