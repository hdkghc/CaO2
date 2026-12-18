/** @file /include/cas/simplify.hpp
 *  @brief Expression simplification driver for the CAS module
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
#ifndef _CAS_SIMPLIFY_HPP_
#define _CAS_SIMPLIFY_HPP_

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @brief Simplify an expression tree.
 *  @details Consumes the input tree (frees it) and returns a new simplified
 *           tree. Performs: constant folding, like-term collection in sums,
 *           exponent merging in products, identity elimination (0,1 exponents),
 *           numeric division folding, special function values and square
 *           factor extraction from radicals (sqrt(999) -> 3*sqrt(111)).
 */
Exptree* simplify(Exptree* e);

/**
 *  @brief Keep diff(f, x) nodes symbolic while simplifying.
 *  @details The ODE solver represents the unknown derivative as a diff node.
 *           Within its scope, simplify() leaves those nodes untouched instead
 *           of differentiating them. RAII: restoring happens on destruction.
 */
class PreserveDiffGuard {
public:
    PreserveDiffGuard();
    ~PreserveDiffGuard();
    PreserveDiffGuard(const PreserveDiffGuard&) = delete;
    PreserveDiffGuard& operator=(const PreserveDiffGuard&) = delete;
    static bool active();
private:
    bool prev_;
};

} // namespace CAS

#endif // _CAS_SIMPLIFY_HPP_
