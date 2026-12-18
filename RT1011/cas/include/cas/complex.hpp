/** @file /include/cas/complex.hpp
 *  @brief Complex number arithmetic and mixed-type coercion ladder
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
#ifndef _CAS_COMPLEX_HPP_
#define _CAS_COMPLEX_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/// true when node is complex(re, im)
bool isComplexNode(const Exptree* e);

/**
 *  @brief Hook for complex-valued functions.
 *  @details complex(re, 0) collapses to re; conj / realpart / imagpart fold;
 *           abs of a complex folds to sqrt(re^2 + im^2). complex(0,1) -> i.
 *  @return folded tree (args consumed) or nullptr (args untouched).
 */
Exptree* simplifyComplexFunc(const std::string& f, const std::vector<Exptree*>& args);

/**
 *  @brief Sum hook: when a complex term is present every term is coerced
 *         real -> complex and the sum folds into a single complex value.
 *  @return folded tree (args consumed) or nullptr (fall through).
 */
Exptree* simplifySumComplexHook(std::vector<Exptree*>& args);

/**
 *  @brief Product hook for the coercion ladder: real -> complex -> vector.
 *  @details numeric * complex folds; complex * vector applies elementwise.
 *           vector -> matrix coercion lives in the matrix module (dot).
 *  @return folded tree (args consumed) or nullptr (fall through).
 */
Exptree* simplifyProductComplexHook(std::vector<Exptree*>& args);

/// division hook: folds complex/complex, complex/real, real/complex (numeric)
Exptree* simplifyDivComplexHook(Exptree* a, Exptree* b);

/// power hook: i^n cycle and complex(a,b)^n for numeric integers n >= 0
Exptree* simplifyPowComplexHook(Exptree* base, Exptree* exp);

} // namespace CAS

#endif // _CAS_COMPLEX_HPP_
