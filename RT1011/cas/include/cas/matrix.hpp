/** @file /include/cas/matrix.hpp
 *  @brief Vector and matrix evaluation for the CAS module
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
#ifndef _CAS_MATRIX_HPP_
#define _CAS_MATRIX_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/// true when node is matrix([row],...) with every row a list node
bool isMatrixNode(const Exptree* e);
/// true when node is a list ([a, b, ...]) — a vector in Maxima style
bool isVectorNode(const Exptree* e);
size_t matRows(const Exptree* m);
size_t matCols(const Exptree* m);  ///< 0 unless rectangular

/**
 *  @brief Hook called from simplifyFunc for matrix/vector-valued functions.
 *  @param f  function name (det, invert, transpose, ident, ...)
 *  @param args  owned, already-simplified arguments
 *  @return result tree when handled (args consumed), nullptr when the
 *          function should stay symbolic (args left untouched).
 */
Exptree* simplifyMatrixFunc(const std::string& f, const std::vector<Exptree*>& args);

/**
 *  @brief Hook called at the start of simplifySum.
 *  @details When two or more matrix terms of equal shape are present they are
 *           added elementwise in place; the remaining args stay valid for the
 *           normal like-term path. Always returns nullptr (fall through) or a
 *           finished tree (args fully consumed).
 */
Exptree* simplifySumMatrixHook(std::vector<Exptree*>& args);

/**
 *  @brief Hook called at the start of simplifyProduct.
 *  @details Chains of matrix/vector factors fold into a single dot product
 *           in place; scalar coefficients fold elementwise. Dims mismatch
 *           leaves args untouched (symbolic product).
 */
Exptree* simplifyProductMatrixHook(std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_MATRIX_HPP_
