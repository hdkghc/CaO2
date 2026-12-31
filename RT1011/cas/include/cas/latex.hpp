/** @file /include/cas/latex.hpp
 *  @brief LaTeX rendering of expression trees (Maxima tex())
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
#ifndef _CAS_LATEX_HPP_
#define _CAS_LATEX_HPP_

#include <string>

#include "cas/exptree.hpp"

namespace CAS {

/// render expression tree as LaTeX math
std::string printLatex(const Exptree* e);

/// hook for tex(expr) -> a string node holding the LaTeX source
Exptree* simplifyLatexHook(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_LATEX_HPP_
