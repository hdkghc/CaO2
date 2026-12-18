/** @file /include/cas/printer.hpp
 *  @brief Expression tree to infix string printer for the CAS module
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
#ifndef _CAS_PRINTER_HPP_
#define _CAS_PRINTER_HPP_

#include <string>

#include "cas/exptree.hpp"

namespace CAS {

/// print expression as infix text with minimal parentheses
std::string printTree(const Exptree* n);

} // namespace CAS

#endif // _CAS_PRINTER_HPP_
