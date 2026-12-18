/** @file include/cao2/sdk/sdk.hpp
 *  @brief SDK: compile high-level programs to CaO2 ASM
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

#ifndef CAO2_SDK_HPP_
#define CAO2_SDK_HPP_

#include <string>

namespace cao2 {
namespace sdk {

/// compile an arithmetic expression (integers, + - * / ^, parentheses) to ASM text
std::string compileExpression(const std::string& expr);

/// compile a .sdk source file to ASM text (skeleton: expression-per-line)
std::string compileFile(const std::string& source);

const char* version();

} // namespace sdk
} // namespace cao2
#endif
