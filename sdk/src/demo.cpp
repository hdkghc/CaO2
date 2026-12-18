/** @file src/demo.cpp
 *  @brief SDK end-to-end demo: expression -> ASM -> VM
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

#include <cstdio>
#include "cao2/sdk/sdk.hpp"
#include "cao2/vm/vm.hpp"

int main() {
    std::string asm_text = cao2::sdk::compileExpression("1+2*3");
    std::printf("--- ASM ---\n%s", asm_text.c_str());
    auto r = cao2::vm::run(asm_text);
    if (!r.ok) { std::printf("VM error: %s\n", r.error.c_str()); return 1; }
    std::printf("--- result ---\n%.6g\n", r.value);   // expect 7
    return (r.value == 7.0) ? 0 : 2;
}
