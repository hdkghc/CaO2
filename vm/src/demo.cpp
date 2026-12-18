/** @file src/demo.cpp
 *  @brief VM demo: assemble and run a small ASM program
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
#include "cao2/vm/vm.hpp"
int main() {
    // 3 + 4 = 7, then HALT
    const char* program =
        "PUSH_IMM 3\n"
        "PUSH_IMM 4\n"
        "ADD\n"
        "HALT\n";
    auto r = cao2::vm::run(program);
    if (!r.ok) { std::printf("VM error: %s\n", r.error.c_str()); return 1; }
    std::printf("VM result: %.6g\n", r.value);
    return (r.value == 7.0) ? 0 : 2;
}
