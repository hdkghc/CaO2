/** @file include/cao2/vm/vm.hpp
 *  @brief Stack VM that translates and executes CaO2 ASM bytecode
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

#ifndef CAO2_VM_HPP_
#define CAO2_VM_HPP_

#include <cstdint>
#include <string>
#include <vector>

namespace cao2 {
namespace vm {

enum Op : uint8_t {
    OP_NOP = 0x00, OP_PUSH_IMM = 0x01, OP_LOAD = 0x02, OP_STORE = 0x03,
    OP_ADD = 0x04, OP_SUB = 0x05, OP_MUL = 0x06, OP_DIV = 0x07, OP_POW = 0x08,
    OP_NEG = 0x09, OP_CALL = 0x0A, OP_JMP = 0x0B, OP_JZ = 0x0C, OP_HALT = 0x0D
};

/// assemble textual ASM into bytecode; returns false and fills err on failure
bool assemble(const std::string& source, std::vector<uint8_t>& out, std::string& err);

/// result of a VM run
struct RunResult {
    bool ok = false;
    double value = 0;
    std::string error;
};

/// translate and execute bytecode; stack depth and slots are fixed-capacity
RunResult execute(const std::vector<uint8_t>& code);

/// convenience: assemble + execute from ASM text
RunResult run(const std::string& asm_text);

const char* version();

} // namespace vm
} // namespace cao2
#endif
