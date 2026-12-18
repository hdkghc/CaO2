/** @file src/vm.cpp
 *  @brief Stack VM implementation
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

#include "cao2/vm/vm.hpp"

#include <cmath>
#include <cstring>
#include <sstream>

namespace cao2 {
namespace vm {

namespace {
constexpr size_t kStack = 64;
constexpr size_t kSlots = 32;

double readDouble(const std::vector<uint8_t>& c, size_t at) {
    double v = 0;
    std::memcpy(&v, c.data() + at, sizeof(double));
    return v;
}
void writeDouble(std::vector<uint8_t>& c, double v) {
    unsigned char b[sizeof(double)];
    std::memcpy(b, &v, sizeof(double));
    for (unsigned char x : b) c.push_back(x);
}
uint16_t readU16(const std::vector<uint8_t>& c, size_t at) {
    return (uint16_t)(c[at] | (uint16_t(c[at + 1]) << 8));
}
}

const char* version() { return "cao2-vm-0.1"; }

bool assemble(const std::string& source, std::vector<uint8_t>& out, std::string& err) {
    out.clear();
    std::istringstream in(source);
    std::string line;
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        auto semi = line.find(';');
        if (semi != std::string::npos) line.erase(semi);
        std::istringstream ls(line);
        std::string op;
        if (!(ls >> op)) continue;
        // labels "name:" are accepted but unresolved jumps are not supported yet
        if (!op.empty() && op.back() == ':') continue;

        if (op == "PUSH_IMM") {
            double v;
            if (!(ls >> v)) { err = "line " + std::to_string(lineno) + ": bad PUSH_IMM"; return false; }
            out.push_back(OP_PUSH_IMM);
            writeDouble(out, v);
        } else if (op == "LOAD" || op == "STORE") {
            int slot;
            if (!(ls >> slot)) { err = "line " + std::to_string(lineno) + ": bad slot"; return false; }
            out.push_back(op == "LOAD" ? OP_LOAD : OP_STORE);
            out.push_back((uint8_t)slot);
        } else if (op == "CALL") {
            int id;
            if (!(ls >> id)) { err = "line " + std::to_string(lineno) + ": bad CALL"; return false; }
            out.push_back(OP_CALL); out.push_back((uint8_t)id);
        } else if (op == "JMP" || op == "JZ") {
            int addr;
            if (!(ls >> addr)) { err = "line " + std::to_string(lineno) + ": bad jump"; return false; }
            out.push_back(op == "JMP" ? OP_JMP : OP_JZ);
            out.push_back((uint8_t)(addr & 0xff));
            out.push_back((uint8_t)((addr >> 8) & 0xff));
        } else if (op == "NOP") out.push_back(OP_NOP);
        else if (op == "ADD") out.push_back(OP_ADD);
        else if (op == "SUB") out.push_back(OP_SUB);
        else if (op == "MUL") out.push_back(OP_MUL);
        else if (op == "DIV") out.push_back(OP_DIV);
        else if (op == "POW") out.push_back(OP_POW);
        else if (op == "NEG") out.push_back(OP_NEG);
        else if (op == "HALT") out.push_back(OP_HALT);
        else { err = "line " + std::to_string(lineno) + ": unknown op " + op; return false; }
    }
    return true;
}

RunResult execute(const std::vector<uint8_t>& code) {
    RunResult r;
    double stack[kStack]; size_t sp = 0;
    double slots[kSlots] = {};
    size_t pc = 0;
    auto push = [&](double v) -> bool {
        if (sp >= kStack) { r.error = "stack overflow"; return false; }
        stack[sp++] = v; return true;
    };
    auto pop = [&](double& v) -> bool {
        if (sp == 0) { r.error = "stack underflow"; return false; }
        v = stack[--sp]; return true;
    };
    while (pc < code.size()) {
        uint8_t op = code[pc++];
        double a, b;
        switch (op) {
            case OP_NOP: break;
            case OP_PUSH_IMM:
                if (pc + sizeof(double) > code.size()) { r.error = "truncated PUSH_IMM"; return r; }
                push(readDouble(code, pc)); pc += sizeof(double); break;
            case OP_LOAD: {
                if (pc >= code.size()) { r.error = "truncated LOAD"; return r; }
                uint8_t s = code[pc++];
                if (s >= kSlots) { r.error = "bad slot"; return r; }
                push(slots[s]); break;
            }
            case OP_STORE: {
                if (pc >= code.size()) { r.error = "truncated STORE"; return r; }
                uint8_t s = code[pc++];
                if (!pop(a)) return r;
                if (s >= kSlots) { r.error = "bad slot"; return r; }
                slots[s] = a; break;
            }
            case OP_ADD: case OP_SUB: case OP_MUL: case OP_DIV: case OP_POW: {
                if (!pop(b) || !pop(a)) return r;
                double v = (op == OP_ADD) ? a + b : (op == OP_SUB) ? a - b :
                           (op == OP_MUL) ? a * b : (op == OP_DIV) ? a / b : std::pow(a, b);
                push(v); break;
            }
            case OP_NEG:
                if (!pop(a)) return r;
                push(-a); break;
            case OP_CALL: {
                if (pc >= code.size()) { r.error = "truncated CALL"; return r; }
                uint8_t id = code[pc++];
                if (!pop(a)) return r;
                double v = 0;
                switch (id) {
                    case 0: v = std::sin(a); break;   // sin (func table id 0)
                    case 1: v = std::fabs(a); break;  // stage marker for CAS funcs
                    default: r.error = "unknown CALL id"; return r;
                }
                push(v); break;
            }
            case OP_JMP: case OP_JZ: {
                if (pc + 2 > code.size()) { r.error = "truncated jump"; return r; }
                uint16_t addr = readU16(code, pc); pc += 2;
                if (op == OP_JMP || (sp && pop(a) && a == 0)) { pc = addr; }
                else if (op == OP_JZ && sp) { /* condition true: consumed above */ }
                break;
            }
            case OP_HALT:
                r.ok = true;
                r.value = (sp ? stack[sp - 1] : 0);
                return r;
            default:
                r.error = "unknown opcode"; return r;
        }
    }
    r.ok = true;
    r.value = (sp ? stack[sp - 1] : 0);
    return r;
}

RunResult run(const std::string& asm_text) {
    std::vector<uint8_t> code;
    std::string err;
    if (!assemble(asm_text, code, err)) {
        RunResult r; r.error = err; return r;
    }
    return execute(code);
}

} // namespace vm
} // namespace cao2
