/** @file tools/sdk2asm.cpp
 *  @brief GD32 host tool: compile a complex-program expression to CaO2 ASM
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
#include <cctype>
#include <iostream>
#include <sstream>
#include <string>

// NOTE: this tool lives on the GD32 side. It does NOT link the SDK
// (the SDK at ../../sdk is interface-only and cannot be linked).
// It emits ASM text that the GD32 VM (../src/vm.cpp) translates/executes.

namespace {

struct Compiler {
    const std::string& s;
    size_t p = 0;
    std::ostringstream out;

    void ws() { while (p < s.size() && std::isspace((unsigned char)s[p])) ++p; }
    bool eat(char c) { ws(); if (p < s.size() && s[p] == c) { ++p; return true; } return false; }

    void expr() {
        term();
        while (true) {
            ws();
            if (eat('+')) { term(); out << "ADD\n"; }
            else if (eat('-')) { term(); out << "SUB\n"; }
            else break;
        }
    }
    void term() {
        power();
        while (true) {
            ws();
            if (eat('*')) { power(); out << "MUL\n"; }
            else if (eat('/')) { power(); out << "DIV\n"; }
            else break;
        }
    }
    void power() {
        atom();
        ws();
        if (eat('^')) { power(); out << "POW\n"; }
    }
    void atom() {
        ws();
        if (eat('(')) { expr(); eat(')'); return; }
        if (p < s.size() && s[p] == '-') { ++p; atom(); out << "NEG\n"; return; }
        size_t start = p;
        while (p < s.size() && (std::isdigit((unsigned char)s[p]) || s[p] == '.')) ++p;
        if (start == p) return;  // unsupported token: skip
        out << "PUSH_IMM " << s.substr(start, p - start) << "\n";
    }
};

std::string compileExpression(const std::string& expr) {
    Compiler c{expr, 0, std::ostringstream()};
    c.expr();
    c.out << "HALT\n";
    return c.out.str();
}

} // namespace

int main(int argc, char* argv[]) {
    std::string src;
    if (argc > 1) {
        for (int i = 1; i < argc; ++i) src += std::string(argv[i]) + " ";
    } else {
        std::getline(std::cin, src);
    }
    std::cout << compileExpression(src);
    return 0;
}
