/** @file src/compiler.cpp
 *  @brief SDK compiler: expression -> ASM text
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

#include "cao2/sdk/sdk.hpp"

#include <cctype>
#include <sstream>

namespace cao2 {
namespace sdk {

const char* version() { return "cao2-sdk-0.1"; }

namespace {
// recursive descent over the expression string, emitting postfix ASM
struct Compiler {
    const std::string& s;
    size_t p = 0;
    std::ostringstream out;

    void ws() { while (p < s.size() && std::isspace((unsigned char)s[p])) ++p; }
    bool eat(char c) { ws(); if (p < s.size() && s[p] == c) { ++p; return true; } return false; }

    void expr() { term(); while (true) {
        ws();
        if (eat('+')) { term(); out << "ADD\n"; }
        else if (eat('-')) { term(); out << "SUB\n"; }
        else break;
    }}
    void term() { power(); while (true) {
        ws();
        if (eat('*')) { power(); out << "MUL\n"; }
        else if (eat('/')) { power(); out << "DIV\n"; }
        else break;
    }}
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
}

std::string compileExpression(const std::string& expr) {
    Compiler c{expr, 0, std::ostringstream()};
    c.expr();
    c.out << "HALT\n";
    return c.out.str();
}

std::string compileFile(const std::string& source) {
    std::ostringstream all;
    std::istringstream in(source);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        all << "; --- line ---\n" << compileExpression(line);
    }
    return all.str();
}

} // namespace sdk
} // namespace cao2
