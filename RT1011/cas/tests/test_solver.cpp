/** @file /tests/test_solver.cpp
 *  @brief Equation solver tests for the CAS module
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
#include <algorithm>
#include <iostream>
#include <vector>

#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/solver.hpp"

using namespace CAS;

static int g_fail = 0;

std::string runSolve(const std::string& input) {
    Parser p;
    Exptree* e = p.parse(input);
    if (!e) return std::string("PARSE_ERR:") + p.getError();
    std::vector<Exptree*> roots = solveEquation(e, "x");
    std::vector<std::string> strs;
    for (Exptree* r : roots) {
        strs.push_back(printTree(r));
        freeTree(r);
    }
    std::sort(strs.begin(), strs.end());
    std::string out = "[";
    for (size_t i = 0; i < strs.size(); ++i) {
        if (i) out += ", ";
        out += strs[i];
    }
    out += "]";
    return out;
}

#define CHECK_SOLVE(input, expected)                                  \
    do {                                                              \
        std::string got = runSolve(input);                            \
        if (got != expected) {                                        \
            std::cerr << "FAIL solve " << input << ": got '" << got   \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

int main() {
    // linear
    CHECK_SOLVE("2x+4=0", "[-2]");
    CHECK_SOLVE("3x-6=0", "[2]");
    CHECK_SOLVE("x/2=1", "[2]");
    // quadratic with rational roots
    CHECK_SOLVE("x^2-5x+6=0", "[2, 3]");
    CHECK_SOLVE("x^2=4", "[-2, 2]");
    CHECK_SOLVE("x^2+2x+1=0", "[-1]");
    // quadratic with radical roots
    CHECK_SOLVE("x^2-2=0", "[-sqrt(2), sqrt(2)]");
    CHECK_SOLVE("x^2-x-1=0", "[(-sqrt(5)+1)/2, (sqrt(5)+1)/2]");
    // cubic with rational roots
    CHECK_SOLVE("x^3-6x^2+11x-6=0", "[1, 2, 3]");
    CHECK_SOLVE("x^3-1=0", "[(-sqrt(3)*i-1)/2, (sqrt(3)*i-1)/2, 1]");
    CHECK_SOLVE("x^2+1=0", "[-i, i]");
    CHECK_SOLVE("x^4+4=0", "[complex(-1,-1), complex(-1,1), complex(1,-1), complex(1,1)]");
    // quartic
    CHECK_SOLVE("x^4-5x^2+4=0", "[-1, -2, 1, 2]");
    // no rational strategy
    CHECK_SOLVE("x^5-x+1=0", "[]");

    if (g_fail == 0) std::cout << "test_solver OK\n";
    return g_fail == 0 ? 0 : 1;
}
