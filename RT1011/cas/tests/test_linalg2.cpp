/** @file /tests/test_linalg2.cpp
 *  @brief Tests for the extended linear algebra module and LaTeX output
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
#include <iostream>

#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

using namespace CAS;

static int g_fail = 0;

#define CHECK_EQ(input, expected)                                     \
    do {                                                              \
        Parser p;                                                     \
        Exptree* e = p.parse(input);                                  \
        if (!e) {                                                     \
            std::cerr << "FAIL parse '" << input << "': "             \
                      << p.getError() << "\n";                        \
            g_fail++;                                                 \
            break;                                                    \
        }                                                             \
        Exptree* r = simplify(e);                                    \
        std::string got = printTree(r);                               \
        freeTree(r);                                                 \
        if (got != expected) {                                        \
            std::cerr << "FAIL '" << input << "': got '" << got       \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

int main() {
    // ---- trace and characteristic polynomial ----
    CHECK_EQ("trace(matrix([1,2],[3,4]))", "5");
    CHECK_EQ("trace(matrix([1,2,3],[4,5,6],[7,8,9]))", "15");
    CHECK_EQ("charpoly(matrix([1,2],[3,4]), x)", "x^2-5*x-2");

    // ---- null space and the two spaces ----
    CHECK_EQ("nullspace(matrix([1,2],[2,4]))", "[[-2,1]]");
    CHECK_EQ("columnspace(matrix([1,2],[2,4]))", "[[1,2]]");
    CHECK_EQ("rowspace(matrix([1,2],[2,4]))", "[[1,2]]");

    // ---- linear system solving ----
    CHECK_EQ("linsolve([x+y=3, x-y=1],[x,y])", "[=(x,2),=(y,1)]");

    // ---- matrix power ----
    CHECK_EQ("matpow(matrix([1,1],[0,1]), 5)", "matrix([1,5],[0,1])");
    CHECK_EQ("matpow(matrix([2,0],[0,3]), 2)", "matrix([4,0],[0,9])");

    // ---- LaTeX rendering ----
    CHECK_EQ("tex(x^2/3+sqrt(2))", "\\frac{1}{3} x^{2} + \\sqrt{2}");
    CHECK_EQ("tex(sin(x)/cos(x))", "\\frac{\\sin\\left(x\\right)}{\\cos\\left(x\\right)}");
    CHECK_EQ("tex(matrix([1,2],[3,4]))", "\\begin{pmatrix}1 & 2 \\\\ 3 & 4\\end{pmatrix}");

    if (g_fail) {
        std::cerr << "test_linalg2: " << g_fail << " test(s) failed\n";
        return 1;
    }
    std::cout << "test_linalg2: all tests passed\n";
    return 0;
}
