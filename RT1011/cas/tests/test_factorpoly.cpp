/** @file /tests/test_factorpoly.cpp
 *  @brief Tests for polynomial factorization, resultants and Groebner bases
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
    // ---- complete factorization over the rationals ----
    CHECK_EQ("factorpoly(x^2-1, x)", "(x-1)*(x+1)");
    CHECK_EQ("factorpoly(x^4+4, x)", "(x^2-2*x+2)*(x^2+2*x+2)");
    CHECK_EQ("factorpoly(x^6-1, x)", "(x^2-x+1)*(x^2+x+1)*(x-1)*(x+1)");
    CHECK_EQ("factorpoly(x^2+1, x)", "x^2+1");
    CHECK_EQ("factorpoly(x^3-1, x)", "(x^2+x+1)*(x-1)");

    // ---- square-free part ----
    CHECK_EQ("sqfr((x-1)^2*(x+1), x)", "x^2-1");

    // ---- resultant ----
    CHECK_EQ("resultant(x^2-1, x^2-4, x)", "9");
    CHECK_EQ("resultant(x^2+1, x-1, x)", "2");

    // ---- polynomial division ----
    CHECK_EQ("divide(x^3-1, x-1, x)", "[x^2+x+1,0]");

    // ---- polynomial gcd ----
    CHECK_EQ("gcd(x^2-1, x^2+2*x+1)", "x+1");
    CHECK_EQ("gcd(x^3-1, x^2-1)", "x-1");

    // ---- Groebner bases (lexicographic order) ----
    // x*y - 1 and x^2 + y^2 - 1  ->  y^4 - y^2 + 1 and x + y^3 - y
    CHECK_EQ("groebner([x^2+y^2-1, x*y-1],[x,y])", "[y^3+x-y,y^4-y^2+1]");
    // a single linear equation: the basis is the equation itself
    CHECK_EQ("groebner([x+y-1],[x,y])", "[y+x-1]");

    if (g_fail) {
        std::cerr << "test_factorpoly: " << g_fail << " test(s) failed\n";
        return 1;
    }
    std::cout << "test_factorpoly: all tests passed\n";
    return 0;
}
