/** @file /tests/test_algebra.cpp
 *  @brief Tests for the extended algebra module: rational functions,
 *         partial fractions, trig simplification and statistics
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
    // ---- numerator / denominator ----
    CHECK_EQ("numerator((x^2-1)/(x+1))", "x^2-1");
    CHECK_EQ("denominator((x^2-1)/(x+1))", "x+1");
    CHECK_EQ("numerator(x^2+1)", "x^2+1");
    CHECK_EQ("denominator(x^2+1)", "1");

    // ---- ratsimp: cancel the common factor ----
    CHECK_EQ("ratsimp((x^2-1)/(x-1))", "x+1");
    CHECK_EQ("ratsimp((x^2+2*x+1)/(x+1))", "x+1");
    CHECK_EQ("ratsimp((x^2-4)/(x-2))", "x+2");
    CHECK_EQ("ratsimp(1/x)", "1/x");

    // ---- partfrac ----
    CHECK_EQ("partfrac(1/(x^2-1), x)", "1/2/(x-1)-1/2/(x+1)");
    CHECK_EQ("partfrac(1/(x*(x-1)), x)", "1/(x-1)-1/x");
    CHECK_EQ("partfrac((x+2)/(x-1)^2, x)", "3/(x-1)^2+1/(x-1)");

    // ---- trigsimp: sin^2 + cos^2 = 1 ----
    CHECK_EQ("trigsimp(sin(x)^2+cos(x)^2)", "1");
    CHECK_EQ("trigsimp(2*sin(x)^2+3*cos(x)^2)", "cos(x)^2+2");
    CHECK_EQ("trigsimp(sin(x)^2)", "sin(x)^2");

    // ---- trigexpand / trigreduce ----
    CHECK_EQ("trigexpand(sin(2*x))", "2*sin(x)*cos(x)");
    CHECK_EQ("trigreduce(sin(x)^2)", "(-cos(2*x)+1)/2");

    // ---- numeric helpers ----
    CHECK_EQ("floor(3/2)", "1");
    CHECK_EQ("ceiling(3/2)", "2");
    CHECK_EQ("round(3/2)", "2");
    CHECK_EQ("sign(-5)", "-1");
    CHECK_EQ("mod(7,3)", "1");
    CHECK_EQ("rem(7,3)", "1");
    CHECK_EQ("quotient(7,3)", "2");
    CHECK_EQ("factorial(5)", "120");
    CHECK_EQ("harmonic(4)", "25/12");

    // ---- statistics ----
    CHECK_EQ("mean([1,2,3,4])", "5/2");
    CHECK_EQ("median([1,3,2,4])", "5/2");
    CHECK_EQ("variance([1,2,3,4])", "5/4");
    CHECK_EQ("stddev([2,2,2])", "0");

    if (g_fail) {
        std::cerr << "test_algebra: " << g_fail << " test(s) failed\n";
        return 1;
    }
    std::cout << "test_algebra: all tests passed\n";
    return 0;
}
