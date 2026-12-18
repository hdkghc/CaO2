/** @file /tests/test_simplify.cpp
 *  @brief Parser / printer / simplify / expand unit tests for the CAS module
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

#include "cas/expand.hpp"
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
        std::string got = printTree(simplify(e));                     \
        if (got != expected) {                                        \
            std::cerr << "FAIL '" << input << "': got '" << got       \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

#define CHECK_EXPAND(input, expected)                                 \
    do {                                                              \
        Parser p;                                                     \
        Exptree* e = p.parse(input);                                  \
        if (!e) {                                                     \
            std::cerr << "FAIL parse '" << input << "': "             \
                      << p.getError() << "\n";                        \
            g_fail++;                                                 \
            break;                                                    \
        }                                                             \
        std::string got = printTree(expand(e));                       \
        if (got != expected) {                                        \
            std::cerr << "FAIL expand '" << input << "': got '"       \
                      << got << "' want '" << expected << "'\n";      \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

int main() {
    // parser + printer round trips
    CHECK_EQ("1+2", "3");
    CHECK_EQ("1/2+1/3", "5/6");
    CHECK_EQ("2*3+4", "10");
    CHECK_EQ("x", "x");
    CHECK_EQ("2x", "2*x");
    CHECK_EQ("-x", "-x");
    CHECK_EQ("x-x", "0");
    CHECK_EQ("x+x", "2*x");
    CHECK_EQ("x*x", "x^2");
    CHECK_EQ("x*x*x", "x^3");
    CHECK_EQ("x^2*x^3", "x^5");
    CHECK_EQ("x^0", "1");
    CHECK_EQ("x^1", "x");
    CHECK_EQ("3/9", "1/3");
    CHECK_EQ("0.5", "1/2");
    CHECK_EQ("0.25+0.25", "1/2");
    CHECK_EQ("sqrt(999)", "3*sqrt(111)");
    CHECK_EQ("sqrt(16)", "4");
    CHECK_EQ("sqrt(2)^2", "2");
    CHECK_EQ("sin(0)", "0");
    CHECK_EQ("cos(0)", "1");
    CHECK_EQ("ln(1)", "0");
    CHECK_EQ("exp(0)", "1");
    CHECK_EQ("(x+1)^2", "(x+1)^2");  // unexpanded but stable
    CHECK_EQ("1/x", "1/x");
    CHECK_EQ("x/x", "1");
    CHECK_EQ("x^2/x", "x");
    CHECK_EQ("2x+3x", "5*x");
    CHECK_EQ("x*2*x", "2*x^2");
    CHECK_EQ("-(x-y)", "y-x");
    CHECK_EQ("x-2x", "-x");
    CHECK_EQ("abs(-5)", "5");
    CHECK_EQ("2*(x+1)-(x+1)", "x+1");
    CHECK_EQ("atan(0)", "0");

    // expand
    CHECK_EXPAND("(x+1)^2", "x^2+2*x+1");
    CHECK_EXPAND("(x+1)*(x+2)", "x^2+3*x+2");
    CHECK_EXPAND("(x+1)^3", "x^3+3*x^2+3*x+1");
    CHECK_EXPAND("2*(3*x+4)", "6*x+8");
    CHECK_EXPAND("(x+1)*(x-1)", "x^2-1");

    if (g_fail == 0) std::cout << "test_simplify OK\n";
    return g_fail == 0 ? 0 : 1;
}
