/** @file /tests/test_series.cpp
 *  @brief Exact trig values and Taylor series tests for the CAS module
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
        std::string got = printTree(simplify(e));                     \
        if (got != expected) {                                        \
            std::cerr << "FAIL '" << input << "': got '" << got       \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

int main() {
    // ---- exact trig values on the pi grid ----
    CHECK_EQ("sin(pi/6)", "1/2");
    CHECK_EQ("sin(pi/4)", "sqrt(2)/2");
    CHECK_EQ("sin(pi/3)", "sqrt(3)/2");
    CHECK_EQ("sin(pi/2)", "1");
    CHECK_EQ("sin(pi)", "0");
    CHECK_EQ("sin(2*pi)", "0");           // periodicity
    CHECK_EQ("sin(3*pi/2)", "-1");        // normalization into (-pi, pi]
    CHECK_EQ("sin(-pi/2)", "-1");
    CHECK_EQ("cos(pi/3)", "1/2");
    CHECK_EQ("cos(pi/4)", "sqrt(2)/2");
    CHECK_EQ("cos(pi/2)", "0");
    CHECK_EQ("cos(pi)", "-1");
    CHECK_EQ("cos(2*pi)", "1");
    CHECK_EQ("cos(-pi/3)", "1/2");        // even symmetry
    CHECK_EQ("tan(pi/6)", "sqrt(3)/3");
    CHECK_EQ("tan(pi/4)", "1");
    CHECK_EQ("tan(pi/3)", "sqrt(3)");
    CHECK_EQ("tan(pi)", "0");
    CHECK_EQ("tan(-pi/4)", "-1");
    CHECK_EQ("tan(pi/2)", "tan(pi/2)");   // undefined: stays symbolic
    CHECK_EQ("sin(pi/12)", "sin(pi/12)"); // off-grid: stays symbolic

    // ---- odd/even symmetry on symbolic arguments ----
    CHECK_EQ("sin(-x)", "-sin(x)");
    CHECK_EQ("cos(-x)", "cos(x)");
    CHECK_EQ("tan(-x)", "-tan(x)");
    CHECK_EQ("sin(x)", "sin(x)");

    // ---- taylor series ----
    CHECK_EQ("taylor(sin(x),x,0,5)", "x^5/120-x^3/6+x");
    CHECK_EQ("taylor(exp(x),x,0,3)", "x^3/6+x^2/2+x+1");
    CHECK_EQ("taylor(cos(x),x,0,4)", "x^4/24-x^2/2+1");
    CHECK_EQ("taylor(ln(1+x),x,0,4)", "-x^4/4+x^3/3-x^2/2+x");
    CHECK_EQ("taylor(1/(1-x),x,0,3)", "x^3+x^2+x+1");
    CHECK_EQ("taylor(exp(x),x,1,2)", "taylor(exp(x),x,1,2)");  // e not rational: symbolic

    std::cout << (g_fail ? "SOME TESTS FAILED\n" : "all series/trig tests passed\n");
    return g_fail ? 1 : 0;
}
