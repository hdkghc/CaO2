/** @file /tests/test_calculus.cpp
 *  @brief Differentiation and integration tests for the CAS module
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

#include "cas/calculus.hpp"
#include "cas/parser.hpp"
#include "cas/printer.hpp"

using namespace CAS;

static int g_fail = 0;

std::string runDiff(const std::string& input) {
    Parser p;
    Exptree* e = p.parse(input);
    if (!e) return std::string("PARSE_ERR:") + p.getError();
    return printTree(differentiate(e, "x"));
}

std::string runInt(const std::string& input) {
    Parser p;
    Exptree* e = p.parse(input);
    if (!e) return std::string("PARSE_ERR:") + p.getError();
    Exptree* r = integrate(e, "x");
    if (!r) return "NO_STRATEGY";
    return printTree(r);
}

#define CHECK_DIFF(input, expected)                                   \
    do {                                                              \
        std::string got = runDiff(input);                             \
        if (got != expected) {                                        \
            std::cerr << "FAIL d/dx " << input << ": got '" << got    \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

#define CHECK_INT(input, expected)                                    \
    do {                                                              \
        std::string got = runInt(input);                              \
        if (got != expected) {                                        \
            std::cerr << "FAIL int " << input << ": got '" << got     \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

int main() {
    // ---- differentiation ----
    CHECK_DIFF("x^2", "2*x");
    CHECK_DIFF("x^3+x", "3*x^2+1");
    CHECK_DIFF("sin(x)", "cos(x)");
    CHECK_DIFF("cos(x)", "-sin(x)");
    CHECK_DIFF("exp(x)", "exp(x)");
    CHECK_DIFF("e^x", "exp(x)");
    CHECK_DIFF("ln(x)", "1/x");
    CHECK_DIFF("sqrt(x)", "1/(2*sqrt(x))");
    CHECK_DIFF("sin(2x)", "2*cos(2*x)");
    CHECK_DIFF("x*sin(x)", "x*cos(x)+sin(x)");
    CHECK_DIFF("x^2*exp(x)", "x^2*exp(x)+2*x*exp(x)");
    CHECK_DIFF("tan(x)", "tan(x)^2+1");

    // ---- integration: polynomials ----
    CHECK_INT("x^2", "x^3/3");
    CHECK_INT("x^2+3x+1", "x^3/3+3*x^2/2+x");
    CHECK_INT("2", "2*x");
    CHECK_INT("x^100", "x^101/101");
    CHECK_INT("3x^2", "x^3");

    // ---- integration: table with linear substitution ----
    CHECK_INT("sin(x)", "-cos(x)");
    CHECK_INT("cos(x)", "sin(x)");
    CHECK_INT("exp(x)", "exp(x)");
    CHECK_INT("sin(2x)", "-cos(2*x)/2");
    CHECK_INT("cos(3x+1)", "sin(3*x+1)/3");
    CHECK_INT("exp(2x)", "exp(2*x)/2");
    CHECK_INT("sqrt(x)", "2*sqrt(x)");
    CHECK_INT("tan(x)", "-ln(abs(cos(x)))");
    CHECK_INT("ln(x)", "x*ln(x)-x");

    // ---- integration: powers of linear ----
    CHECK_INT("(x+1)^2", "x^3/3+x^2+x");
    CHECK_INT("1/x", "ln(abs(x))");
    CHECK_INT("1/(2x+1)", "ln(abs(x+1/2))/2");

    // ---- integration: u-substitution ----
    CHECK_INT("x*exp(x^2)", "exp(x^2)/2");
    CHECK_INT("2x*sin(x^2)", "-cos(x^2)");

    // ---- integration: by parts ----
    CHECK_INT("x*ln(x)", "x^2*ln(x)/2-x^2/4");
    CHECK_INT("x*exp(x)", "x*exp(x)-exp(x)");
    CHECK_INT("x*sin(x)", "-x*cos(x)+sin(x)");

    // ---- integration: partial fractions ----
    CHECK_INT("1/(x-1)", "ln(abs(x-1))");
    CHECK_INT("1/(x-1)+1/(x-2)", "ln(abs(x-2))+ln(abs(x-1))");
    CHECK_INT("x/(x^2+1)", "ln(x^2+1)/2");
    CHECK_INT("1/(x^2+1)", "atan(x)");
    // ---- integration: general irreducible quadratics ----
    CHECK_INT("1/(x^2+2x+5)", "atan((x+1)/2)/2");
    CHECK_INT("(2x+1)/(x^2+x+1)", "ln(x^2+x+1)");
    CHECK_INT("1/((x-1)*(x^2+1))", "ln(abs(x-1))/2-ln(x^2+1)/4-atan(x)/2");
    CHECK_INT("1/((x-1)^2*(x^2+1))", "-1/2/(x-1)+ln(x^2+1)/4-ln(abs(x-1))/2");
    CHECK_INT("1/x^2", "-1/x");

    if (g_fail == 0) std::cout << "test_calculus OK\n";
    return g_fail == 0 ? 0 : 1;
}
