/** @file /tests/test_transforms.cpp
 *  @brief Tests for Laplace transforms, inverse Laplace and discrete sums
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
    // ---- discrete sums ----
    CHECK_EQ("sum(k^2, k, 1, 10)", "385");
    CHECK_EQ("sum(k, k, 1, 100)", "5050");
    CHECK_EQ("sum(2^k, k, 1, 10)", "2046");
    CHECK_EQ("sum(1/2^k, k, 1, 10)", "1023/1024");
    CHECK_EQ("sum(1/k^2, k, 1, inf)", "pi^2/6");
    CHECK_EQ("sum(k, k, 1, n)", "n^2/2+n/2");

    // ---- discrete products ----
    CHECK_EQ("product(k, k, 1, 5)", "120");
    CHECK_EQ("product(k, k, 1, n)", "factorial(n)");

    // ---- Bernoulli numbers ----
    CHECK_EQ("bernoulli(0)", "1");
    CHECK_EQ("bernoulli(1)", "-1/2");
    CHECK_EQ("bernoulli(2)", "1/6");
    CHECK_EQ("bernoulli(4)", "-1/30");

    // ---- Laplace transforms ----
    CHECK_EQ("laplace(x^2, x, s)", "2/s^3");
    CHECK_EQ("laplace(x^3, x, s)", "6/s^4");
    CHECK_EQ("laplace(exp(x), x, s)", "1/(s-1)");
    CHECK_EQ("laplace(sin(x), x, s)", "1/(s^2+1)");
    CHECK_EQ("laplace(cos(x), x, s)", "s/(s^2+1)");
    CHECK_EQ("laplace(sinh(x), x, s)", "1/(s^2-1)");
    CHECK_EQ("laplace(x^2*exp(x), x, s)", "2/(s-1)^3");
    CHECK_EQ("laplace(x*sin(x), x, s)", "2*s/(s^2+1)^2");
    CHECK_EQ("laplace(2*x*exp(3*x), x, s)", "2/(s-3)^2");

    // ---- inverse Laplace transforms ----
    CHECK_EQ("ilt(1/(s-1), s, x)", "exp(x)");
    CHECK_EQ("ilt(1/(s+1)^2, s, x)", "x*exp(-x)");
    CHECK_EQ("ilt(1/(s^2+1), s, x)", "sin(x)");
    CHECK_EQ("ilt(2/(s^2-1), s, x)", "exp(x)-exp(-x)");

    if (g_fail) {
        std::cerr << "test_transforms: " << g_fail << " test(s) failed\n";
        return 1;
    }
    std::cout << "test_transforms: all tests passed\n";
    return 0;
}
