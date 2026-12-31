/** @file /tests/test_series2.cpp
 *  @brief Tests for the formal series engine: expansions and residues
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
    // ---- Taylor expansions at 0 ----
    CHECK_EQ("series(sin(x), x, 0, 5)", "x^5/120-x^3/6+x");
    CHECK_EQ("series(cos(x), x, 0, 4)", "x^4/24-x^2/2+1");
    CHECK_EQ("series(exp(x), x, 0, 4)", "x^4/24+x^3/6+x^2/2+x+1");
    CHECK_EQ("series(ln(1+x), x, 0, 5)", "x^5/5-x^4/4+x^3/3-x^2/2+x");
    CHECK_EQ("series(atan(x), x, 0, 5)", "x^5/5-x^3/3+x");
    CHECK_EQ("series(tan(x), x, 0, 5)", "2*x^5/15+x^3/3+x");
    CHECK_EQ("series(sqrt(1+x), x, 0, 4)", "-5*x^4/128+x^3/16-x^2/8+x/2+1");
    CHECK_EQ("series((1+x)^(1/2), x, 0, 4)", "-5*x^4/128+x^3/16-x^2/8+x/2+1");
    CHECK_EQ("series(1/(1-x), x, 0, 4)", "x^4+x^3+x^2+x+1");
    CHECK_EQ("series(exp(x)*cos(x), x, 0, 4)", "-x^4/6-x^3/3+x+1");

    // ---- residues ----
    CHECK_EQ("residue(1/x, x, 0)", "1");
    CHECK_EQ("residue(exp(x)/x^3, x, 0)", "1/2");
    CHECK_EQ("residue(1/(x-2), x, 2)", "1");

    if (g_fail) {
        std::cerr << "test_series2: " << g_fail << " test(s) failed\n";
        return 1;
    }
    std::cout << "test_series2: all tests passed\n";
    return 0;
}
