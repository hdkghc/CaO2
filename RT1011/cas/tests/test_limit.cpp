/** @file /tests/test_limit.cpp
 *  @brief Limit evaluation unit tests for the CAS module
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
    // ---- direct substitution (continuous) ----
    CHECK_EQ("lim(x,x,2)", "2");
    CHECK_EQ("lim(x^2,x,3)", "9");
    CHECK_EQ("lim(sin(x),x,0)", "0");
    CHECK_EQ("lim(exp(x),x,0)", "1");
    CHECK_EQ("lim(x^2+3*x-1,x,-2)", "-3");
    CHECK_EQ("lim(sqrt(x),x,0)", "0");
    CHECK_EQ("lim(1/x,x,1)", "1");

    // ---- cancellation (0/0 form) ----
    CHECK_EQ("lim((x^2-1)/(x-1),x,1)", "2");
    CHECK_EQ("lim((x^3-1)/(x-1),x,1)", "3");
    CHECK_EQ("lim((x^2-4)/(x+2),x,-2)", "-4");
    CHECK_EQ("lim(sin(x)/x,x,0)", "1");          // via L'Hopital
    CHECK_EQ("lim((1-cos(x))/x^2,x,0)", "1/2");  // via L'Hopital

    // ---- poles ----
    CHECK_EQ("lim(1/x,x,0)", "nan");       // two-sided: no limit
    CHECK_EQ("lim(1/x,x,0,'+')", "inf");
    CHECK_EQ("lim(1/x,x,0,'-')", "-inf");
    CHECK_EQ("lim((x+1)/(x-1),x,1)", "nan");
    CHECK_EQ("lim((x+1)/(x-1),x,1,'+')", "inf");
    CHECK_EQ("lim(1/x^2,x,0)", "inf");      // even order: both sides +inf

    // ---- limits at infinity ----
    CHECK_EQ("lim(x^2,x,inf)", "inf");
    CHECK_EQ("lim(-x^2,x,inf)", "-inf");
    CHECK_EQ("lim(x,x,inf)", "inf");
    CHECK_EQ("lim(1/x,x,inf)", "0");
    CHECK_EQ("lim(x/x,x,inf)", "1");
    CHECK_EQ("lim((3*x^2+x)/(2*x^2+1),x,inf)", "3/2");
    CHECK_EQ("lim(x^3/x,x,inf)", "inf");
    CHECK_EQ("lim((x^2+1)/(x+1),x,inf)", "inf");
    CHECK_EQ("lim(exp(x),x,inf)", "inf");
    CHECK_EQ("lim(exp(-x),x,inf)", "0");
    CHECK_EQ("lim(exp(-x^2),x,inf)", "0");
    CHECK_EQ("lim(1/x,x,-inf)", "0");
    CHECK_EQ("lim(x^3,x,-inf)", "-inf");
    CHECK_EQ("lim(x^2,x,-inf)", "inf");
    CHECK_EQ("lim(log(x),x,inf)", "inf");

    // ---- direction markers ----
    CHECK_EQ("lim(1/x,x,0,\"+\")", "inf");
    CHECK_EQ("lim(1/x,x,0,\"-\")", "-inf");
    CHECK_EQ("lim(log(x),x,0,\"+\")", "-inf");

    // ---- unsupported stays symbolic ----
    CHECK_EQ("lim(sin(1/x),x,0)", "lim(sin(1/x),x,0)");
    CHECK_EQ("lim(x,y,2)", "lim(x,y,2)");

    if (g_fail == 0)
        std::cout << "test_limit: all passed\n";
    else
        std::cout << "test_limit: " << g_fail << " failure(s)\n";
    return g_fail == 0 ? 0 : 1;
}
