/** @file /tests/test_complex.cpp
 *  @brief Complex arithmetic and mixed-type coercion tests for the CAS module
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
    // ---- construction & collapse ----
    CHECK_EQ("complex(5,0)", "5");          // real coercion down
    CHECK_EQ("complex(0,1)", "i");
    CHECK_EQ("complex(0,-1)", "-i");
    CHECK_EQ("complex(x,0)", "x");

    // ---- complex arithmetic ----
    CHECK_EQ("complex(1,2)+complex(3,4)", "complex(4,6)");
    CHECK_EQ("complex(1,2)*complex(3,4)", "complex(-5,10)");
    CHECK_EQ("i*i", "-1");
    CHECK_EQ("i^3", "-i");
    CHECK_EQ("i^4", "1");
    CHECK_EQ("complex(1,2)/complex(1,-1)", "complex(-1/2,3/2)");
    CHECK_EQ("complex(3,4)/2", "complex(3/2,2)");
    CHECK_EQ("2/complex(1,-1)", "complex(1,1)");
    CHECK_EQ("conj(complex(1,2))", "complex(1,-2)");
    CHECK_EQ("realpart(complex(1,2))", "1");
    CHECK_EQ("imagpart(complex(1,2))", "2");
    CHECK_EQ("imagpart(3)", "0");
    CHECK_EQ("abs(complex(3,4))", "5");
    CHECK_EQ("abs(complex(1,1))", "sqrt(2)");
    CHECK_EQ("complex(1,2)^2", "complex(-3,4)");

    // ---- coercion ladder: real -> complex ----
    CHECK_EQ("complex(1,2)+5", "complex(6,2)");
    CHECK_EQ("5+complex(1,2)", "complex(6,2)");
    CHECK_EQ("x+complex(1,2)", "complex(x+1,2)");
    CHECK_EQ("2*complex(1,2)", "complex(2,4)");
    CHECK_EQ("2*complex(x,1)", "2*complex(x,1)");  // symbolic: stays product
    CHECK_EQ("1/(1+i)", "complex(1/2,-1/2)");

    // ---- coercion ladder: complex -> vector (elementwise) ----
    CHECK_EQ("complex(1,2)*[1,2]", "[complex(1,2),complex(2,4)]");
    CHECK_EQ("[1,2]+complex(1,1)", "[complex(2,1),complex(3,1)]");
    CHECK_EQ("2*[1,2,3]", "[2,4,6]");               // real -> vector broadcast
    CHECK_EQ("2+matrix([1,2],[3,4])",
             "matrix([3,4],[5,6])");                // real -> matrix broadcast

    // ---- mixed with matrix (vector -> matrix via dot) ----
    CHECK_EQ("dot([1,2],matrix([1,0],[0,1]))", "[1,2]");
    CHECK_EQ("dot(matrix([1,2],[3,4]),[1,1])", "[3,7]");

    std::cout << (g_fail ? "SOME TESTS FAILED\n" : "all complex tests passed\n");
    return g_fail ? 1 : 0;
}
