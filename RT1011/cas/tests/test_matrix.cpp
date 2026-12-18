/** @file /tests/test_matrix.cpp
 *  @brief Vector / matrix unit tests for the CAS module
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
    // ---- literals & printing ----
    CHECK_EQ("[1,2,3]", "[1,2,3]");
    CHECK_EQ("matrix([1,2],[3,4])", "matrix([1,2],[3,4])");
    CHECK_EQ("matrix([x,2],[3,4])", "matrix([x,2],[3,4])");  // symbolic stays

    // ---- det (Bareiss) ----
    CHECK_EQ("det(matrix([1,2],[3,4]))", "-2");
    CHECK_EQ("det(matrix([2,0,1],[1,3,2],[1,1,2]))", "6");
    CHECK_EQ("det(matrix([2,1,0,0],[1,2,1,0],[0,1,2,1],[0,0,1,2]))", "5");
    CHECK_EQ("det(matrix([0,1],[1,0]))", "-1");           // pivot swap path
    CHECK_EQ("det(matrix([1,2,3],[4,5,6],[7,8,9]))", "0");  // singular
    CHECK_EQ("det(matrix([x,2],[3,4]))", "det(matrix([x,2],[3,4]))");  // symbolic kept
    CHECK_EQ("det(5)", "5");  // det of scalar

    // ---- transpose (works symbolically) ----
    CHECK_EQ("transpose(matrix([1,2,3],[4,5,6]))", "matrix([1,4],[2,5],[3,6])");
    CHECK_EQ("transpose([1,2,3])", "matrix([1],[2],[3])");
    CHECK_EQ("transpose(matrix([x,y],[1,2]))", "matrix([x,1],[y,2])");

    // ---- ident ----
    CHECK_EQ("ident(3)", "matrix([1,0,0],[0,1,0],[0,0,1])");
    CHECK_EQ("ident(2)", "matrix([1,0],[0,1])");

    // ---- invert (Gauss-Jordan, exact rationals) ----
    CHECK_EQ("invert(matrix([1,2],[3,4]))", "matrix([-2,1],[3/2,-1/2])");
    CHECK_EQ("dot(matrix([1,2],[3,4]),invert(matrix([1,2],[3,4])))",
             "matrix([1,0],[0,1])");  // A·A^-1 = I
    CHECK_EQ("invert(matrix([1,2],[2,4]))", "invert(matrix([1,2],[2,4]))");  // singular kept

    // ---- dot / matmul ----
    CHECK_EQ("dot([1,2,3],[4,5,6])", "32");
    CHECK_EQ("dot(matrix([1,2],[3,4]),matrix([5,6],[7,8]))",
             "matrix([19,22],[43,50])");
    CHECK_EQ("dot(matrix([1,0],[0,1]),[7,9])", "[7,9]");      // matrix · vector
    CHECK_EQ("dot([7,9],matrix([1,0],[0,1]))", "[7,9]");      // vector · matrix
    CHECK_EQ("dot([x,1],[1,2])", "x+2");                       // symbolic entries
    CHECK_EQ("2*matrix([1,2],[3,4])", "matrix([2,4],[6,8])");  // scalar scaling
    CHECK_EQ("matrix([1,2],[3,4])*matrix([0,1],[1,0])",
             "matrix([2,1],[4,3])");  // implicit * folds as matmul

    // ---- cross / norm / angle ----
    CHECK_EQ("cross([1,0,0],[0,1,0])", "[0,0,1]");
    CHECK_EQ("cross([2,3],[4,5])", "-2");            // 2D -> scalar z
    CHECK_EQ("norm([3,4])", "5");                    // perfect square folds
    CHECK_EQ("norm([1,1])", "sqrt(2)");
    CHECK_EQ("angle([1,0],[0,1])", "acos(0)");       // symbolic angle kept

    // ---- rank ----
    CHECK_EQ("rank(matrix([1,2],[2,4]))", "1");
    CHECK_EQ("rank(matrix([1,2,3],[4,5,6],[7,8,9]))", "2");
    CHECK_EQ("rank(ident(4))", "4");

    // ---- matrix addition (elementwise via sum hook) ----
    CHECK_EQ("matrix([1,2],[3,4])+matrix([1,1],[1,1])", "matrix([2,3],[4,5])");
    CHECK_EQ("matrix([1,2],[3,4])+matrix([x,1],[1,1])", "matrix([x+1,3],[4,5])");
    CHECK_EQ("matrix([1,2],[3,4])+matrix([1],[1])",
             "matrix([1],[1])+matrix([1,2],[3,4])");  // shape mismatch stays symbolic

    // ---- eigenvals (2x2 / 3x3) ----
    CHECK_EQ("eigenvals(matrix([0,1],[-2,-3]))", "[-1,-2]");
    CHECK_EQ("eigenvals(matrix([2,0],[0,3]))", "[3,2]");
    CHECK_EQ("eigenvals(matrix([0,1],[-1,0]))", "[i,-i]");  // complex pair
    CHECK_EQ("eigenvals(matrix([2,0,0],[0,3,0],[0,0,4]))", "[2,4,3]");
    CHECK_EQ("eigenvals(matrix([1,1,0],[0,1,1],[0,0,1]))", "[1,1,1]");

    // ---- eigenvecs (rational eigenvalues, discovery order matches eigenvals) ----
    CHECK_EQ("eigenvecs(matrix([2,0],[0,3]))", "[[0,1],[1,0]]");
    CHECK_EQ("eigenvecs(matrix([2,1],[0,3]))", "[[1,1],[1,0]]");
    CHECK_EQ("eigenvecs(matrix([1,1],[0,1]))", "[[1,0]]");  // defective: one vector
    CHECK_EQ("eigenvecs(matrix([1,1,0],[0,1,1],[0,0,1]))", "[[1,0,0]]");

    std::cout << (g_fail ? "SOME TESTS FAILED\n" : "all matrix tests passed\n");
    return g_fail ? 1 : 0;
}
