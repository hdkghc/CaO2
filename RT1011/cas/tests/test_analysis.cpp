/** @file /tests/test_analysis.cpp
 *  @brief Analysis unit tests: Sturm chains, root isolation, Newton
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

#include "cas/analysis.hpp"
#include "cas/parser.hpp"
#include "cas/poly.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

using namespace CAS;

static int g_fail = 0;

static void expectTrue(bool ok, const std::string& msg) {
    if (!ok) { std::cerr << "FAIL: " << msg << "\n"; ++g_fail; }
}

#define CHECK_EQ(input, expected)                                        \
    do {                                                                 \
        Parser p;                                                        \
        Exptree* e = p.parse(input);                                     \
        if (!e) {                                                        \
            std::cerr << "FAIL parse '" << input << "': " << p.getError() << "\n"; \
            g_fail++; break;                                             \
        }                                                                \
        std::string got = printTree(simplify(e));                        \
        if (got != expected) {                                           \
            std::cerr << "FAIL '" << input << "': got '" << got          \
                      << "' want '" << expected << "'\n";                \
            g_fail++;                                                    \
        }                                                                \
    } while (0)

int main() {
    // ---- Sturm chain structure ----
    {
        Parser p;
        Exptree* e = p.parse("x^2 - 2");
        Poly poly;
        expectTrue(toPoly(e, "x", poly), "toPoly(x^2-2)");
        freeTree(e);
        std::vector<Poly> chain = sturmChain(poly);
        // p=x^2-2, p'=2x, rem=-(-2)=... chain length >= 2
        expectTrue(chain.size() >= 2, "sturm chain length >= 2 for quadratic");
        int count = sturmCount(chain, Rational(-2), Rational(2));
        expectTrue(count == 2, "x^2-2 has 2 real roots in (-2,2)");
    }
    {
        Parser p;
        Exptree* e = p.parse("x^2 + 1");
        Poly poly;
        toPoly(e, "x", poly);
        freeTree(e);
        auto roots = isolateRealRoots(poly, 8);
        expectTrue(roots.empty(), "x^2+1 has no real roots");
    }
    {
        Parser p;
        Exptree* e = p.parse("x^2 - 2");
        Poly poly;
        toPoly(e, "x", poly);
        freeTree(e);
        auto roots = isolateRealRoots(poly, 12);
        expectTrue(roots.size() == 2, "x^2-2 has 2 isolated roots");
        if (roots.size() == 2) {
            // intervals should be narrow and ordered
            expectTrue(roots[0].second < roots[1].first,
                       "root intervals are ordered and disjoint");
        }
    }
    {
        Parser p;
        Exptree* e = p.parse("x^3 - x");  // roots -1, 0, 1
        Poly poly;
        toPoly(e, "x", poly);
        freeTree(e);
        auto roots = isolateRealRoots(poly, 12);
        expectTrue(roots.size() == 3, "x^3-x has 3 isolated roots");
    }

    // ---- text-syntax hooks: just check it produces a list, not a symbol ----
    {
        Parser p;
        Exptree* e = p.parse("realroots(x^2-2, x, 10)");
        Exptree* r = simplify(e);
        expectTrue(r && r->t == Exptree::T::Func && r->var == op::LIST,
                   "realroots returns a list");
        freeTree(r);
    }
    {
        Parser p;
        Exptree* e = p.parse("sturm(x^2-2, x)");
        Exptree* r = simplify(e);
        expectTrue(r && r->t == Exptree::T::Func && r->var == op::LIST,
                   "sturm returns a list");
        freeTree(r);
    }

    // ---- hook stability: non-poly input stays symbolic, never crashes ----
    {
        Parser p;
        Exptree* e = p.parse("realroots(sin(x), x)");
        Exptree* r = simplify(e);
        expectTrue(r != nullptr, "realroots of non-poly returns a tree");
        freeTree(r);
    }

    if (g_fail == 0) {
        std::cout << "test_analysis: all tests passed\n";
        return 0;
    }
    std::cout << "test_analysis: " << g_fail << " test(s) failed\n";
    return 1;
}
