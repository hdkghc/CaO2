/** @file /tests/test_leaktmp.cpp
 *  @brief Diagnostic helper: reports the node pool usage of single calls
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
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>

#include "cas/calculus.hpp"
#include "cas/exptree.hpp"
#include "cas/ode.hpp"
#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

using namespace CAS;

/// evaluate an expression and report the pool usage afterwards
static void report(const char* expr) {
    Parser p;
    Exptree* e = p.parse(expr);
    if (!e) {
        std::printf("%-52s parse error\n", expr);
        return;
    }
    Exptree* r = simplify(e);
    std::string out = printTree(r);
    size_t used = g_pool().inUse();
    freeTree(r);
    std::printf("%-52s -> %-28s pool=%zu\n", expr, out.substr(0, 28).c_str(),
                used);
}

/// solve an ODE and report the pool usage afterwards
static void reportOde(const char* expr) {
    Parser p;
    Exptree* e = p.parse(expr);
    if (!e) {
        std::printf("%-52s parse error\n", expr);
        return;
    }
    auto sols = dsolve(e, "y", "x");
    std::string out = sols.empty() ? "(none)" : printTree(sols[0]);
    for (Exptree* s : sols) freeTree(s);
    std::printf("%-52s -> %-28s pool=%zu\n", expr, out.substr(0, 28).c_str(),
                g_pool().inUse());
}

int main(int argc, char** argv) {
    g_pool();
    if (argc > 1) {
        for (int i = 1; i < argc; ++i) report(argv[i]);
        return 0;
    }
    report("(x+1)^20");
    report("expand((x+y)^12)");
    report("diff(x*sin(x),x)");
    report("integrate(x^2*exp(x),x)");
    report("solve(x^2-5*x+6=0,x)");
    report("lim(sin(x)/x,x,0)");
    report("taylor(sin(x),x,0,5)");
    report("fibonacci(100)");
    reportOde("diff(y,x) - y");
    reportOde("diff(y,x) + y - x");
    reportOde("diff(y,x,2) + y - sin(x)");
    return 0;
}
