/** @file /tests/test_ode.cpp
 *  @brief ODE solving unit tests for the CAS module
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
#include <vector>

#include "cas/ode.hpp"
#include "cas/parser.hpp"
#include "cas/printer.hpp"

using namespace CAS;

static int g_fail = 0;

/// parse the ODE (equation or =0 expression), dsolve it, compare the printed
/// first solution with the expected string
static void checkDsolve(const std::string& input, const std::string& expected) {
    Parser p;
    Exptree* e = p.parse(input);
    if (!e) {
        std::cerr << "FAIL parse '" << input << "': " << p.getError() << "\n";
        g_fail++;
        return;
    }
    std::vector<Exptree*> sols = dsolve(e, "y", "x");
    if (sols.empty()) {
        std::cerr << "FAIL dsolve '" << input << "': no solution found\n";
        g_fail++;
        return;
    }
    std::string got = printTree(sols[0]);
    for (size_t i = 1; i < sols.size(); ++i) freeTree(sols[i]);
    if (got != expected) {
        std::cerr << "FAIL dsolve '" << input << "': got '" << got
                  << "' want '" << expected << "'\n";
        g_fail++;
    }
}

/// the solver must report failure (no crash, no wrong answer)
static void checkDsolveFail(const std::string& input) {
    Parser p;
    Exptree* e = p.parse(input);
    if (!e) {
        std::cerr << "FAIL parse '" << input << "': " << p.getError() << "\n";
        g_fail++;
        return;
    }
    std::vector<Exptree*> sols = dsolve(e, "y", "x");
    for (Exptree* s : sols) freeTree(s);
    if (!sols.empty()) {
        std::cerr << "FAIL dsolve '" << input << "': expected no strategy, got '"
                  << printTree(sols[0]) << "'\n";
        g_fail++;
    }
}

int main() {
    // ---- first-order: homogeneous linear ----
    checkDsolve("diff(y,x) - y", "exp(x)*c_1");
    checkDsolve("diff(y,x) + 2*y", "exp(-2*x)*c_1");
    checkDsolve("diff(y,x)", "c_1");

    // ---- first-order: inhomogeneous linear ----
    checkDsolve("diff(y,x) + y - x", "x+exp(-x)*c_1-1");
    checkDsolve("diff(y,x) + y", "exp(-x)*c_1");

    // exp(ln(x)) cancellation: y' = y/x -> y = c_1*x
    checkDsolve("diff(y,x) - y/x", "c_1*abs(x)");

    // ---- first-order: separable (implicit solution = constant) ----
    // y' = x*y^2  =>  int dy/y^2 = int x dx  =>  x^2/2 - 1/y = c
    checkDsolve("diff(y,x) - x*y^2", "-x^2/2-1/y");
    // y' = -x/y  =>  y dy = -x dx  =>  y^2/2 + x^2/2 = c
    checkDsolve("diff(y,x) + x/y", "y^2/2+x^2/2");
    // y' = y^2  =>  -1/y = x + c
    checkDsolve("diff(y,x) - y^2", "-x-1/y");

    // ---- second-order: homogeneous constant coefficients ----
    checkDsolve("diff(y,x,2) + y", "sin(x)*c_2+cos(x)*c_1");
    checkDsolve("diff(y,x,2) - y", "exp(x)*c_1+exp(-x)*c_2");
    checkDsolve("diff(y,x,2) + 3*diff(y,x) + 2*y", "exp(-x)*c_1+exp(-2*x)*c_2");
    checkDsolve("diff(y,x,2) - 2*diff(y,x) + y", "(x*c_2+c_1)*exp(x)");
    // complex roots with damping: y'' + 2y' + 5y = 0, roots -1 +- 2i
    checkDsolve("diff(y,x,2) + 2*diff(y,x) + 5*y",
                "(sin(2*x)*c_2+cos(2*x)*c_1)*exp(-x)");

    // ---- second-order: undetermined coefficients ----
    checkDsolve("diff(y,x,2) + y - x", "x+sin(x)*c_2+cos(x)*c_1");
    checkDsolve("diff(y,x,2) + 2*diff(y,x) + y - x",
                "x+(x*c_2+c_1)*exp(-x)-2");
    checkDsolve("diff(y,x,2) - y - exp(x)",
                "x*exp(x)/2+exp(x)*c_1+exp(-x)*c_2");
    checkDsolve("diff(y,x,2) + y - sin(x)",
                "sin(x)*c_2+cos(x)*c_1-x*cos(x)/2");
    checkDsolve("diff(y,x,2) + y - cos(2*x)",
                "sin(x)*c_2+cos(x)*c_1-cos(2*x)/3");

    // ---- unsupported shapes must fail cleanly ----
    // variable coefficient (x*y' term)
    checkDsolveFail("x*diff(y,x) + y - x");
    // nonlinear second order
    checkDsolveFail("diff(y,x,2) - y^2");
    // third order unsupported
    checkDsolveFail("diff(y,x,3) - y");
    // diff with a foreign variable is rejected
    checkDsolveFail("diff(z,x) - z");

    if (g_fail == 0) {
        std::cout << "test_ode: all tests passed\n";
        return 0;
    }
    std::cout << "test_ode: " << g_fail << " test(s) failed\n";
    return 1;
}
