/** @file /tests/test_memory.cpp
 *  @brief Memory behaviour of the CAS module: pool usage and heap churn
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
#include <iostream>
#include <cstdlib>
#include <new>
#include <string>
#include <vector>

#include "cas/calculus.hpp"
#include "cas/exptree.hpp"
#include "cas/graph.hpp"
#include "cas/limit.hpp"
#include "cas/numbertheory.hpp"
#include "cas/ode.hpp"
#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

using namespace CAS;

static int g_fail = 0;

// ---- heap accounting -------------------------------------------------------
static size_t g_allocs = 0;
static size_t g_bytes = 0;
static bool g_track = false;

void* operator new(size_t n) {
    if (g_track) {
        ++g_allocs;
        g_bytes += n;
    }
    void* p = malloc(n);
    if (!p) throw std::bad_alloc();
    return p;
}
void operator delete(void* p) noexcept { free(p); }
void operator delete(void* p, size_t) noexcept { free(p); }

/// evaluate an expression and return its printed form
static std::string run(const std::string& expr) {
    Parser p;
    Exptree* e = p.parse(expr);
    if (!e) return "<parse error>";
    Exptree* r = simplify(e);
    std::string out = printTree(r);
    freeTree(r);
    return out;
}

/// evaluate and free: the pool must be empty afterwards
static size_t poolLeak(const std::string& expr) {
    Parser p;
    Exptree* e = p.parse(expr);
    if (!e) return 0;
    Exptree* r = simplify(e);
    freeTree(r);
    return g_pool().inUse();
}

/// ODE solve: the pool must be empty afterwards
static size_t odeLeak(const std::string& expr) {
    Parser p;
    Exptree* e = p.parse(expr);
    if (!e) return 0;
    auto sols = dsolve(e, "y", "x");
    for (Exptree* s : sols) freeTree(s);
    return g_pool().inUse();
}

int main() {
    // the pool must start empty
    g_pool();
    if (g_pool().inUse() != 0) {
        std::cerr << "FAIL: pool not empty at start\n";
        ++g_fail;
    }

    // ---- no pool leak after evaluation ----
    const char* exprs[] = {
        "(x+1)^20",
        "expand((x+y)^12)",
        "diff(x*sin(x),x)",
        "integrate(x^2*exp(x),x)",
        "solve(x^2-5*x+6=0,x)",
        "det(matrix([1,2],[3,4]))",
        "factor(360)",
        "lim(sin(x)/x,x,0)",
        "lim((3*x^2+x)/(2*x^2+1),x,inf)",
        "graphMst(graph(5, list([0,1],[1,2],[2,3],[3,4],[4,0])))",
        "graphChromPoly(graph(4, list([0,1],[0,2],[1,2])))",
        "graphMaxFlow(graph(4, list([0,1],[0,2],[1,3],[2,3]), list(3,2,2,3)))",
        "fibonacci(100)",
        "totient(1000)",
        "isprime(1000003)",
        "taylor(sin(x),x,0,5)",
    };
    for (const char* ex : exprs) {
        size_t leak = poolLeak(ex);
        if (leak) {
            std::cerr << "FAIL pool leak " << leak << " after '" << ex << "'\n";
            ++g_fail;
        }
    }

    // ---- no pool leak after ODE solving ----
    const char* odes[] = {
        "diff(y,x) - y",
        "diff(y,x) + y - x",
        "diff(y,x) - y/x",
        "diff(y,x) - x*y^2",
        "diff(y,x) + x/y",
        "diff(y,x) - y^2",
        "diff(y,x,2) + y",
        "diff(y,x,2) - 2*diff(y,x) + y",
        "diff(y,x,2) + 2*diff(y,x) + 5*y",
        "diff(y,x,2) + y - sin(x)",
        "diff(y,x,2) - y - exp(x)",
        "diff(y,x,2) + y - cos(2*x)",
        "diff(y,x,2) + 2*diff(y,x) + y - x",
        "x*diff(y,x) + y - x",
        "diff(y,x,3) - y",
    };
    for (const char* ex : odes) {
        size_t leak = odeLeak(ex);
        if (leak) {
            std::cerr << "FAIL pool leak " << leak << " after '" << ex << "'\n";
            ++g_fail;
        }
    }

    // ---- the pool must not leak heap on start-up ----
    // (the pool pre-builds thousands of nodes; every one of them used to
    //  touch the heap because BigInt allocated for each small value)
    g_track = true;
    g_allocs = 0;
    g_bytes = 0;
    {
        Exptree* n = g_pool().allocate();
        g_pool().free(n);
    }
    g_track = false;
    if (g_allocs > 1) {
        std::cerr << "FAIL: pool start-up performed " << g_allocs
                  << " heap allocations\n";
        ++g_fail;
    }

    // ---- evaluation must stay allocation-light ----
    // Target is the RT1011 with 8 MB external PSRAM: short-lived expansion
    // vectors may allocate, but the count must stay bounded and small.
    // The monomial fast path keeps (x+y)^12 around ~4000 tiny allocations
    // (down from ~16500 with full simplify per product); all are freed by
    // the time the expression is printed. Guard against regressions to the
    // old unbounded behaviour with a generous but finite ceiling.
    g_track = true;
    g_allocs = 0;
    g_bytes = 0;
    run("expand((x+y)^12)");
    g_track = false;
    if (g_allocs > 8192) {
        std::cerr << "FAIL: expand() performed " << g_allocs
                  << " heap allocations\n";
        ++g_fail;
    }

    // ---- big numbers must not corrupt the pool ----
    {
        std::string out = run("fibonacci(200)");
        if (out.size() < 40) {
            std::cerr << "FAIL: fibonacci(200) too short: " << out << "\n";
            ++g_fail;
        }
    }
    if (g_pool().inUse() != 0) {
        std::cerr << "FAIL: pool not empty at end (" << g_pool().inUse() << ")\n";
        ++g_fail;
    }

    if (g_fail == 0)
        std::cout << "test_memory: all passed\n";
    else
        std::cout << "test_memory: " << g_fail << " failure(s)\n";
    return g_fail == 0 ? 0 : 1;
}
