/** @file /tests/test_graph.cpp
 *  @brief Graph theory unit tests for the CAS module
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

/// evaluate an expression built at runtime (keeps the string alive)
static std::string evalExpr(const std::string& expr) {
    Parser p;
    Exptree* e = p.parse(expr);
    if (!e) return "<parse error>";
    std::string out = printTree(simplify(e));
    freeTree(e);
    return out;
}

/// evaluate a (possibly runtime-built) expression and free the tree

#define CHECK_EQ(input, expected)                                     \
    do {                                                              \
        Parser p;                                                     \
        const std::string in_s(input);                          \
        Exptree* e = p.parse(in_s.c_str());                           \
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
    // ---- builder ----
    // triangle: adjacency of K3
    CHECK_EQ("graph(3, list([0,1],[0,2],[1,2]))",
             "matrix([0,1,1],[1,0,1],[1,1,0])");
    // weighted: single edge 0-1 of weight 5
    CHECK_EQ("graph(2, list([0,1]), list(5))", "matrix([0,5],[5,0])");
    // out-of-range / self-loop / bad arity stay symbolic
    CHECK_EQ("graph(2, list([0,2]))", "graph(2,[[0,2]])");
    CHECK_EQ("graph(2, list([1,1]))", "graph(2,[[1,1]])");
    CHECK_EQ("graph(2)", "graph(2)");

    const char* C5 =
        "graph(5, list([0,1],[1,2],[2,3],[3,4],[4,0]))";

    // ---- traversals ----
    CHECK_EQ(evalExpr(std::string("graphBfs(") + C5 + ")"), "[0,1,4,2,3]");
    CHECK_EQ(evalExpr(std::string("graphBfs(") + C5 + ", 2)"), "[2,1,3,0,4]");
    CHECK_EQ(evalExpr(std::string("graphDfs(") + C5 + ")"), "[0,1,2,3,4]");

    // ---- structure ----
    CHECK_EQ((std::string("graphComponents(") + C5 + ")"),
             "[[0,1,4,2,3]]");
    CHECK_EQ("graphComponents(graph(6, list([0,1],[2,3])))",
             "[[0,1],[2,3],[4],[5]]");
    CHECK_EQ(evalExpr(std::string("graphDegrees(") + C5 + ")"), "[2,2,2,2,2]");
    CHECK_EQ(evalExpr(std::string("graphIsTree(") + C5 + ")"), "0");
    CHECK_EQ("graphIsTree(graph(4, list([0,1],[1,2],[1,3])))", "1");
    // 4-cycle: connected, 4 edges > n-1 -> not a tree
    CHECK_EQ("graphIsTree(graph(4, list([0,1],[1,2],[2,3],[3,0])))", "0");

    // ---- shortest paths ----
    // weighted: 0-1 w3, 0-2 w1, 1-2 w7, 1-3 w5, 2-3 w2
    const char* W =
        "graph(4, list([0,1],[0,2],[1,2],[1,3],[2,3]), list(3,1,7,5,2))";
    CHECK_EQ((std::string("graphDijkstra(") + W + ", 0)"),
             "[0,3,1,3]");
    CHECK_EQ((std::string("graphFloyd(") + W + ")"),
             "matrix([0,3,1,3],[3,0,4,5],[1,4,0,2],[3,5,2,0])");
    CHECK_EQ(evalExpr(std::string("graphDiameter(") + W + ")"), "5");
    CHECK_EQ(evalExpr(std::string("graphDiameter(") + C5 + ")"), "2");
    CHECK_EQ("graphDiameter(graph(6, list([0,1],[2,3])))", "-1");

    // ---- spanning trees / MST ----
    CHECK_EQ(evalExpr(std::string("graphMstWeight(") + W + ")"), "6");
    CHECK_EQ((std::string("graphMst(") + W + ")"),
             "[[0,2],[2,3],[0,1]]");
    CHECK_EQ(evalExpr(std::string("graphMstWeight(") + C5 + ")"), "4");
    // Kirchhoff: cycle C_n has n spanning trees; K4 has 4^2 = 16
    CHECK_EQ(evalExpr(std::string("graphSpanTrees(") + C5 + ")"), "5");
    CHECK_EQ("graphSpanTrees(graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))",
             "16");
    CHECK_EQ("graphSpanTrees(graph(4, list([0,1],[1,2],[1,3])))", "1");
    // Matrix-tree holds for weighted multigraphs too: parallel edges add up
    CHECK_EQ("graphSpanTrees(graph(2, list([0,1],[0,1])))", "2");

    // ---- laplacian ----
    CHECK_EQ((std::string("laplacian(") + C5 + ")"),
             "matrix([2,-1,0,0,-1],[-1,2,-1,0,0],[0,-1,2,-1,0],"
             "[0,0,-1,2,-1],[-1,0,0,-1,2])");

    // ---- bipartite / coloring ----
    // C5 is odd: not bipartite
    CHECK_EQ(evalExpr(std::string("graphBipartite(") + C5 + ")"), "0");
    // even cycle: bipartite, BFS 2-coloring from 0
    CHECK_EQ("graphBipartite(graph(4, list([0,1],[1,2],[2,3],[3,0])))",
             "[0,1,0,1]");
    // star K1,3
    CHECK_EQ("graphBipartite(graph(4, list([0,1],[0,2],[0,3])))",
             "[0,1,1,1]");
    // greedy coloring of C5 (degree order 0,1,2,3,4)
    CHECK_EQ(evalExpr(std::string("graphColor(") + C5 + ")"), "[0,1,0,1,2]");
    // greedy coloring of a tree: degree order puts center 1 first
    CHECK_EQ("graphColor(graph(4, list([0,1],[1,2],[1,3])))", "[1,0,1,1]");
    // exact chromatic number
    CHECK_EQ(evalExpr(std::string("graphChromatic(") + C5 + ")"), "3");
    CHECK_EQ("graphChromatic(graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))",
             "4");  // K4
    CHECK_EQ("graphChromatic(graph(4, list([0,1],[1,2],[1,3])))", "2");
    CHECK_EQ("graphChromatic(graph(6, list([0,1],[2,3])))", "2");  // 2K2 + isolates
    // chromatic polynomial
    // C5: (k-1)^5 - (k-1) = k^5-5k^4+10k^3-10k^2+4k
    CHECK_EQ((std::string("graphChromPoly(") + C5 + ")"),
             "k^5-5*k^4+10*k^3-10*k^2+4*k");
    // K4: k(k-1)(k-2)(k-3)
    CHECK_EQ("graphChromPoly(graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))",
             "k^4-6*k^3+11*k^2-6*k");
    // tree on 4 vertices: k(k-1)^3
    CHECK_EQ("graphChromPoly(graph(4, list([0,1],[1,2],[1,3])))",
             "k^4-3*k^3+3*k^2-k");
    // edgeless graph on 3 vertices: k^3
    CHECK_EQ("graphChromPoly(graph(3, list()))", "k^3");

    // ---- edge coloring ----
    // triangle needs 3 colors (odd cycle)
    CHECK_EQ("graphEdgeColor(graph(3, list([0,1],[0,2],[1,2])))", "3");
    // K4: greedy achieves 3 (chromatic index of K4)
    CHECK_EQ("graphEdgeColor(graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))",
             "3");

    // ---- Euler circuit (Hierholzer) ----
    // C5 has an Euler circuit
    CHECK_EQ(evalExpr(std::string("graphEuler(") + C5 + ")"), "[0,1,2,3,4,0]");
    // a figure-eight: two triangles sharing a vertex
    CHECK_EQ("graphEuler(graph(5, list([0,1],[1,2],[2,0],[2,3],[3,4],[4,2])))",
             "[0,1,2,3,4,2,0]");
    // a path has two odd-degree ends: no Euler circuit
    CHECK_EQ("graphEuler(graph(3, list([0,1],[1,2])))", "0");

    // ---- topological order (Kahn) ----
    CHECK_EQ("graphTopo(graph(4, list([0,1],[0,2],[1,3],[2,3]), list(), 1))",
             "[0,1,2,3]");
    // a cycle has no topological order
    CHECK_EQ(evalExpr(std::string("graphTopo(") + C5 + ")"), "0");

    // ---- strongly connected components (Tarjan) ----
    CHECK_EQ(evalExpr(std::string("graphScc(") + C5 + ")"), "[0,0,0,0,0]");
    CHECK_EQ("graphScc(graph(4, list([0,1],[0,2],[1,3],[2,3]), list(), 1))",
             "[3,1,2,0]");
    // two disjoint triangles
    CHECK_EQ("graphScc(graph(6, list([0,1],[1,2],[2,0],[3,4],[4,5],[5,3])))",
             "[0,0,0,1,1,1]");

    // ---- transitive closure ----
    CHECK_EQ("graphClosure(graph(4, list([0,1],[0,2],[1,3],[2,3]), list(), 1))",
             "matrix([1,1,1,1],[0,1,0,1],[0,0,1,1],[0,0,0,1])");

    // ---- max flow / min cut ----
    // diamond: 0-1 (3), 0-2 (2), 1-3 (2), 2-3 (3)
    // max flow = min cut; the cut {0,1} | {2,3} has capacity 2+2 = 4
    CHECK_EQ("graphMaxFlow(graph(4, list([0,1],[0,2],[1,3],[2,3]), list(3,2,2,3)))",
             "4");
    // path 0-1-2 with weights 2 and 3: the bottleneck is 2

    // ---- maximum independent set / clique ----
    CHECK_EQ(evalExpr(std::string("graphMaxIndependent(") + C5 + ")"), "[0,2]");
    CHECK_EQ(evalExpr(std::string("graphMaxClique(") + C5 + ")"), "[0,1]");
    CHECK_EQ("graphMaxClique(graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))",
             "[0,1,2,3]");
    CHECK_EQ("graphMaxIndependent(graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))",
             "[0]");

    // ---- betweenness centrality ----
    // path 0-1-2: vertex 1 lies on every path
    CHECK_EQ("graphBetweenness(graph(3, list([0,1],[1,2])))", "[0,1,0]");
    CHECK_EQ((std::string("graphBetweenness(") + C5 + ")"),
             "[1,1,1,1,1]");

    // ---- isomorphism ----
    CHECK_EQ((std::string("graphIsomorphic(") + C5 + "," + C5 + ")"), "1");
    CHECK_EQ((std::string("graphIsomorphic(") + C5 +
              ",graph(4, list([0,1],[0,2],[0,3],[1,2],[1,3],[2,3])))"),
             "0");

    // ---- symbolic input stays ----
    CHECK_EQ("graphBfs(matrix([x,2],[3,4]))", "graphBfs(matrix([x,2],[3,4]))");
    CHECK_EQ("det(graph(2, list([0,1])))", "-1");  // graph feeds other matrix ops

    if (g_fail == 0)
        std::cout << "test_graph: all passed\n";
    else
        std::cout << "test_graph: " << g_fail << " failure(s)\n";
    return g_fail == 0 ? 0 : 1;
}
