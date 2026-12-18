/** @file /src/graph.cpp
 *  @brief Graph theory on adjacency matrices for the CAS module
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
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <queue>
#include <string>
#include <vector>

#include "cas/graph.hpp"
#include "cas/matrix.hpp"
#include "cas/poly.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

constexpr size_t kMaxGraphN = 64;   // MCU guard: adjacency fits local work
constexpr size_t kMaxChromEdges = 16;  // 2^16 subsets in the chromatic poly

bool isListN(const Exptree* e) {
    return e && e->t == Exptree::T::Func && e->var == op::LIST;
}

const Rational* elemVal(const Exptree* e) {
    return (e && e->t == Exptree::T::Num) ? &e->num : nullptr;
}

/// dense rational view of a square matrix; false when symbolic or non-square
bool denseAdj(const Exptree* m, std::vector<std::vector<Rational>>& out) {
    if (!isMatrixNode(m)) return false;
    size_t n = matRows(m);
    if (n == 0 || n != matCols(m) || n > kMaxGraphN) return false;
    out.assign(n, std::vector<Rational>(n));
    for (size_t i = 0; i < n; ++i) {
        const Exptree* row = m->child[i];
        if (row->child.size() != n) return false;
        for (size_t j = 0; j < n; ++j) {
            const Rational* v = elemVal(row->child[j]);
            if (!v) return false;
            out[i][j] = *v;
        }
    }
    return true;
}

Rational infRat() {
    Rational w;
    w.num.setInf();
    return w;
}

// ---------------------------------------------------------------- builders

Exptree* buildNumMatrixL(const std::vector<std::vector<Rational>>& a) {
    std::vector<Exptree*> rows;
    for (const auto& r : a) {
        std::vector<Exptree*> elems;
        for (const Rational& v : r) elems.push_back(mkNum(v));
        rows.push_back(mkFuncVec(op::LIST, std::move(elems)));
    }
    return mkFuncVec(op::MATRIX, std::move(rows));
}

Exptree* buildNumListL(const std::vector<Rational>& a) {
    std::vector<Exptree*> elems;
    for (const Rational& v : a) elems.push_back(mkNum(v));
    return mkFuncVec(op::LIST, std::move(elems));
}

Exptree* buildIntList(const std::vector<int64_t>& a) {
    std::vector<Exptree*> elems;
    for (int64_t v : a) elems.push_back(mkNum(v));
    return mkFuncVec(op::LIST, std::move(elems));
}

Exptree* buildListList(const std::vector<std::vector<int64_t>>& a) {
    std::vector<Exptree*> elems;
    for (const auto& r : a) elems.push_back(buildIntList(r));
    return mkFuncVec(op::LIST, std::move(elems));
}

// ---------------------------------------------------------------- structure

struct Edge {
    size_t u, v;
    Rational w;
};

/// undirected edge list from the strict upper triangle; w = A[u][v] (or A[v][u])
std::vector<Edge> upperEdges(const std::vector<std::vector<Rational>>& A) {
    std::vector<Edge> es;
    size_t n = A.size();
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j) {
            Rational w = A[i][j];
            if (w.isZero()) w = A[j][i];
            if (!w.isZero()) es.push_back({i, j, w});
        }
    return es;
}

/// neighbour lists; undirected when the matrix is symmetric, directed
/// (row -> column) when it is not
std::vector<std::vector<size_t>> adjLists(const std::vector<std::vector<Rational>>& A) {
    size_t n = A.size();
    bool symmetric = true;
    for (size_t i = 0; i < n && symmetric; ++i)
        for (size_t j = 0; j < n; ++j)
            if (!A[i][j].isZero() != !A[j][i].isZero()) {
                symmetric = false;
                break;
            }
    std::vector<std::vector<size_t>> g(n);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            bool edge = symmetric ? (!A[i][j].isZero() || !A[j][i].isZero())
                                  : !A[i][j].isZero();
            if (edge) g[i].push_back(j);
        }
    return g;
}

/// BFS visit order from s; isolated/unreached vertices are skipped
std::vector<int64_t> bfsOrder(const std::vector<std::vector<size_t>>& g, size_t s) {
    std::vector<int64_t> order;
    std::vector<char> seen(g.size(), 0);
    std::queue<size_t> q;
    seen[s] = 1;
    q.push(s);
    while (!q.empty()) {
        size_t u = q.front();
        q.pop();
        order.push_back((int64_t)u);
        for (size_t v : g[u])
            if (!seen[v]) {
                seen[v] = 1;
                q.push(v);
            }
    }
    return order;
}

/// iterative DFS (stack, neighbors pushed in reverse so ascending order pops)
std::vector<int64_t> dfsOrder(const std::vector<std::vector<size_t>>& g, size_t s) {
    std::vector<int64_t> order;
    std::vector<char> seen(g.size(), 0);
    std::vector<size_t> stack = {s};
    while (!stack.empty()) {
        size_t u = stack.back();
        stack.pop_back();
        if (seen[u]) continue;
        seen[u] = 1;
        order.push_back((int64_t)u);
        for (auto it = g[u].rbegin(); it != g[u].rend(); ++it)
            if (!seen[*it]) stack.push_back(*it);
    }
    return order;
}

std::vector<std::vector<int64_t>> allComponents(const std::vector<std::vector<size_t>>& g) {
    std::vector<std::vector<int64_t>> comps;
    std::vector<char> seen(g.size(), 0);
    for (size_t s = 0; s < g.size(); ++s) {
        if (seen[s]) continue;
        comps.push_back(bfsOrder(g, s));
        for (int64_t v : comps.back()) seen[(size_t)v] = 1;
    }
    return comps;
}

/// Dijkstra from s; unreachable vertices keep the inf marker
std::vector<Rational> dijkstra(const std::vector<std::vector<Rational>>& A, size_t s) {
    size_t n = A.size();
    std::vector<Rational> dist(n, infRat());
    std::vector<char> done(n, 0);
    dist[s] = Rational(0);
    for (size_t it = 0; it < n; ++it) {
        size_t u = n;
        for (size_t i = 0; i < n; ++i)
            if (!done[i] && !dist[i].num.isInf() && (u == n || dist[i] < dist[u])) u = i;
        if (u == n) break;
        done[u] = 1;
        for (size_t v = 0; v < n; ++v) {
            Rational w = A[u][v];
            if (w.isZero()) w = A[v][u];
            if (w.isZero() || w.isNeg()) continue;
            Rational cand = dist[u] + w;
            if (dist[v].num.isInf() || cand < dist[v]) dist[v] = cand;
        }
    }
    return dist;
}

/// Floyd-Warshall: distances plus reachability (inf stays when unreachable)
void floydAll(std::vector<std::vector<Rational>>& d, std::vector<std::vector<char>>& reach) {
    size_t n = d.size();
    for (size_t k = 0; k < n; ++k)
        for (size_t i = 0; i < n; ++i) {
            if (!reach[i][k]) continue;
            for (size_t j = 0; j < n; ++j) {
                if (!reach[k][j]) continue;
                Rational cand = d[i][k] + d[k][j];
                if (!reach[i][j] || cand < d[i][j]) {
                    d[i][j] = cand;
                    reach[i][j] = 1;
                }
            }
        }
}

/// exact determinant via fraction-free Bareiss (square rational matrix)
Rational bareissDetG(std::vector<std::vector<Rational>> a) {
    size_t n = a.size();
    if (n == 0) return Rational(1);
    bool swapped = false;
    Rational prev(1);
    for (size_t k = 0; k < n; ++k) {
        // pivot search (row swap flips the sign)
        size_t p = k;
        while (p < n && a[p][k].isZero()) ++p;
        if (p == n) return Rational(0);
        if (p != k) {
            std::swap(a[p], a[k]);
            swapped = !swapped;
        }
        for (size_t i = k + 1; i < n; ++i)
            for (size_t j = k + 1; j < n; ++j)
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) / prev;
        prev = a[k][k];
    }
    Rational det = a[n - 1][n - 1];  // Bareiss: the final pivot IS the det
    return swapped ? -det : det;
}

/// weighted Laplacian L = D - A (D[i][i] = weighted degree)
std::vector<std::vector<Rational>> laplacianOf(const std::vector<std::vector<Rational>>& A) {
    size_t n = A.size();
    std::vector<std::vector<Rational>> L(n, std::vector<Rational>(n, Rational(0)));
    for (size_t i = 0; i < n; ++i) {
        Rational deg(0);
        for (size_t j = 0; j < n; ++j) {
            Rational w = A[i][j];
            if (w.isZero()) w = A[j][i];
            if (!w.isZero()) {
                L[i][j] = L[i][j] - w;
                deg = deg + w;
            }
        }
        L[i][i] = deg;
    }
    return L;
}

/// Kruskal forest: union-find over vertices, edges sorted by weight
std::vector<Edge> kruskal(const std::vector<Edge>& es, size_t n) {
    std::vector<Edge> sorted = es;
    std::sort(sorted.begin(), sorted.end(),
              [](const Edge& a, const Edge& b) { return a.w < b.w; });
    std::vector<size_t> parent(n);
    for (size_t i = 0; i < n; ++i) parent[i] = i;
    auto find = [&](size_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    std::vector<Edge> out;
    for (const Edge& e : sorted) {
        size_t ru = find(e.u), rv = find(e.v);
        if (ru != rv) {
            parent[ru] = rv;
            out.push_back(e);
        }
    }
    return out;
}

/// 2-coloring by BFS; empty when not bipartite
std::vector<int64_t> bipartition(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    std::vector<int64_t> color(n, -1);
    for (size_t s = 0; s < n; ++s) {
        if (color[s] != -1) continue;
        color[s] = 0;
        std::queue<size_t> q;
        q.push(s);
        while (!q.empty()) {
            size_t u = q.front();
            q.pop();
            for (size_t v : g[u]) {
                if (color[v] == -1) {
                    color[v] = 1 - color[u];
                    q.push(v);
                } else if (color[v] == color[u]) {
                    return {};
                }
            }
        }
    }
    return color;
}

/// degree-descending vertex order (ties by index)
std::vector<size_t> degreeOrder(const std::vector<std::vector<size_t>>& g) {
    std::vector<size_t> order(g.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (g[a].size() != g[b].size()) return g[a].size() > g[b].size();
        return a < b;
    });
    return order;
}

/// greedy vertex coloring in the given order; colors 0..k-1
std::vector<int64_t> greedyColor(const std::vector<std::vector<size_t>>& g,
                                 const std::vector<size_t>& order) {
    std::vector<int64_t> color(g.size(), -1);
    for (size_t u : order) {
        std::vector<char> used(g.size() + 1, 0);
        for (size_t v : g[u])
            if (color[v] >= 0 && (size_t)color[v] <= g.size()) used[(size_t)color[v]] = 1;
        int64_t c = 0;
        while (used[(size_t)c]) ++c;
        color[u] = c;
    }
    return color;
}

/// try to extend a partial k-coloring over the fixed vertex order
bool tryKColor(const std::vector<std::vector<size_t>>& g,
               const std::vector<size_t>& order, size_t idx,
               std::vector<int64_t>& color, int64_t k, int64_t maxUsed) {
    if (idx == order.size()) return true;
    size_t u = order[idx];
    int64_t limit = (maxUsed + 1 < k) ? maxUsed + 1 : k - 1;  // symmetry breaking
    for (int64_t c = 0; c <= limit; ++c) {
        bool ok = true;
        for (size_t v : g[u])
            if (color[v] == c) {
                ok = false;
                break;
            }
        if (!ok) continue;
        color[u] = c;
        int64_t newMax = (c > maxUsed) ? c : maxUsed;
        if (tryKColor(g, order, idx + 1, color, k, newMax)) return true;
        color[u] = -1;
    }
    return false;
}

/// exact chromatic number: smallest k admitting a proper k-coloring
int64_t exactChromatic(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    if (n == 0) return 0;
    std::vector<size_t> order = degreeOrder(g);
    for (int64_t k = 1; k <= (int64_t)n; ++k) {
        std::vector<int64_t> color(n, -1);
        if (tryKColor(g, order, 0, color, k, -1)) return k;
    }
    return (int64_t)n;
}

/// chromatic polynomial coefficients via Whitney's subset expansion:
/// P(k) = sum_{S subseteq E} (-1)^|S| k^{c(S)}
bool chromPolyCoeffs(const std::vector<Edge>& es, size_t n, std::vector<Rational>& out) {
    if (es.size() > kMaxChromEdges) return false;
    out.assign(n + 1, Rational(0));
    size_t m = es.size();
    for (size_t mask = 0; mask < ((size_t)1 << m); ++mask) {
        std::vector<size_t> parent(n);
        for (size_t i = 0; i < n; ++i) parent[i] = i;
        auto find = [&](size_t x) {
            while (parent[x] != x) {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            return x;
        };
        size_t cnt = 0;
        for (size_t b = 0; b < m; ++b)
            if (mask & ((size_t)1 << b)) {
                size_t ru = find(es[b].u), rv = find(es[b].v);
                if (ru != rv) {
                    parent[ru] = rv;
                    ++cnt;
                }
            }
        size_t comps = n - cnt;
        size_t bits = 0;
        for (size_t b = 0; b < m; ++b)
            if (mask & ((size_t)1 << b)) ++bits;
        Rational term((bits & 1) ? -1 : 1);
        if (comps <= n) out[comps] = out[comps] + term;
    }
    return true;
}

/// greedy edge coloring: smallest color unused at either endpoint
int64_t edgeColorCount(const std::vector<Edge>& es, size_t n) {
    std::vector<uint64_t> used(n, 0);  // bitmask of colors per vertex
    int64_t maxc = 0;
    for (const Edge& e : es) {
        uint64_t avail = ~(used[e.u] | used[e.v]);
        if (avail == 0) {
            // beyond 64 colors cannot happen under the n <= 64 guard
            ++maxc;
            continue;
        }
        int64_t c = 0;
        while (!(avail & ((uint64_t)1 << c))) ++c;
        used[e.u] |= (uint64_t)1 << c;
        used[e.v] |= (uint64_t)1 << c;
        if (c + 1 > maxc) maxc = c + 1;
    }
    return maxc;
}

// ---------------------------------------------------------------------------
// matrix-native algorithms (no syntax-tree nodes involved)
// ---------------------------------------------------------------------------

/// Euler circuit/path via Hierholzer's algorithm on the undirected graph.
/// Returns the vertex sequence; empty when no Euler circuit exists.
std::vector<int64_t> eulerCircuit(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    // degree check: all vertices must have even degree for a circuit
    for (size_t i = 0; i < n; ++i)
        if (g[i].size() % 2 != 0) return {};
    // multi-graph edge counts per unordered pair
    std::vector<std::vector<int64_t>> cnt(n, std::vector<int64_t>(n, 0));
    for (size_t i = 0; i < n; ++i)
        for (size_t j : g[i]) {
            if (j == i) continue;
            if (j > i) cnt[i][j]++;  // count each undirected edge once
        }
    std::vector<size_t> stack;
    std::vector<int64_t> circuit;
    stack.push_back(0);
    while (!stack.empty()) {
        size_t u = stack.back();
        size_t v = n;
        for (size_t j = 0; j < n; ++j) {
            int64_t c = (j > u) ? cnt[u][j] : cnt[j][u];
            if (c > 0) {
                v = j;
                break;
            }
        }
        if (v == n) {
            circuit.push_back((int64_t)u);
            stack.pop_back();
        } else {
            if (v > u) cnt[u][v]--;
            else cnt[v][u]--;
            stack.push_back(v);
        }
    }
    // Hierholzer emits the walk; every vertex must appear at least once
    // (the start vertex appears at both ends, articulation points repeat)
    std::vector<char> visited(n, 0);
    for (int64_t v : circuit) visited[(size_t)v] = 1;
    for (size_t i = 0; i < n; ++i)
        if (!visited[i]) return {};  // some vertex is not on the circuit
    std::reverse(circuit.begin(), circuit.end());
    return circuit;
}

/// topological order of a DAG (Kahn's algorithm); empty when a cycle exists
std::vector<int64_t> topoOrder(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    std::vector<size_t> indeg(n, 0);
    for (size_t i = 0; i < n; ++i)
        for (size_t j : g[i]) indeg[j]++;
    // ready list kept sorted for a deterministic order
    std::vector<size_t> ready;
    for (size_t i = 0; i < n; ++i)
        if (indeg[i] == 0) ready.push_back(i);
    std::vector<int64_t> out;
    while (!ready.empty()) {
        size_t u = ready.front();
        ready.erase(ready.begin());
        out.push_back((int64_t)u);
        for (size_t v : g[u]) {
            if (--indeg[v] == 0) {
                // keep the ready list sorted
                auto it = ready.begin();
                while (it != ready.end() && *it < v) ++it;
                ready.insert(it, v);
            }
        }
    }
    if (out.size() != n) return {};  // cycle
    return out;
}

/// strongly connected components (Tarjan); returns component ids
std::vector<int64_t> sccComponents(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    std::vector<int64_t> comp(n, -1);
    const size_t kUnvisited = (size_t)-1;
    std::vector<size_t> index(n, kUnvisited);
    std::vector<size_t> low(n, 0);
    std::vector<char> onStack(n, 0);
    std::vector<size_t> stk;
    size_t counter = 0;
    int64_t compCount = 0;
    // recursive Tarjan: depth is bounded by the vertex count (<= 64)
    std::function<void(size_t)> strong = [&](size_t v) {
        index[v] = low[v] = counter++;
        stk.push_back(v);
        onStack[v] = 1;
        for (size_t w : g[v]) {
            if (index[w] == kUnvisited) {
                strong(w);
                if (low[w] < low[v]) low[v] = low[w];
            } else if (onStack[w]) {
                if (index[w] < low[v]) low[v] = index[w];
            }
        }
        if (low[v] == index[v]) {
            while (true) {
                size_t w = stk.back();
                stk.pop_back();
                onStack[w] = 0;
                comp[w] = compCount;
                if (w == v) break;
            }
            ++compCount;
        }
    };
    for (size_t i = 0; i < n; ++i)
        if (index[i] == kUnvisited) strong(i);
    return comp;
}

/// transitive closure (Floyd-Warshall over the boolean adjacency)
std::vector<std::vector<char>> transitiveClosure(
    const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    std::vector<std::vector<char>> reach(n, std::vector<char>(n, 0));
    for (size_t i = 0; i < n; ++i) {
        reach[i][i] = 1;
        for (size_t j : g[i]) reach[i][j] = 1;
    }
    for (size_t k = 0; k < n; ++k)
        for (size_t i = 0; i < n; ++i)
            if (reach[i][k])
                for (size_t j = 0; j < n; ++j)
                    if (reach[k][j]) reach[i][j] = 1;
    return reach;
}

/// maximum flow (Edmonds-Karp) and the corresponding minimum cut
/// returns the flow value; cutSide marks the vertices on the source side
int64_t maxFlowMinCut(const std::vector<std::vector<Rational>>& A, size_t s,
                      size_t t, std::vector<char>& cutSide) {
    size_t n = A.size();
    // residual capacities (rational, exact)
    std::vector<std::vector<Rational>> cap(n, std::vector<Rational>(n, Rational(0)));
    bool symmetric = true;
    for (size_t i = 0; i < n && symmetric; ++i)
        for (size_t j = 0; j < n; ++j)
            if (!A[i][j].isZero() != !A[j][i].isZero()) { symmetric = false; break; }
    // an undirected edge of weight w behaves like two directed edges of
    // capacity w (one per direction); a symmetric matrix stores the weight
    // twice, so take it once
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            if (A[i][j].isZero() || A[i][j].isNeg()) continue;
            if (symmetric) {
                if (i <= j) cap[i][j] = A[i][j];
            } else {
                cap[i][j] = A[i][j];
            }
        }
    if (symmetric) {
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                if (i != j && !A[i][j].isZero() && !A[i][j].isNeg()) cap[j][i] = A[i][j];
    }
    Rational total(0);
    while (true) {
        // BFS for an augmenting path
        std::vector<size_t> parent(n, n);
        std::vector<char> seen(n, 0);
        std::queue<size_t> q;
        seen[s] = 1;
        q.push(s);
        while (!q.empty() && !seen[t]) {
            size_t u = q.front();
            q.pop();
            for (size_t v = 0; v < n; ++v) {
                if (seen[v] || cap[u][v].isZero()) continue;
                seen[v] = 1;
                parent[v] = u;
                q.push(v);
            }
        }
        if (!seen[t]) break;  // no augmenting path
        // bottleneck
        Rational bottleneck;
        {
            bool first = true;
            for (size_t v = t; v != s; v = parent[v]) {
                Rational c = cap[parent[v]][v];
                if (first || c < bottleneck) {
                    bottleneck = c;
                    first = false;
                }
            }
        }
        // augment
        for (size_t v = t; v != s; v = parent[v]) {
            size_t u = parent[v];
            cap[u][v] = cap[u][v] - bottleneck;
            cap[v][u] = cap[v][u] + bottleneck;
        }
        total = total + bottleneck;
    }
    // residual reachability from s gives the minimum cut side
    cutSide.assign(n, 0);
    std::queue<size_t> q;
    cutSide[s] = 1;
    q.push(s);
    while (!q.empty()) {
        size_t u = q.front();
        q.pop();
        for (size_t v = 0; v < n; ++v)
            if (!cutSide[v] && !cap[u][v].isZero()) {
                cutSide[v] = 1;
                q.push(v);
            }
    }
    return total.num.toInt64();
}

/// maximum independent set (greedy from the highest degree, then local
/// improvement); exact for the small graphs a calculator handles
std::vector<int64_t> maxIndependentSet(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    if (n == 0) return {};
    if (n > 24) return {};
    // start with the minimum-degree vertices (classic maximal-independent-set
    // heuristic), then improve by swapping
    std::vector<size_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](size_t a, size_t b) { return g[a].size() < g[b].size(); });
    std::vector<char> inSet(n, 0);
    for (size_t v : order) {
        bool ok = true;
        for (size_t w : g[v])
            if (inSet[w]) {
                ok = false;
                break;
            }
        if (ok) inSet[v] = 1;
    }
    // local search: try to add a missing vertex by dropping conflicting ones;
    // a swap is accepted only when it grows the set, which guarantees that
    // the loop terminates
    bool improved = true;
    while (improved) {
        improved = false;
        for (size_t v = 0; v < n; ++v) {
            if (inSet[v]) continue;
            std::vector<size_t> conflicts;
            for (size_t w : g[v])
                if (inSet[w]) conflicts.push_back(w);
            size_t currentSize = 0;
            for (size_t i = 0; i < n; ++i)
                if (inSet[i]) ++currentSize;
            if (conflicts.size() + 1 < currentSize) {  // strictly larger
                for (size_t w : conflicts) inSet[w] = 0;
                inSet[v] = 1;
                improved = true;
            }
        }
    }
    std::vector<int64_t> out;
    for (size_t i = 0; i < n; ++i)
        if (inSet[i]) out.push_back((int64_t)i);
    return out;
}

/// maximum clique (greedy from the highest degree, then local improvement)
std::vector<int64_t> maxClique(const std::vector<std::vector<size_t>>& g) {
    size_t n = g.size();
    if (n == 0) return {};
    if (n > 24) return {};
    // greedy: repeatedly take the vertex adjacent to every clique member
    std::vector<size_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](size_t a, size_t b) { return g[a].size() > g[b].size(); });
    std::vector<char> inSet(n, 0);
    std::vector<size_t> clique;
    std::vector<char> cand(n, 1);
    for (size_t v : order) {
        if (!cand[v]) continue;
        // v must be adjacent to every current clique member
        bool ok = true;
        for (size_t u : clique) {
            bool adjacent = false;
            for (size_t w : g[v])
                if (w == u) adjacent = true;
            if (!adjacent) {
                ok = false;
                break;
            }
        }
        if (!ok) continue;
        clique.push_back(v);
        inSet[v] = 1;
        // a candidate must be adjacent to v as well
        for (size_t w = 0; w < n; ++w) {
            if (!cand[w] || w == v) continue;
            bool adjacent = false;
            for (size_t u : g[v])
                if (u == w) adjacent = true;
            if (!adjacent) cand[w] = 0;
        }
    }
    // local search: try to add a vertex by dropping the conflicting ones
    // (the new vertex must be adjacent to every remaining member)
    bool improved = true;
    while (improved) {
        improved = false;
        for (size_t v = 0; v < n; ++v) {
            if (inSet[v]) continue;
            std::vector<size_t> conflicts;
            for (size_t w = 0; w < n; ++w) {
                if (!inSet[w]) continue;
                bool adjacent = false;
                for (size_t x : g[v])
                    if (x == w) adjacent = true;
                if (!adjacent) conflicts.push_back(w);
            }
            if (conflicts.size() + 1 < clique.size()) {
                for (size_t w : conflicts) inSet[w] = 0;
                inSet[v] = 1;
                clique.push_back(v);
                improved = true;
            }
        }
    }
    std::vector<int64_t> out;
    for (size_t i = 0; i < n; ++i)
        if (inSet[i]) out.push_back((int64_t)i);
    std::sort(out.begin(), out.end());
    return out;
}

/// betweenness centrality (Brandes, unweighted)
std::vector<Rational> betweenness(const std::vector<std::vector<size_t>>& g,
                                   const std::vector<std::vector<Rational>>& A) {
    size_t n = g.size();
    std::vector<Rational> bc(n, Rational(0));
    for (size_t s = 0; s < n; ++s) {
        std::vector<std::vector<size_t>> pred(n);
        std::vector<Rational> sigma(n, Rational(0));
        std::vector<int64_t> dist(n, -1);
        std::vector<size_t> order;
        sigma[s] = Rational(1);
        dist[s] = 0;
        std::queue<size_t> q;
        q.push(s);
        while (!q.empty()) {
            size_t v = q.front();
            q.pop();
            order.push_back(v);
            for (size_t w : g[v]) {
                if (dist[w] < 0) {
                    dist[w] = dist[v] + 1;
                    q.push(w);
                }
                if (dist[w] == dist[v] + 1) {
                    sigma[w] = sigma[w] + sigma[v];
                    pred[w].push_back(v);
                }
            }
        }
        std::vector<Rational> delta(n, Rational(0));
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            size_t w = *it;
            for (size_t v : pred[w]) delta[v] = delta[v] + (sigma[v] / sigma[w]) * (Rational(1) + delta[w]);
            if (w != s) bc[w] = bc[w] + delta[w];
        }
    }
    // in an undirected graph every pair is counted from both directions
    bool symmetric = true;
    for (size_t i = 0; i < n && symmetric; ++i)
        for (size_t j = 0; j < n; ++j)
            if (!A[i][j].isZero() != !A[j][i].isZero()) { symmetric = false; break; }
    if (symmetric)
        for (size_t i = 0; i < n; ++i) bc[i] = bc[i] / Rational(2);
    return bc;
}

/// graph isomorphism by brute force over vertex permutations (n <= 8)
bool isomorphic(const std::vector<std::vector<Rational>>& A,
                const std::vector<std::vector<Rational>>& B) {
    size_t n = A.size();
    if (n != B.size()) return false;
    if (n > 8) return false;
    // degree sequence must match
    for (size_t i = 0; i < n; ++i) {
        size_t da = 0, db = 0;
        for (size_t j = 0; j < n; ++j) {
            if (!A[i][j].isZero() || !A[j][i].isZero()) ++da;
            if (!B[i][j].isZero() || !B[j][i].isZero()) ++db;
        }
        if (da != db) return false;
    }
    std::vector<size_t> perm(n);
    for (size_t i = 0; i < n; ++i) perm[i] = i;
    std::vector<size_t> used(n, 0);
    std::function<bool(size_t)> rec = [&](size_t depth) -> bool {
        if (depth == n) {
            for (size_t i = 0; i < n; ++i)
                for (size_t j = i + 1; j < n; ++j) {
                    bool ai = !A[i][j].isZero() || !A[j][i].isZero();
                    bool bi = !B[perm[i]][perm[j]].isZero() || !B[perm[j]][perm[i]].isZero();
                    if (ai != bi) return false;
                }
            return true;
        }
        for (size_t v = 0; v < n; ++v) {
            if (used[v]) continue;
            used[v] = 1;
            perm[depth] = v;
            if (rec(depth + 1)) {
                used[v] = 0;
                return true;
            }
            used[v] = 0;
        }
        return false;
    };
    return rec(0);
}


} // namespace

Exptree* simplifyGraphFunc(const std::string& f, const std::vector<Exptree*>& args) {
    // ---- graph(n, edgeList, weightList?) -> adjacency matrix
    if (f == op::GRAPH) {
        // graph(n, edges[, weights[, directed]])
        if (args.size() < 2 || args.size() > 4) return nullptr;
        if (!isNum(args[0]) || !args[0]->num.isInt() || args[0]->num.isNeg() ||
            !args[0]->num.den.isOne())
            return nullptr;
        int64_t nI = args[0]->num.num.toInt64();
        if (nI < 0 || (size_t)nI > kMaxGraphN) return nullptr;
        size_t n = (size_t)nI;
        if (!isListN(args[1])) return nullptr;
        const std::vector<Exptree*>& edges = args[1]->child;
        std::vector<std::pair<size_t, size_t>> idx;
        std::vector<Rational> ws;
        for (const Exptree* e : edges) {
            if (!isListN(e) || e->child.size() != 2) return nullptr;
            const Rational* a = elemVal(e->child[0]);
            const Rational* b = elemVal(e->child[1]);
            if (!a || !b || !a->isInt() || !b->isInt()) return nullptr;
            int64_t u = a->num.toInt64(), v = b->num.toInt64();
            if (u < 0 || v < 0 || (size_t)u >= n || (size_t)v >= n || u == v) return nullptr;
            idx.push_back({(size_t)u, (size_t)v});
            ws.push_back(Rational(1));
        }
        if (args.size() == 3) {
            if (!isListN(args[2]) || args[2]->child.size() != edges.size()) return nullptr;
            for (size_t i = 0; i < edges.size(); ++i) {
                const Rational* w = elemVal(args[2]->child[i]);
                if (!w || w->isNeg()) return nullptr;
                ws[i] = *w;
            }
        }
        bool directed = false;
        if (args.size() == 4) {
            if (!isNum(args[3]) || !args[3]->num.isInt()) return nullptr;
            directed = args[3]->num.sgn() != 0;
        }
        // validated: build and consume
        std::vector<std::vector<Rational>> A(n, std::vector<Rational>(n, Rational(0)));
        for (size_t i = 0; i < idx.size(); ++i) {
            // duplicate edges accumulate: parallel edges act as edge multiplicity
            A[idx[i].first][idx[i].second] = A[idx[i].first][idx[i].second] + ws[i];
            if (!directed)
                A[idx[i].second][idx[i].first] = A[idx[i].second][idx[i].first] + ws[i];
        }
        for (Exptree* a : args) freeTree(a);
        return buildNumMatrixL(A);
    }

    // ---- single-argument graph predicates/transforms on a matrix
    if (args.size() == 1) {
        std::vector<std::vector<Rational>> A;
        if (!denseAdj(args[0], A)) return nullptr;  // symbolic stays

        // traversals / single-source shortest paths with the default source 0
        if (f == op::GRAPHBFS || f == op::GRAPHDFS || f == op::GRAPHDIJKSTRA) {
            Exptree* r = nullptr;
            if (f == op::GRAPHBFS) r = buildIntList(bfsOrder(adjLists(A), 0));
            else if (f == op::GRAPHDFS) r = buildIntList(dfsOrder(adjLists(A), 0));
            else r = buildNumListL(dijkstra(A, 0));
            freeTree(args[0]);
            return r;
        }

        if (f == op::GRAPHCOMPONENTS) {
            auto comps = allComponents(adjLists(A));
            std::vector<std::vector<int64_t>> out;
            for (auto& c : comps) out.push_back(c);
            freeTree(args[0]);
            return buildListList(out);
        }
        if (f == op::GRAPHDEGREES) {
            auto g = adjLists(A);
            std::vector<Rational> deg;
            for (auto& nb : g) deg.push_back(Rational((int64_t)nb.size()));
            freeTree(args[0]);
            return buildNumListL(deg);
        }
        if (f == op::GRAPHFLOYD) {
            size_t n = A.size();
            std::vector<std::vector<Rational>> d(n, std::vector<Rational>(n, infRat()));
            std::vector<std::vector<char>> reach(n, std::vector<char>(n, 0));
            for (size_t i = 0; i < n; ++i) {
                d[i][i] = Rational(0);
                reach[i][i] = 1;
                for (size_t j = 0; j < n; ++j) {
                    Rational w = A[i][j];
                    if (w.isZero()) w = A[j][i];
                    if (!w.isZero() && !w.isNeg()) {
                        d[i][j] = w;
                        reach[i][j] = 1;
                    }
                }
            }
            floydAll(d, reach);
            freeTree(args[0]);
            return buildNumMatrixL(d);
        }
        if (f == op::GRAPHDIAMETER) {
            if (allComponents(adjLists(A)).size() > 1) {
                freeTree(args[0]);
                return mkNum(Rational(-1));  // disconnected
            }
            size_t n = A.size();
            std::vector<std::vector<Rational>> d(n, std::vector<Rational>(n, infRat()));
            std::vector<std::vector<char>> reach(n, std::vector<char>(n, 0));
            for (size_t i = 0; i < n; ++i) {
                d[i][i] = Rational(0);
                reach[i][i] = 1;
                for (size_t j = 0; j < n; ++j) {
                    Rational w = A[i][j];
                    if (w.isZero()) w = A[j][i];
                    if (!w.isZero() && !w.isNeg()) {
                        d[i][j] = w;
                        reach[i][j] = 1;
                    }
                }
            }
            floydAll(d, reach);
            Rational best(-1);
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j)
                    if (reach[i][j] && d[i][j] > best) best = d[i][j];
            freeTree(args[0]);
            return mkNum(best);
        }
        if (f == op::GRAPHMST) {
            auto forest = kruskal(upperEdges(A), A.size());
            std::vector<std::vector<int64_t>> out;
            for (const Edge& e : forest) out.push_back({(int64_t)e.u, (int64_t)e.v});
            freeTree(args[0]);
            return buildListList(out);
        }
        if (f == op::GRAPHMSTWEIGHT) {
            auto forest = kruskal(upperEdges(A), A.size());
            Rational total(0);
            for (const Edge& e : forest) total = total + e.w;
            freeTree(args[0]);
            return mkNum(total);
        }
        if (f == op::GRAPHSPANTREES) {
            // Kirchhoff: any cofactor of the Laplacian
            std::vector<std::vector<Rational>> L = laplacianOf(A);
            size_t n = L.size();
            if (n <= 1) {
                freeTree(args[0]);
                return mkNum(Rational(1));
            }
            L.pop_back();
            for (auto& r : L) r.pop_back();
            freeTree(args[0]);
            Rational det = bareissDetG(L);
            if (det.isNeg()) det = -det;
            return mkNum(det);
        }
        if (f == op::LAPLACIAN) {
            std::vector<std::vector<Rational>> L = laplacianOf(A);
            freeTree(args[0]);
            return buildNumMatrixL(L);
        }
        if (f == op::GRAPHISTREE) {
            auto g = adjLists(A);
            size_t n = g.size();
            size_t m = 0;
            for (auto& nb : g) m += nb.size();
            m /= 2;
            auto comps = allComponents(g);
            bool tree = comps.size() == 1 && m == n - 1;
            freeTree(args[0]);
            return mkNum(tree ? Rational(1) : Rational(0));
        }
        if (f == op::GRAPHBIPARTITE) {
            auto colors = bipartition(adjLists(A));
            freeTree(args[0]);
            if (colors.empty()) return mkNum(Rational(0));
            return buildIntList(colors);
        }
        if (f == op::GRAPHCOLOR) {
            auto g = adjLists(A);
            auto colors = greedyColor(g, degreeOrder(g));
            freeTree(args[0]);
            return buildIntList(colors);
        }
        if (f == op::GRAPHCHROMATIC) {
            if (A.size() > 24) return nullptr;  // backtracking guard
            auto g = adjLists(A);
            int64_t chi = exactChromatic(g);
            freeTree(args[0]);
            return mkNum(Rational(chi));
        }
        if (f == op::GRAPHCHROMPOLY) {
            std::vector<Edge> es = upperEdges(A);
            std::vector<Rational> coeffs;
            if (!chromPolyCoeffs(es, A.size(), coeffs)) return nullptr;
            freeTree(args[0]);
            Poly p;
            p.a = coeffs;
            p.trim();
            return simplify(fromPoly(p, "k"));
        }
        if (f == op::GRAPHEULER) {
            auto circuit = eulerCircuit(adjLists(A));
            freeTree(args[0]);
            if (circuit.empty()) return mkNum(Rational(0));
            return buildIntList(circuit);
        }
        if (f == op::GRAPHTOPO) {
            auto ord = topoOrder(adjLists(A));
            freeTree(args[0]);
            if (ord.empty()) return mkNum(Rational(0));  // cycle: no order
            return buildIntList(ord);
        }
        if (f == op::GRAPHSCC) {
            auto comp = sccComponents(adjLists(A));
            std::vector<Rational> ids;
            for (int64_t c : comp) ids.push_back(Rational(c));
            freeTree(args[0]);
            return buildNumListL(ids);
        }
        if (f == op::GRAPHCLOSURE) {
            auto reach = transitiveClosure(adjLists(A));
            std::vector<std::vector<Rational>> m(A.size());
            for (size_t i = 0; i < reach.size(); ++i) {
                for (size_t j = 0; j < reach[i].size(); ++j)
                    m[i].push_back(Rational(reach[i][j] ? 1 : 0));
            }
            freeTree(args[0]);
            return buildNumMatrixL(m);
        }
        if (f == op::GRAPHMAXFLOW) {
            if (A.size() < 2) { freeTree(args[0]); return mkNum(Rational(0)); }
            std::vector<char> cut;
            int64_t flow = maxFlowMinCut(A, 0, A.size() - 1, cut);
            freeTree(args[0]);
            return mkNum(Rational(flow));
        }
        if (f == op::GRAPHMINCUT) {
            if (A.size() < 2) { freeTree(args[0]); return mkNum(Rational(0)); }
            std::vector<char> cut;
            int64_t flow = maxFlowMinCut(A, 0, A.size() - 1, cut);
            std::vector<int64_t> side;
            for (size_t i = 0; i < cut.size(); ++i)
                if (cut[i]) side.push_back((int64_t)i);
            freeTree(args[0]);
            return buildIntList(side);
        }
        if (f == op::GRAPHMAXINDEP) {
            auto s = maxIndependentSet(adjLists(A));
            freeTree(args[0]);
            return buildIntList(s);
        }
        if (f == op::GRAPHMAXCLIQUE) {
            auto s = maxClique(adjLists(A));
            freeTree(args[0]);
            return buildIntList(s);
        }
        if (f == op::GRAPHBETWEENNESS) {
            auto bc = betweenness(adjLists(A), A);
            freeTree(args[0]);
            return buildNumListL(bc);
        }
        if (f == op::GRAPHEDGECOLOR) {
            auto es = upperEdges(A);
            int64_t cnt = edgeColorCount(es, A.size());
            freeTree(args[0]);
            return mkNum(Rational(cnt));
        }
        return nullptr;
    }

    // ---- (matrix, matrix): isomorphism test
    if (args.size() == 2 && f == op::GRAPHISOMORPHIC) {
        std::vector<std::vector<Rational>> A, B;
        if (!denseAdj(args[0], A) || !denseAdj(args[1], B)) return nullptr;
        bool same = isomorphic(A, B);
        freeTree(args[0]);
        freeTree(args[1]);
        return mkNum(Rational(same ? 1 : 0));
    }

    // ---- (matrix, source) traversals and shortest paths
    if (args.size() == 2) {
        std::vector<std::vector<Rational>> A;
        if (!denseAdj(args[0], A)) return nullptr;
        if (!isNum(args[1]) || !args[1]->num.isInt()) return nullptr;
        int64_t sI = args[1]->num.num.toInt64();
        if (sI < 0 || (size_t)sI >= A.size()) return nullptr;
        size_t s = (size_t)sI;

        if (f == op::GRAPHBFS) {
            auto order = bfsOrder(adjLists(A), s);
            freeTree(args[0]);
            freeTree(args[1]);
            return buildIntList(order);
        }
        if (f == op::GRAPHDFS) {
            auto order = dfsOrder(adjLists(A), s);
            freeTree(args[0]);
            freeTree(args[1]);
            return buildIntList(order);
        }
        if (f == op::GRAPHDIJKSTRA) {
            auto dist = dijkstra(A, s);
            freeTree(args[0]);
            freeTree(args[1]);
            return buildNumListL(dist);
        }
        return nullptr;
    }

    return nullptr;
}

} // namespace CAS
