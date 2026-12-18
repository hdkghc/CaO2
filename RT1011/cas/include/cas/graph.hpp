/** @file /include/cas/graph.hpp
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
#ifndef _CAS_GRAPH_HPP_
#define _CAS_GRAPH_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @brief Hook called from simplifyFunc for graph functions.
 *  @details Graphs are square adjacency matrices: A[i][j] is the (non-negative)
 *           weight of the undirected edge {i, j}; a zero entry means no edge.
 *           Vertices are 0-indexed. Supported functions:
 *             graph(n, list([u,v],...), list(w,...)?)  build adjacency matrix
 *             graphBfs(M, s)      BFS visit order from s (default 0)
 *             graphDfs(M, s)      DFS visit order from s (default 0)
 *             graphComponents(M)  list of vertex lists per component
 *             graphDegrees(M)     list of topological degrees
 *             graphDijkstra(M, s) shortest distances (inf when unreachable)
 *             graphFloyd(M)       all-pairs shortest distance matrix
 *             graphDiameter(M)    largest finite distance (-1 if disconnected)
 *             graphMst(M)         Kruskal minimum spanning forest edge list
 *             graphMstWeight(M)   total weight of that forest
 *             graphSpanTrees(M)   number of spanning trees (Kirchhoff)
 *             laplacian(M)        D - A matrix (weighted)
 *             graphIsTree(M)      1 when connected with n-1 edges
 *             graphBipartite(M)   2-coloring list, or 0 when not bipartite
 *             graphColor(M)       greedy vertex coloring (degree order)
 *             graphChromatic(M)   exact chromatic number (backtracking)
 *             graphChromPoly(M)   chromatic polynomial in k (subset expansion)
 *             graphEdgeColor(M)   greedy edge coloring color count
 *  @param f  function name
 *  @param args  owned, already-simplified arguments
 *  @return result tree when handled (args consumed), nullptr when the
 *          call should stay symbolic (args left untouched).
 */
Exptree* simplifyGraphFunc(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_GRAPH_HPP_
