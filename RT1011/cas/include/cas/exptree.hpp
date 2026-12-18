/** @file /include/cas/exptree.hpp
 *  @brief Expression tree nodes and memory pool for the CAS module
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
#ifndef _CAS_EXPTREE_HPP_
#define _CAS_EXPTREE_HPP_

#include <cstdint>
#include <cstddef>
#include <initializer_list>
#include <string>
#include <vector>

#include "cas/rational.hpp"

namespace CAS {

/**
 *  @class Exptree
 *  @brief Expression tree node: number, variable or n-ary function application.
 *  @details Ownership contract (stricter than the previous calculator design):
 *           every live node belongs to exactly ONE tree; child pointers are
 *           not shared between trees. Transformations clone instead of
 *           stealing. Pool allocation makes clone/free cheap and avoids
 *           heap fragmentation on the MCU.
 */
class Exptree {
    public:
        enum class T : uint8_t { Null, Num, Var, Func };

        T t = T::Null;
        Rational num;                ///< valid when t == Num
        std::string var;             ///< variable name or function name
        std::vector<Exptree*> child; ///< owned children (t == Func)

        Exptree() = default;
};

/// Binary operator / function names used by the AST
namespace op {
    inline const char* const ADD = "+";
    inline const char* const SUB = "-";
    inline const char* const MUL = "*";
    inline const char* const DIV = "/";
    inline const char* const POW = "^";
    inline const char* const NEG = "neg";
    inline const char* const SIN = "sin";
    inline const char* const COS = "cos";
    inline const char* const TAN = "tan";
    inline const char* const EXP = "exp";
    inline const char* const LN = "ln";
    inline const char* const SQRT = "sqrt";
    inline const char* const ATAN = "atan";
    inline const char* const ACOS = "acos";
    inline const char* const ABS = "abs";

    // ---- list / vector / matrix ----
    inline const char* const LIST = "list";      ///< [a, b, c]
    inline const char* const MATRIX = "matrix";  ///< matrix([row],[row],...)
    inline const char* const DOT = "dot";        ///< inner product / matmul
    inline const char* const CROSS = "cross";    ///< 2D scalar / 3D vector product
    inline const char* const NORM = "norm";      ///< Euclidean length of a vector
    inline const char* const ANGLE = "angle";    ///< angle between two vectors
    inline const char* const DET = "det";
    inline const char* const TRANSPOSE = "transpose";
    inline const char* const INVERT = "invert";
    inline const char* const ADJOINT = "adjoint";   ///< classical adjugate
    inline const char* const RANK = "rank";
    inline const char* const IDENT = "ident";
    inline const char* const EIGENVALS = "eigenvals";
    inline const char* const EIGENVECS = "eigenvecs";

    // ---- graph theory (adjacency-matrix based) ----
    inline const char* const GRAPH = "graph";              ///< graph(n, edges, weights?)
    inline const char* const GRAPHBFS = "graphBfs";
    inline const char* const GRAPHDFS = "graphDfs";
    inline const char* const GRAPHCOMPONENTS = "graphComponents";
    inline const char* const GRAPHDEGREES = "graphDegrees";
    inline const char* const GRAPHDIJKSTRA = "graphDijkstra";
    inline const char* const GRAPHFLOYD = "graphFloyd";
    inline const char* const GRAPHDIAMETER = "graphDiameter";
    inline const char* const GRAPHMST = "graphMst";
    inline const char* const GRAPHMSTWEIGHT = "graphMstWeight";
    inline const char* const GRAPHSPANTREES = "graphSpanTrees";
    inline const char* const GRAPHISTREE = "graphIsTree";
    inline const char* const GRAPHBIPARTITE = "graphBipartite";
    inline const char* const GRAPHCOLOR = "graphColor";
    inline const char* const GRAPHCHROMATIC = "graphChromatic";
    inline const char* const GRAPHCHROMPOLY = "graphChromPoly";
    inline const char* const GRAPHEDGECOLOR = "graphEdgeColor";
    inline const char* const GRAPHEULER = "graphEuler";        ///< Euler circuit
    inline const char* const GRAPHTOPO = "graphTopo";          ///< topological order
    inline const char* const GRAPHSCC = "graphScc";            ///< strongly connected comps
    inline const char* const GRAPHCLOSURE = "graphClosure";    ///< transitive closure
    inline const char* const GRAPHMAXFLOW = "graphMaxFlow";    ///< max flow (0 -> n-1)
    inline const char* const GRAPHMINCUT = "graphMinCut";      ///< min cut side
    inline const char* const GRAPHMAXINDEP = "graphMaxIndependent";  ///< max independent set
    inline const char* const GRAPHMAXCLIQUE = "graphMaxClique";       ///< max clique
    inline const char* const GRAPHBETWEENNESS = "graphBetweenness";   ///< centrality
    inline const char* const GRAPHISOMORPHIC = "graphIsomorphic";    ///< two matrices
    inline const char* const LAPLACIAN = "laplacian";
    inline const char* const TAYLOR = "taylor";
    inline const char* const LIMIT = "lim";        ///< lim(f, x, a[, dir])
    inline const char* const INTEGRATE = "integrate";  ///< integrate(f, x[, a, b])
    inline const char* const SOLVE = "solve";          ///< solve(eq, x)
    inline const char* const DSOLVE = "dsolve";        ///< dsolve(eq, y, x)
    inline const char* const EXPAND = "expand";        ///< expand(f)
    inline const char* const DIFF = "diff";  ///< diff(y,x[,n]): n-th derivative

    // ---- complex numbers ----
    inline const char* const COMPLEX = "complex";       ///< complex(re, im)
    inline const char* const CONJ = "conj";
    inline const char* const REALPART = "realpart";
    inline const char* const IMAGPART = "imagpart";
} // namespace op

/**
 *  @class ExptreePool
 *  @brief Fixed-size node pool with heap fallback.
 *  @details The backing array is a single cas_malloc allocation so the whole
 *           pool can live in external PSRAM on the RT1011 (8 MB). POOL_SIZE
 *           is tunable via CAS_POOL_SIZE at compile time.
 */
class ExptreePool {
    public:
#ifdef CAS_POOL_SIZE
        static constexpr size_t DEFAULT_POOL_SIZE = CAS_POOL_SIZE;
#else
        static constexpr size_t DEFAULT_POOL_SIZE = 4096;
#endif

        explicit ExptreePool(size_t size = DEFAULT_POOL_SIZE);
        ~ExptreePool();

        ExptreePool(const ExptreePool&) = delete;
        ExptreePool& operator=(const ExptreePool&) = delete;

        Exptree* allocate();
        void free(Exptree* node);  ///< returns one node to the pool (no recursion)
        size_t inUse() const { return used_; }
        size_t capacity() const { return size_; }

        /// install cas_malloc/cas_free replacements (e.g. PSRAM heap on RT1011)
        static void setBacking(void* (*m)(size_t), void (*f)(void*));

    private:
        struct Slot {
            Exptree node;
            bool used;
        };
        size_t size_;
        size_t used_ = 0;
        size_t scan_ = 0;
        Slot* slots_ = nullptr;
        bool heapFallback_ = false;  ///< true after pool exhaustion
};

/// global pool used by all node factories
ExptreePool& g_pool();

/// node factories (allocate from the global pool)
Exptree* mkNum(Rational v);
Exptree* mkNum(int64_t v);
Exptree* mkVar(const std::string& name);
Exptree* mkFunc(const std::string& name, std::initializer_list<Exptree*> args);
/// n-ary function from an existing vector of owned children
Exptree* mkFuncVec(const std::string& name, std::vector<Exptree*> args);
Exptree* cloneTree(const Exptree* n);
/**
 *  @brief Structural hash of an expression tree.
 *  @details Serves as a map key in the simplifier: it avoids materializing a
 *           printed string for every term (one heap allocation per term on
 *           the MCU). Equal trees hash equally, but different trees may
 *           collide, so callers must verify a candidate before merging.
 */
uint64_t treeHash(const Exptree* n);
/// structural equality of two expression trees (used to confirm hash matches)
bool sameTree(const Exptree* a, const Exptree* b);
/// recursively release a whole tree back to the pool
void freeTree(Exptree* n);
/// true if node is a numeric constant
bool isNum(const Exptree* n);
/// true if node is the named variable
bool isVar(const Exptree* n, const char* name);

} // namespace CAS

#endif // _CAS_EXPTREE_HPP_
