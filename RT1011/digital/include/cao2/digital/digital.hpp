/** @file include/cao2/digital/digital.hpp
 *  @brief Basic digital circuits: logic gates, truth tables, combinational
 *         blocks, latches/flip-flops, and two-level Boolean minimisation
 *  @author hdkghc
 *  @version 0.2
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
#ifndef CAO2_DIGITAL_HPP_
#define CAO2_DIGITAL_HPP_

#include <string>
#include <vector>

namespace cao2 {
namespace digital {

// ============================================================================
// 1. Logic gates
// ============================================================================

enum class Gate {
    And,
    Or,
    Not,
    Nand,
    Nor,
    Xor,
    Xnor,
};

/// evaluate a gate; inputs are normalised to 0/1 (non-zero = 1).
/// Empty input list -> 0. NOT uses the first input only.
int evalGate(Gate gate, const std::vector<int>& inputs);

/// truth table of a gate with `inputCount` inputs (1..12).
/// Rows are in counting order, inputs MSB-first, each row is
/// [in0, in1, ..., in(n-1), out]. Empty for an invalid input count.
std::vector<std::vector<int>> truthTable(Gate gate, int inputCount);

// ============================================================================
// 2. Combinational building blocks (bits are 0/1; multi-bit vectors MSB-first)
// ============================================================================

/// {sum, carry}
std::vector<int> halfAdder(int a, int b);
/// {sum, carry}
std::vector<int> fullAdder(int a, int b, int carryIn);
/// binary addition of two MSB-first bit vectors; result width = max(|a|,|b|)+1
/// (the extra leading bit is the carry-out). Empty when both inputs are empty.
std::vector<int> addBinary(const std::vector<int>& a, const std::vector<int>& b,
                           int carryIn = 0);

/// 2^n:1 multiplexer; `select` is MSB-first, `data` has 2^|select| entries.
/// Returns 0 when the sizes are inconsistent or select is empty.
int mux(const std::vector<int>& data, const std::vector<int>& select);
/// 1:2^n demultiplexer: one-hot output vector of length 2^|select| showing
/// where `input` is routed (0 -> all zero).
std::vector<int> demux(int input, const std::vector<int>& select);
/// n-to-2^n active-high decoder: one-hot vector of length 2^bits.
/// Empty when bits <= 0 or value out of range.
std::vector<int> decoder(int value, int bits);

// ============================================================================
// 3. Sequential building blocks (level-sensitive latches, edge-triggered FFs)
// ============================================================================

struct LatchState {
    int q = 0;
    int qbar = 1;
};

/// cross-coupled NOR SR latch (S=1,R=0 set; S=0,R=1 reset; S=R=0 hold;
/// S=R=1 both outputs 0)
LatchState srLatchNor(int set, int reset, LatchState prev);
/// gated D latch (transparent while enable = 1, holds otherwise)
LatchState dLatch(int d, int enable, LatchState prev);

struct FlipFlop {
    int q = 0;
    int qbar = 1;
    int lastClock = 0;  ///< previous clock level for rising-edge detection
};

/// positive-edge-triggered D flip-flop
FlipFlop clockD(FlipFlop state, int d, int clock);
/// positive-edge-triggered JK flip-flop (J=K=1 toggles)
FlipFlop clockJK(FlipFlop state, int j, int k, int clock);
/// positive-edge-triggered T flip-flop (T=1 toggles)
FlipFlop clockT(FlipFlop state, int t, int clock);

// ============================================================================
// 4. Two-level Boolean minimisation (Quine–McCluskey)
// ----------------------------------------------------------------------------
// Variable i (0-based) maps to bit (nVars-1-i) of a minterm, so variable 0
// is the most significant bit and is printed as 'A', variable 1 as 'B', ...
// Literals: A B (positive) and A' B' (negated); terms joined by " + ".
// ============================================================================

struct Implicant {
    unsigned mask = 0;   ///< bit set = variable appears in the term
    unsigned value = 0;  ///< bit set = positive literal, clear = negated
};

/// Quine–McCluskey minimal sum-of-products for nVars in 1..8.
/// `minterms` / `dontCares` are minterm indices in [0, 2^nVars).
/// Returns empty when the function is constant 0.
std::vector<Implicant> minimizeSop(int nVars, const std::vector<unsigned>& minterms,
                                   const std::vector<unsigned>& dontCares = {});
/// render a sum-of-products: e.g. "A'B + AC", "1" for constant true, "0" for empty
std::string sopToString(const std::vector<Implicant>& terms, int nVars);

} // namespace digital
} // namespace cao2
#endif
