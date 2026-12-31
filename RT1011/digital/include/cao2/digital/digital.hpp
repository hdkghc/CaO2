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

// ============================================================================
// 5. Arithmetic and code conversion blocks
// ============================================================================

/// binary reflected Gray code of an MSB-first bit vector; empty -> empty
std::vector<int> binaryToGray(const std::vector<int>& bits);
/// inverse Gray -> binary, MSB-first; empty -> empty
std::vector<int> grayToBinary(const std::vector<int>& gray);

/// {difference, borrowOut} for one full-subtractor bit
std::vector<int> fullSubtractor(int a, int b, int borrowIn);
/// two's-complement-free unsigned subtraction, MSB-first bits;
/// result width = max(|a|,|b|) with leading borrow stored in [0] followed by
/// the difference bits (size = width + 1); empty when both inputs are empty
std::vector<int> subtractBinary(const std::vector<int>& a, const std::vector<int>& b,
                                int borrowIn = 0);
/// unsigned binary product, MSB-first; width = |a| + |b|; empty on empty input
std::vector<int> multiplyBinary(const std::vector<int>& a, const std::vector<int>& b);
/// unsigned magnitude comparator on MSB-first bit vectors (short vectors are
/// zero-extended on the left); returns {greater, equal, less}
std::vector<int> compareBinary(const std::vector<int>& a, const std::vector<int>& b);

/// priority encoder: requests[0] has the highest priority; returns
/// [valid, code bits MSB-first] with code width = max(1, ceil(log2(n)));
/// valid = 0 and all-zero code when no request is active; empty for empty input
std::vector<int> priorityEncoder(const std::vector<int>& requests);

/// 7-segment display pattern for a decimal digit 0..9, segments
/// {a,b,c,d,e,f,g} active-high (common cathode); commonAnode inverts every
/// segment. Empty vector for an out-of-range digit.
std::vector<int> bcdToSevenSeg(int digit, bool commonAnode = false);
/// inverse of bcdToSevenSeg: returns the digit 0..9, or -1 for an unknown pattern
int sevenSegToBcd(const std::vector<int>& segments, bool commonAnode = false);

// ============================================================================
// 6. Sequential counters and shift registers
// ============================================================================

struct ShiftRegister {
    std::vector<int> bits;  ///< parallel output, MSB-first (index 0 = Q0/oldest)
    int lastClock = 0;      ///< previous clock level for rising-edge detection
};

/// positive-edge-triggered serial-in parallel-out shift register:
/// on a rising clock the bits shift toward the MSB and `serialIn` enters at
/// the LSB. An empty `bits` vector becomes a 1-bit register on first clock.
ShiftRegister clockShift(ShiftRegister state, int serialIn, int clock);

struct Counter {
    int value = 0;      ///< current count in [0, 2^bits - 1]
    int bits = 4;       ///< register width (1..16)
    int lastClock = 0;  ///< previous clock level for rising-edge detection
};

/// positive-edge-triggered binary up counter with synchronous reset and
/// enable (checked on the rising edge); wraps modulo 2^bits
Counter clockCounter(Counter state, int clock, int enable = 1, int reset = 0);
/// binary value of an MSB-first bit vector (extra bits beyond 31 are ignored)
int bitsToInt(const std::vector<int>& bits);

// ============================================================================
// 7. Gate-level netlist simulation (unit-delay / transport delay)
// ----------------------------------------------------------------------------
// Nets are numbered 0..netCount-1. Add gates with addGate(); drive inputs via
// setInput(); call settle() for a zero-delay combinational fixed point or
// step() to advance simulated time by one tick and propagate scheduled events.
// ============================================================================

class LogicCircuit {
public:
    explicit LogicCircuit(int netCount = 0);

    int netCount() const { return static_cast<int>(netValues_.size()); }
    int gateCount() const { return static_cast<int>(gates_.size()); }

    /// add a gate driving `output`; returns the gate index, or -1 when an
    /// input/output net is out of range or inputs is empty. delay >= 0 ticks.
    int addGate(Gate type, const std::vector<int>& inputs, int output, int delay = 1);

    /// set an input net to 0/1; returns false when the net is out of range
    bool setInput(int net, int value);

    /// evaluate every gate against current net values until stable (no delay)
    bool settle(int maxIterations = 100);

    /// advance one tick: apply due events, then evaluate gates and schedule
    /// output changes at time + gate delay
    void step();

    int time() const { return time_; }
    bool hasPendingEvents() const;
    int netValue(int net) const;
    const std::vector<int>& netValues() const { return netValues_; }

private:
    struct GateInst {
        Gate type;
        std::vector<int> inputs;
        int output;
        int delay;
    };
    struct Event {
        int time;
        int net;
        int value;
    };
    std::vector<GateInst> gates_;
    std::vector<int> netValues_;
    std::vector<Event> events_;
    int time_ = 0;
};

} // namespace digital
} // namespace cao2
#endif
