/** @file tests/test_digital.cpp
 *  @brief Tests for the basic digital circuit module (gates, adders, mux,
 *         latches/flip-flops, Quine-McCluskey minimisation)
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
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

#include "cao2/digital/digital.hpp"

using namespace cao2::digital;

static int g_fail = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n";     \
            ++g_fail;                                                        \
        }                                                                    \
    } while (0)

#define CHECK_EQ_STR(got, want)                                               \
    do {                                                                      \
        const std::string g_ = (got);                                         \
        const std::string w_ = (want);                                        \
        if (g_ != w_) {                                                       \
            std::cerr << "FAIL line " << __LINE__ << ": got '" << g_          \
                      << "' want '" << w_ << "'\n";                           \
            ++g_fail;                                                         \
        }                                                                     \
    } while (0)

// evaluate a sum-of-products for a given minterm index
static int evalSop(const std::vector<Implicant>& terms, unsigned m) {
    for (const Implicant& t : terms) {
        if ((m & t.mask) == t.value) return 1;
    }
    return 0;
}

// verify the minimisation reproduces the original function on every input
static void checkMinimised(int nVars, const std::vector<unsigned>& minterms,
                           const std::vector<unsigned>& dontCares) {
    const std::vector<Implicant> terms = minimizeSop(nVars, minterms, dontCares);
    const unsigned total = 1u << nVars;
    for (unsigned m = 0; m < total; ++m) {
        const bool inMin = std::find(minterms.begin(), minterms.end(), m) != minterms.end();
        const bool inDc = std::find(dontCares.begin(), dontCares.end(), m) != dontCares.end();
        if (inDc) continue;
        if (evalSop(terms, m) != (inMin ? 1 : 0)) {
            std::cerr << "FAIL minimisation mismatch at minterm " << m << "\n";
            ++g_fail;
            return;
        }
    }
}

int main() {
    // ---- gate evaluation ----
    CHECK(evalGate(Gate::And, {1, 1}) == 1);
    CHECK(evalGate(Gate::And, {1, 0}) == 0);
    CHECK(evalGate(Gate::And, {1, 1, 1}) == 1);
    CHECK(evalGate(Gate::Or, {0, 0, 1}) == 1);
    CHECK(evalGate(Gate::Or, {0, 0}) == 0);
    CHECK(evalGate(Gate::Not, {0}) == 1);
    CHECK(evalGate(Gate::Not, {1}) == 0);
    CHECK(evalGate(Gate::Nand, {1, 1}) == 0);
    CHECK(evalGate(Gate::Nand, {1, 0}) == 1);
    CHECK(evalGate(Gate::Nor, {0, 0}) == 1);
    CHECK(evalGate(Gate::Nor, {0, 1}) == 0);
    CHECK(evalGate(Gate::Xor, {1, 0}) == 1);
    CHECK(evalGate(Gate::Xor, {1, 1}) == 0);
    CHECK(evalGate(Gate::Xor, {1, 1, 1}) == 1);
    CHECK(evalGate(Gate::Xnor, {1, 1}) == 1);
    CHECK(evalGate(Gate::Xnor, {1, 0}) == 0);
    CHECK(evalGate(Gate::And, {}) == 0);  // empty input list

    // ---- truth tables ----
    {
        const std::vector<std::vector<int>> tt = truthTable(Gate::And, 2);
        CHECK(tt.size() == 4);
        if (tt.size() == 4) {
            CHECK(tt[0] == std::vector<int>({0, 0, 0}));
            CHECK(tt[1] == std::vector<int>({0, 1, 0}));
            CHECK(tt[2] == std::vector<int>({1, 0, 0}));
            CHECK(tt[3] == std::vector<int>({1, 1, 1}));
        }
        const std::vector<std::vector<int>> tn = truthTable(Gate::Not, 1);
        CHECK(tn.size() == 2);
        if (tn.size() == 2) {
            CHECK(tn[0] == std::vector<int>({0, 1}));
            CHECK(tn[1] == std::vector<int>({1, 0}));
        }
        const std::vector<std::vector<int>> tx = truthTable(Gate::Xor, 3);
        CHECK(tx.size() == 8);
        if (tx.size() == 8) {
            // row index 5 = 101 -> 1^0^1 = 0
            CHECK(tx[5] == std::vector<int>({1, 0, 1, 0}));
        }
        CHECK(truthTable(Gate::And, 0).empty());
        CHECK(truthTable(Gate::And, 13).empty());
    }

    // ---- adders ----
    CHECK(halfAdder(0, 0) == std::vector<int>({0, 0}));
    CHECK(halfAdder(0, 1) == std::vector<int>({1, 0}));
    CHECK(halfAdder(1, 0) == std::vector<int>({1, 0}));
    CHECK(halfAdder(1, 1) == std::vector<int>({0, 1}));
    CHECK(fullAdder(0, 0, 0) == std::vector<int>({0, 0}));
    CHECK(fullAdder(1, 0, 0) == std::vector<int>({1, 0}));
    CHECK(fullAdder(1, 1, 0) == std::vector<int>({0, 1}));
    CHECK(fullAdder(1, 1, 1) == std::vector<int>({1, 1}));
    CHECK(fullAdder(1, 0, 1) == std::vector<int>({0, 1}));
    // 1011 (11) + 0110 (6) = 10001 (17)
    CHECK(addBinary({1, 0, 1, 1}, {0, 1, 1, 0}) == std::vector<int>({1, 0, 0, 0, 1}));
    // 11 + 6 + carry 1 = 10010 (18)
    CHECK(addBinary({1, 0, 1, 1}, {0, 1, 1, 0}, 1) == std::vector<int>({1, 0, 0, 1, 0}));
    CHECK(addBinary({1}, {1}) == std::vector<int>({1, 0}));
    CHECK(addBinary({1, 1}, {1}) == std::vector<int>({1, 0, 0}));
    CHECK(addBinary({}, {}).empty());

    // ---- mux / demux / decoder ----
    CHECK(mux({1, 0, 1, 1}, {0, 0}) == 1);
    CHECK(mux({1, 0, 1, 1}, {0, 1}) == 0);
    CHECK(mux({1, 0, 1, 1}, {1, 0}) == 1);
    CHECK(mux({1, 0, 1, 1}, {1, 1}) == 1);
    CHECK(mux({1, 0}, {0, 0}) == 0);  // size mismatch
    CHECK(mux({1, 0}, {}) == 0);
    CHECK(demux(1, {1, 0}) == std::vector<int>({0, 0, 1, 0}));
    CHECK(demux(0, {0, 1}) == std::vector<int>({0, 0, 0, 0}));
    CHECK(demux(1, {}).empty());
    {
        const std::vector<int> d = decoder(5, 3);
        CHECK(d.size() == 8);
        if (d.size() == 8) {
            CHECK(d[5] == 1);
            CHECK(d[0] == 0 && d[7] == 0);
        }
        CHECK(decoder(8, 3).empty());
        CHECK(decoder(-1, 2).empty());
        CHECK(decoder(0, 0).empty());
    }

    // ---- SR NOR latch ----
    {
        LatchState s;  // {0, 1}
        s = srLatchNor(0, 0, s);  // hold
        CHECK(s.q == 0 && s.qbar == 1);
        s = srLatchNor(1, 0, s);  // set
        CHECK(s.q == 1 && s.qbar == 0);
        s = srLatchNor(0, 0, s);  // hold
        CHECK(s.q == 1 && s.qbar == 0);
        s = srLatchNor(0, 1, s);  // reset
        CHECK(s.q == 0 && s.qbar == 1);
        s = srLatchNor(1, 1, s);  // forbidden: both outputs 0
        CHECK(s.q == 0 && s.qbar == 0);
    }

    // ---- gated D latch ----
    {
        LatchState s;
        s = dLatch(1, 1, s);
        CHECK(s.q == 1 && s.qbar == 0);
        s = dLatch(0, 0, s);  // disabled: hold
        CHECK(s.q == 1 && s.qbar == 0);
        s = dLatch(0, 1, s);  // transparent
        CHECK(s.q == 0 && s.qbar == 1);
    }

    // ---- D flip-flop: rising edge only ----
    {
        FlipFlop f;
        f = clockD(f, 1, 0);  // clock low: no change
        CHECK(f.q == 0);
        f = clockD(f, 1, 1);  // rising edge captures 1
        CHECK(f.q == 1 && f.qbar == 0);
        f = clockD(f, 0, 1);  // still high: no change
        CHECK(f.q == 1);
        f = clockD(f, 0, 0);  // falling edge: no change
        CHECK(f.q == 1);
        f = clockD(f, 0, 1);  // rising edge captures 0
        CHECK(f.q == 0 && f.qbar == 1);
    }

    // ---- JK flip-flop ----
    {
        FlipFlop f;
        f = clockJK(f, 1, 0, 1);  // set
        CHECK(f.q == 1 && f.qbar == 0);
        f = clockJK(f, 0, 0, 0);
        f = clockJK(f, 0, 0, 1);  // hold
        CHECK(f.q == 1);
        f = clockJK(f, 1, 1, 0);  // toggle -> 0
        f = clockJK(f, 1, 1, 1);
        CHECK(f.q == 0);
        f = clockJK(f, 1, 1, 0);  // toggle -> 1
        f = clockJK(f, 1, 1, 1);
        CHECK(f.q == 1);
        f = clockJK(f, 0, 1, 0);  // reset
        f = clockJK(f, 0, 1, 1);
        CHECK(f.q == 0 && f.qbar == 1);
    }

    // ---- T flip-flop ----
    {
        FlipFlop f;
        f = clockT(f, 1, 1);  // toggle -> 1
        CHECK(f.q == 1);
        f = clockT(f, 0, 0);
        f = clockT(f, 0, 1);  // t=0 hold
        CHECK(f.q == 1);
        f = clockT(f, 1, 0);
        f = clockT(f, 1, 1);  // toggle -> 0
        CHECK(f.q == 0 && f.qbar == 1);
    }

    // ---- Quine-McCluskey minimisation ----
    {
        // XOR of two variables: A'B + AB'
        const std::vector<Implicant> x = minimizeSop(2, {1, 2});
        CHECK(x.size() == 2);
        CHECK_EQ_STR(sopToString(x, 2), "AB' + A'B");
        checkMinimised(2, {1, 2}, {});

        // majority of three: AB + AC + BC
        const std::vector<Implicant> maj = minimizeSop(3, {3, 5, 6, 7});
        CHECK(maj.size() == 3);
        CHECK_EQ_STR(sopToString(maj, 3), "AB + AC + BC");
        checkMinimised(3, {3, 5, 6, 7}, {});

        // three-input XOR cannot be simplified: 4 full terms
        const std::vector<Implicant> x3 = minimizeSop(3, {1, 2, 4, 7});
        CHECK(x3.size() == 4);
        checkMinimised(3, {1, 2, 4, 7}, {});

        // constant true and constant false
        const std::vector<Implicant> one = minimizeSop(2, {0, 1, 2, 3});
        CHECK_EQ_STR(sopToString(one, 2), "1");
        const std::vector<Implicant> zero = minimizeSop(2, {});
        CHECK(zero.empty());
        CHECK_EQ_STR(sopToString(zero, 2), "0");

        // don't-care simplification: minterms 0,1 with dc 2,3 -> A'
        const std::vector<Implicant> dc = minimizeSop(3, {0, 1}, {2, 3});
        CHECK(dc.size() == 1);
        CHECK_EQ_STR(sopToString(dc, 3), "A'");
        checkMinimised(3, {0, 1}, {2, 3});

        // a 4-variable function: f = sum(0,1,2,5,8,9,10) -> verify coverage
        checkMinimised(4, {0, 1, 2, 5, 8, 9, 10}, {});
        // invalid variable counts
        CHECK(minimizeSop(0, {0}).empty());
        CHECK(minimizeSop(9, {0}).empty());
    }

    // ---- arithmetic and code conversion ----
    CHECK(binaryToGray({1, 0, 1, 1}) == (std::vector<int>{1, 1, 1, 0}));
    CHECK(grayToBinary({1, 1, 1, 0}) == (std::vector<int>{1, 0, 1, 1}));
    CHECK(binaryToGray({}).empty());
    CHECK(grayToBinary({}).empty());
    CHECK(fullSubtractor(1, 0, 0) == (std::vector<int>{1, 0}));
    CHECK(fullSubtractor(0, 1, 0) == (std::vector<int>{1, 1}));
    CHECK(fullSubtractor(0, 0, 1) == (std::vector<int>{1, 1}));
    CHECK(fullSubtractor(0, 1, 1) == (std::vector<int>{0, 1}));
    CHECK(fullSubtractor(1, 1, 1) == (std::vector<int>{1, 1}));
    CHECK(subtractBinary({1, 0, 1}, {0, 1, 1}) == (std::vector<int>{0, 0, 1, 0}));
    CHECK(subtractBinary({0, 1, 1}, {1, 0, 1}) == (std::vector<int>{1, 1, 1, 0}));
    CHECK(subtractBinary({}, {}).empty());
    CHECK(multiplyBinary({1, 0, 1}, {0, 1, 1}) == (std::vector<int>{0, 0, 1, 1, 1, 1}));
    CHECK(multiplyBinary({1, 1}, {1, 1}) == (std::vector<int>{1, 0, 0, 1}));
    CHECK(multiplyBinary({}, {1}).empty());
    CHECK(compareBinary({1, 0, 1}, {0, 1, 1}) == (std::vector<int>{1, 0, 0}));
    CHECK(compareBinary({0, 1, 1}, {1, 0, 1}) == (std::vector<int>{0, 0, 1}));
    CHECK(compareBinary({1, 0, 1}, {1, 0, 1}) == (std::vector<int>{0, 1, 0}));
    CHECK(compareBinary({1}, {0, 1}) == (std::vector<int>{0, 1, 0}));
    CHECK(compareBinary({1, 1}, {0, 1}) == (std::vector<int>{1, 0, 0}));
    CHECK(compareBinary({1}, {1, 0, 0}) == (std::vector<int>{0, 0, 1}));
    CHECK(compareBinary({}, {}) == (std::vector<int>{0, 1, 0}));
    CHECK(priorityEncoder({0, 1, 1}) == (std::vector<int>{1, 0, 1}));
    CHECK(priorityEncoder({1, 1, 0}) == (std::vector<int>{1, 0, 0}));
    CHECK(priorityEncoder({0, 0, 0}) == (std::vector<int>{0, 0, 0}));
    CHECK(priorityEncoder({0, 0, 0, 1}) == (std::vector<int>{1, 1, 1}));
    CHECK(priorityEncoder({1}) == (std::vector<int>{1, 0}));
    CHECK(priorityEncoder({0}) == (std::vector<int>{0, 0}));
    CHECK(priorityEncoder({}).empty());
    CHECK(bcdToSevenSeg(0) == (std::vector<int>{1, 1, 1, 1, 1, 1, 0}));
    CHECK(bcdToSevenSeg(1) == (std::vector<int>{0, 1, 1, 0, 0, 0, 0}));
    CHECK(bcdToSevenSeg(0, true) == (std::vector<int>{0, 0, 0, 0, 0, 0, 1}));
    CHECK(bcdToSevenSeg(10).empty());
    CHECK(bcdToSevenSeg(-1).empty());
    CHECK(sevenSegToBcd(bcdToSevenSeg(7)) == 7);
    CHECK(sevenSegToBcd(bcdToSevenSeg(4, true), true) == 4);
    CHECK(sevenSegToBcd({0, 0, 0, 0, 0, 0, 0}) == -1);
    CHECK(sevenSegToBcd({1, 1}) == -1);

    // ---- counters and shift registers ----
    ShiftRegister sr;
    sr.bits = {0, 0, 0, 0};
    sr = clockShift(sr, 1, 1);
    CHECK(sr.bits == (std::vector<int>{0, 0, 0, 1}));
    sr = clockShift(sr, 0, 1);  // no rising edge
    CHECK(sr.bits == (std::vector<int>{0, 0, 0, 1}));
    sr = clockShift(sr, 0, 0);
    sr = clockShift(sr, 0, 1);
    CHECK(sr.bits == (std::vector<int>{0, 0, 1, 0}));
    ShiftRegister srEmpty;
    const ShiftRegister srOne = clockShift(srEmpty, 1, 1);
    CHECK(srOne.bits == (std::vector<int>{1}));

    Counter cnt;
    cnt.bits = 4;
    cnt.value = 0;
    cnt = clockCounter(cnt, 1, 1, 0);
    CHECK(cnt.value == 1);
    cnt = clockCounter(cnt, 1, 1, 0);
    CHECK(cnt.value == 1);
    cnt = clockCounter(cnt, 0, 1, 0);
    cnt = clockCounter(cnt, 1, 1, 0);
    CHECK(cnt.value == 2);
    cnt = clockCounter(cnt, 0, 1, 0);
    cnt = clockCounter(cnt, 1, 1, 1);  // synchronous reset
    CHECK(cnt.value == 0);
    cnt = clockCounter(cnt, 0, 0, 0);
    cnt = clockCounter(cnt, 1, 0, 0);  // disabled
    CHECK(cnt.value == 0);
    Counter wrap;
    wrap.bits = 2;
    wrap.value = 3;
    wrap = clockCounter(wrap, 1, 1, 0);
    CHECK(wrap.value == 0);
    Counter oneBit;
    oneBit.bits = 0;
    oneBit = clockCounter(oneBit, 1, 1, 0);
    CHECK(oneBit.bits == 1 && oneBit.value == 1);
    CHECK(bitsToInt({1, 0, 1}) == 5);
    CHECK(bitsToInt({0, 0, 0}) == 0);

    // ---- gate-level netlist simulation ----
    LogicCircuit lc(4);  // 0=a, 1=b, 2=sum, 3=carry
    CHECK(lc.netCount() == 4);
    CHECK(lc.addGate(Gate::Xor, {0, 1}, 2, 1) == 0);
    CHECK(lc.addGate(Gate::And, {0, 1}, 3, 1) == 1);
    CHECK(lc.gateCount() == 2);
    CHECK(lc.setInput(0, 1));
    CHECK(lc.setInput(1, 1));
    CHECK(!lc.setInput(9, 1));
    CHECK(lc.settle());
    CHECK(lc.netValue(2) == 0 && lc.netValue(3) == 1);
    CHECK(lc.setInput(1, 0));
    CHECK(lc.settle());
    CHECK(lc.netValue(2) == 1 && lc.netValue(3) == 0);
    CHECK(!lc.hasPendingEvents());
    CHECK(lc.time() == 0);
    CHECK(lc.netValue(-1) == 0 && lc.netValue(99) == 0);

    LogicCircuit timed(4);
    CHECK(timed.addGate(Gate::Xor, {0, 1}, 2, 1) == 0);
    CHECK(timed.addGate(Gate::And, {0, 1}, 3, 1) == 1);
    timed.setInput(0, 1);
    timed.step();
    CHECK(timed.time() == 1);
    CHECK(timed.netValue(2) == 0);
    CHECK(timed.hasPendingEvents());
    timed.step();
    CHECK(timed.time() == 2);
    CHECK(timed.netValue(2) == 1 && timed.netValue(3) == 0);
    timed.step();
    CHECK(timed.time() == 3);
    timed.step();
    CHECK(!timed.hasPendingEvents());

    LogicCircuit zeroDelay(2);
    CHECK(zeroDelay.addGate(Gate::Not, {0}, 1, 0) == 0);
    zeroDelay.setInput(0, 1);
    zeroDelay.step();
    CHECK(zeroDelay.netValue(1) == 0);
    CHECK(!zeroDelay.hasPendingEvents());

    LogicCircuit bad(2);
    CHECK(bad.addGate(Gate::And, {}, 1) == -1);
    CHECK(bad.addGate(Gate::And, {0}, 5) == -1);
    CHECK(bad.addGate(Gate::And, {7}, 1) == -1);
    CHECK(bad.addGate(Gate::And, {0}, -1) == -1);
    CHECK(bad.gateCount() == 0);
    LogicCircuit emptyLc;
    CHECK(emptyLc.netCount() == 0 && emptyLc.settle());

    if (g_fail == 0) {
        std::cout << "test_circuit_digital: all checks passed\n";
        return 0;
    }
    std::cerr << "test_circuit_digital: " << g_fail << " failure(s)\n";
    return 1;
}
