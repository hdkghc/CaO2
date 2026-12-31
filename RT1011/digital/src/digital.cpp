/** @file src/digital.cpp
 *  @brief Basic digital circuits: gates, combinational blocks, sequential
 *         elements, Quine-McCluskey minimisation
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
#include "cao2/digital/digital.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace cao2 {
namespace digital {
namespace {

int bit(int v) { return v ? 1 : 0; }

struct QmTerm {
    unsigned mask;
    unsigned value;
};

bool covers(const QmTerm& t, unsigned minterm) { return (minterm & t.mask) == t.value; }

} // namespace

// ============================================================================
// Gates
// ============================================================================

int evalGate(Gate gate, const std::vector<int>& inputs) {
    if (inputs.empty()) return 0;
    if (gate == Gate::Not) return bit(!bit(inputs[0]));
    int out = 0;
    switch (gate) {
    case Gate::And:
        out = 1;
        for (int x : inputs) out &= bit(x);
        break;
    case Gate::Nand:
        out = 1;
        for (int x : inputs) out &= bit(x);
        out = !out;
        break;
    case Gate::Or:
        out = 0;
        for (int x : inputs) out |= bit(x);
        break;
    case Gate::Nor:
        out = 0;
        for (int x : inputs) out |= bit(x);
        out = !out;
        break;
    case Gate::Xor:
        out = 0;
        for (int x : inputs) out ^= bit(x);
        break;
    case Gate::Xnor:
        out = 0;
        for (int x : inputs) out ^= bit(x);
        out = !out;
        break;
    case Gate::Not:
        break;  // handled above
    }
    return out;
}

std::vector<std::vector<int>> truthTable(Gate gate, int inputCount) {
    if (inputCount < 1 || inputCount > 12) return {};
    const int rows = 1 << inputCount;
    std::vector<std::vector<int>> table;
    table.reserve(static_cast<std::size_t>(rows));
    for (int r = 0; r < rows; ++r) {
        std::vector<int> in(static_cast<std::size_t>(inputCount), 0);
        for (int i = 0; i < inputCount; ++i) in[i] = (r >> (inputCount - 1 - i)) & 1;
        std::vector<int> row(in);
        row.push_back(evalGate(gate, in));
        table.push_back(row);
    }
    return table;
}

// ============================================================================
// Combinational blocks
// ============================================================================

std::vector<int> halfAdder(int a, int b) {
    const int x = bit(a);
    const int y = bit(b);
    return {x ^ y, x & y};
}

std::vector<int> fullAdder(int a, int b, int carryIn) {
    const int x = bit(a);
    const int y = bit(b);
    const int c = bit(carryIn);
    return {x ^ y ^ c, (x & y) | (c & (x ^ y))};
}

std::vector<int> addBinary(const std::vector<int>& a, const std::vector<int>& b, int carryIn) {
    const std::size_t wa = a.size();
    const std::size_t wb = b.size();
    const std::size_t w = std::max(wa, wb);
    if (w == 0) return {};
    std::vector<int> out(w + 1, 0);
    int carry = bit(carryIn);
    for (std::size_t k = 0; k < w; ++k) {
        const int ba = (k < wa) ? bit(a[wa - 1 - k]) : 0;
        const int bb = (k < wb) ? bit(b[wb - 1 - k]) : 0;
        const int sum = ba + bb + carry;
        out[w - k] = sum & 1;
        carry = (sum >> 1) & 1;
    }
    out[0] = carry;
    return out;
}

int mux(const std::vector<int>& data, const std::vector<int>& select) {
    if (select.empty() || select.size() > 16) return 0;
    const std::size_t n = static_cast<std::size_t>(1) << select.size();
    if (data.size() != n) return 0;
    std::size_t idx = 0;
    for (int s : select) idx = (idx << 1) | static_cast<std::size_t>(bit(s));
    return bit(data[idx]);
}

std::vector<int> demux(int input, const std::vector<int>& select) {
    if (select.empty() || select.size() > 16) return {};
    const std::size_t n = static_cast<std::size_t>(1) << select.size();
    std::vector<int> out(n, 0);
    if (!bit(input)) return out;
    std::size_t idx = 0;
    for (int s : select) idx = (idx << 1) | static_cast<std::size_t>(bit(s));
    out[idx] = 1;
    return out;
}

std::vector<int> decoder(int value, int bits) {
    if (bits <= 0 || bits > 20) return {};
    const std::size_t n = static_cast<std::size_t>(1) << bits;
    if (value < 0 || static_cast<std::size_t>(value) >= n) return {};
    std::vector<int> out(n, 0);
    out[static_cast<std::size_t>(value)] = 1;
    return out;
}

// ============================================================================
// Sequential elements
// ============================================================================

LatchState srLatchNor(int set, int reset, LatchState prev) {
    const int s = bit(set);
    const int r = bit(reset);
    int q = bit(prev.q);
    int qbar = bit(prev.qbar);
    // iterate to the fixed point of the cross-coupled NOR pair
    for (int iter = 0; iter < 8; ++iter) {
        const int nq = (r || qbar) ? 0 : 1;
        const int nqb = (s || q) ? 0 : 1;
        if (nq == q && nqb == qbar) break;
        q = nq;
        qbar = nqb;
    }
    LatchState out;
    out.q = q;
    out.qbar = qbar;
    return out;
}

LatchState dLatch(int d, int enable, LatchState prev) {
    if (!bit(enable)) return prev;
    LatchState out;
    out.q = bit(d);
    out.qbar = out.q ? 0 : 1;
    return out;
}

FlipFlop clockD(FlipFlop state, int d, int clock) {
    const int clk = bit(clock);
    const bool rise = (clk == 1 && state.lastClock == 0);
    if (rise) {
        state.q = bit(d);
        state.qbar = state.q ? 0 : 1;
    }
    state.lastClock = clk;
    return state;
}

FlipFlop clockJK(FlipFlop state, int j, int k, int clock) {
    const int clk = bit(clock);
    const bool rise = (clk == 1 && state.lastClock == 0);
    if (rise) {
        const int jj = bit(j);
        const int kk = bit(k);
        if (jj && kk) state.q = state.q ? 0 : 1;
        else if (jj) state.q = 1;
        else if (kk) state.q = 0;
        state.qbar = state.q ? 0 : 1;
    }
    state.lastClock = clk;
    return state;
}

FlipFlop clockT(FlipFlop state, int t, int clock) {
    const int clk = bit(clock);
    const bool rise = (clk == 1 && state.lastClock == 0);
    if (rise) {
        if (bit(t)) state.q = state.q ? 0 : 1;
        state.qbar = state.q ? 0 : 1;
    }
    state.lastClock = clk;
    return state;
}

// ============================================================================
// Quine-McCluskey minimisation
// ============================================================================

std::vector<Implicant> minimizeSop(int nVars, const std::vector<unsigned>& minterms,
                                   const std::vector<unsigned>& dontCares) {
    if (nVars < 1 || nVars > 8) return {};
    const unsigned total = 1u << static_cast<unsigned>(nVars);
    std::vector<bool> isMin(total, false);
    for (unsigned m : minterms)
        if (m < total) isMin[m] = true;
    std::vector<bool> isDc(total, false);
    for (unsigned m : dontCares)
        if (m < total) isDc[m] = true;

    // ---- step 1: generate prime implicants ----
    std::vector<QmTerm> current;
    for (unsigned m = 0; m < total; ++m)
        if (isMin[m] || isDc[m]) current.push_back(QmTerm{total - 1u, m});
    if (current.empty()) return {};

    std::vector<QmTerm> primes;
    while (!current.empty()) {
        std::vector<bool> combined(current.size(), false);
        std::vector<QmTerm> next;
        for (std::size_t i = 0; i < current.size(); ++i) {
            for (std::size_t j = i + 1; j < current.size(); ++j) {
                if (current[i].mask != current[j].mask) continue;
                const unsigned diff = current[i].value ^ current[j].value;
                if (diff == 0 || (diff & (diff - 1u)) != 0) continue;
                const QmTerm merged{current[i].mask & ~diff, current[i].value & ~diff};
                combined[i] = true;
                combined[j] = true;
                if (std::find_if(next.begin(), next.end(), [&](const QmTerm& t) {
                        return t.mask == merged.mask && t.value == merged.value;
                    }) == next.end())
                    next.push_back(merged);
            }
        }
        for (std::size_t i = 0; i < current.size(); ++i)
            if (!combined[i]) primes.push_back(current[i]);
        current = std::move(next);
    }

    // deduplicate primes
    std::sort(primes.begin(), primes.end(), [](const QmTerm& a, const QmTerm& b) {
        if (a.mask != b.mask) return a.mask < b.mask;
        return a.value < b.value;
    });
    primes.erase(std::unique(primes.begin(), primes.end(),
                             [](const QmTerm& a, const QmTerm& b) {
                                 return a.mask == b.mask && a.value == b.value;
                             }),
                 primes.end());

    // ---- step 2: cover the minterms (essential primes, then greedy) ----
    std::vector<unsigned> mins;
    for (unsigned m = 0; m < total; ++m)
        if (isMin[m]) mins.push_back(m);

    std::vector<bool> covered(mins.size(), false);
    std::vector<QmTerm> chosen;
    auto coverWith = [&](const QmTerm& p) {
        chosen.push_back(p);
        for (std::size_t i = 0; i < mins.size(); ++i)
            if (!covered[i] && covers(p, mins[i])) covered[i] = true;
    };

    for (std::size_t i = 0; i < mins.size(); ++i) {
        if (covered[i]) continue;
        int only = -1;
        int count = 0;
        for (std::size_t p = 0; p < primes.size(); ++p) {
            if (covers(primes[p], mins[i])) {
                only = static_cast<int>(p);
                ++count;
            }
        }
        if (count == 1) coverWith(primes[static_cast<std::size_t>(only)]);
    }

    for (;;) {
        bool allCovered = true;
        for (bool c : covered) {
            if (!c) {
                allCovered = false;
                break;
            }
        }
        if (allCovered) break;
        int best = -1;
        int bestCount = 0;
        for (std::size_t p = 0; p < primes.size(); ++p) {
            int cnt = 0;
            for (std::size_t i = 0; i < mins.size(); ++i)
                if (!covered[i] && covers(primes[p], mins[i])) ++cnt;
            if (cnt > bestCount) {
                bestCount = cnt;
                best = static_cast<int>(p);
            }
        }
        if (best < 0 || bestCount == 0) break;
        coverWith(primes[static_cast<std::size_t>(best)]);
    }

    // deterministic order: more literals first, then larger value
    std::sort(chosen.begin(), chosen.end(), [](const QmTerm& a, const QmTerm& b) {
        if (a.mask != b.mask) return a.mask > b.mask;
        return a.value > b.value;
    });
    chosen.erase(std::unique(chosen.begin(), chosen.end(),
                             [](const QmTerm& a, const QmTerm& b) {
                                 return a.mask == b.mask && a.value == b.value;
                             }),
                 chosen.end());

    std::vector<Implicant> out;
    out.reserve(chosen.size());
    for (const QmTerm& t : chosen) {
        Implicant im;
        im.mask = t.mask;
        im.value = t.value;
        out.push_back(im);
    }
    return out;
}

std::string sopToString(const std::vector<Implicant>& terms, int nVars) {
    if (terms.empty()) return "0";
    if (nVars < 1) return "0";
    const int vars = std::min(nVars, 26);
    std::string out;
    for (const Implicant& t : terms) {
        if (!out.empty()) out += " + ";
        if (t.mask == 0) {
            out += "1";
            continue;
        }
        for (int i = 0; i < vars; ++i) {
            const unsigned bitpos = static_cast<unsigned>(vars - 1 - i);
            const unsigned b = 1u << bitpos;
            if (!(t.mask & b)) continue;
            out += static_cast<char>('A' + i);
            if (!(t.value & b)) out += '\'';
        }
    }
    return out;
}

// ============================================================================
// Arithmetic and code conversion blocks
// ============================================================================

std::vector<int> binaryToGray(const std::vector<int>& bits) {
    if (bits.empty()) return {};
    std::vector<int> out(bits.size(), 0);
    int prev = 0;
    for (std::size_t i = 0; i < bits.size(); ++i) {
        const int b = bit(bits[i]);
        out[i] = b ^ prev;
        prev = b;
    }
    return out;
}

std::vector<int> grayToBinary(const std::vector<int>& gray) {
    if (gray.empty()) return {};
    std::vector<int> out(gray.size(), 0);
    int acc = 0;
    for (std::size_t i = 0; i < gray.size(); ++i) {
        acc ^= bit(gray[i]);
        out[i] = acc;
    }
    return out;
}

std::vector<int> fullSubtractor(int a, int b, int borrowIn) {
    const int x = bit(a);
    const int y = bit(b);
    const int bin = bit(borrowIn);
    const int diff = x ^ y ^ bin;
    const int borrow = ((!x) & (y | bin)) | (y & bin);
    return {diff, borrow};
}

std::vector<int> subtractBinary(const std::vector<int>& a, const std::vector<int>& b,
                                int borrowIn) {
    const std::size_t wa = a.size();
    const std::size_t wb = b.size();
    const std::size_t w = std::max(wa, wb);
    if (w == 0) return {};
    std::vector<int> out(w + 1, 0);
    int borrow = bit(borrowIn);
    for (std::size_t k = 0; k < w; ++k) {
        const int ba = (k < wa) ? bit(a[wa - 1 - k]) : 0;
        const int bb = (k < wb) ? bit(b[wb - 1 - k]) : 0;
        const int d = ba - bb - borrow;
        out[w - k] = ((d % 2) + 2) % 2;
        borrow = d < 0 ? 1 : 0;
    }
    out[0] = borrow;
    return out;
}

std::vector<int> multiplyBinary(const std::vector<int>& a, const std::vector<int>& b) {
    const std::size_t wa = a.size();
    const std::size_t wb = b.size();
    if (wa == 0 || wb == 0) return {};
    const std::size_t w = wa + wb;
    std::vector<int> acc(w, 0);  // LSB-first partial products
    for (std::size_t i = 0; i < wa; ++i) {
        if (!bit(a[wa - 1 - i])) continue;
        for (std::size_t j = 0; j < wb; ++j) {
            if (bit(b[wb - 1 - j])) acc[i + j] += 1;
        }
    }
    for (std::size_t k = 0; k + 1 < w; ++k) {
        acc[k + 1] += acc[k] >> 1;
        acc[k] &= 1;
    }
    acc[w - 1] &= 1;
    std::vector<int> out(w, 0);
    for (std::size_t k = 0; k < w; ++k) out[k] = acc[w - 1 - k];
    return out;
}

std::vector<int> compareBinary(const std::vector<int>& a, const std::vector<int>& b) {
    const std::size_t wa = a.size();
    const std::size_t wb = b.size();
    const std::size_t w = std::max(wa, wb);
    for (std::size_t i = 0; i < w; ++i) {
        const int ba = (i < w - wa) ? 0 : bit(a[i - (w - wa)]);
        const int bb = (i < w - wb) ? 0 : bit(b[i - (w - wb)]);
        if (ba != bb) return ba > bb ? std::vector<int>{1, 0, 0} : std::vector<int>{0, 0, 1};
    }
    return {0, 1, 0};
}

std::vector<int> priorityEncoder(const std::vector<int>& requests) {
    if (requests.empty() || requests.size() > 65536) return {};
    const int n = static_cast<int>(requests.size());
    int width = 1;
    while ((1 << width) < n) ++width;
    std::vector<int> out(static_cast<std::size_t>(width) + 1, 0);
    int active = -1;
    for (int i = 0; i < n; ++i) {
        if (bit(requests[static_cast<std::size_t>(i)])) {
            active = i;
            break;
        }
    }
    if (active < 0) return out;
    out[0] = 1;
    for (int b = 0; b < width; ++b) {
        out[static_cast<std::size_t>(width - b)] = (active >> b) & 1;
    }
    return out;
}

namespace {

// segments {a,b,c,d,e,f,g} for digits 0..9 (active-high)
const int kSevenSeg[10][7] = {
    {1, 1, 1, 1, 1, 1, 0},  // 0
    {0, 1, 1, 0, 0, 0, 0},  // 1
    {1, 1, 0, 1, 1, 0, 1},  // 2
    {1, 1, 1, 1, 0, 0, 1},  // 3
    {0, 1, 1, 0, 0, 1, 1},  // 4
    {1, 0, 1, 1, 0, 1, 1},  // 5
    {1, 0, 1, 1, 1, 1, 1},  // 6
    {1, 1, 1, 0, 0, 0, 0},  // 7
    {1, 1, 1, 1, 1, 1, 1},  // 8
    {1, 1, 1, 1, 0, 1, 1},  // 9
};

} // namespace

std::vector<int> bcdToSevenSeg(int digit, bool commonAnode) {
    if (digit < 0 || digit > 9) return {};
    std::vector<int> out(7, 0);
    for (int i = 0; i < 7; ++i) {
        const int active = kSevenSeg[digit][i];
        out[static_cast<std::size_t>(i)] = commonAnode ? !active : active;
    }
    return out;
}

int sevenSegToBcd(const std::vector<int>& segments, bool commonAnode) {
    if (segments.size() != 7) return -1;
    for (int d = 0; d < 10; ++d) {
        bool match = true;
        for (int i = 0; i < 7; ++i) {
            const int want = commonAnode ? !kSevenSeg[d][i] : kSevenSeg[d][i];
            if (bit(segments[static_cast<std::size_t>(i)]) != want) {
                match = false;
                break;
            }
        }
        if (match) return d;
    }
    return -1;
}

// ============================================================================
// Sequential counters and shift registers
// ============================================================================

ShiftRegister clockShift(ShiftRegister state, int serialIn, int clock) {
    if (state.bits.empty()) state.bits.assign(1, 0);
    const int clk = bit(clock);
    const bool rise = (clk == 1 && state.lastClock == 0);
    if (rise) {
        for (std::size_t i = 0; i + 1 < state.bits.size(); ++i) {
            state.bits[i] = bit(state.bits[i + 1]);
        }
        state.bits.back() = bit(serialIn);
    }
    state.lastClock = clk;
    return state;
}

Counter clockCounter(Counter state, int clock, int enable, int reset) {
    state.bits = std::max(1, std::min(16, state.bits));
    const int mask = (1 << state.bits) - 1;
    state.value &= mask;
    const int clk = bit(clock);
    const bool rise = (clk == 1 && state.lastClock == 0);
    if (rise) {
        if (bit(reset)) state.value = 0;
        else if (bit(enable)) state.value = (state.value + 1) & mask;
    }
    state.lastClock = clk;
    return state;
}

int bitsToInt(const std::vector<int>& bits) {
    const std::size_t n = bits.size();
    const std::size_t start = n > 31 ? n - 31 : 0;
    int v = 0;
    for (std::size_t i = start; i < n; ++i) v = (v << 1) | bit(bits[i]);
    return v;
}

// ============================================================================
// Gate-level netlist simulation
// ============================================================================

LogicCircuit::LogicCircuit(int netCount)
    : netValues_(netCount > 0 ? static_cast<std::size_t>(netCount) : 0, 0) {}

int LogicCircuit::addGate(Gate type, const std::vector<int>& inputs, int output, int delay) {
    if (inputs.empty() || output < 0 || output >= netCount()) return -1;
    for (int in : inputs) {
        if (in < 0 || in >= netCount()) return -1;
    }
    GateInst g;
    g.type = type;
    g.inputs = inputs;
    g.output = output;
    g.delay = std::max(0, delay);
    gates_.push_back(std::move(g));
    return static_cast<int>(gates_.size()) - 1;
}

bool LogicCircuit::setInput(int net, int value) {
    if (net < 0 || net >= netCount()) return false;
    netValues_[static_cast<std::size_t>(net)] = bit(value);
    return true;
}

bool LogicCircuit::settle(int maxIterations) {
    if (maxIterations <= 0) return false;
    for (int iter = 0; iter < maxIterations; ++iter) {
        bool changed = false;
        for (const GateInst& g : gates_) {
            std::vector<int> vals;
            vals.reserve(g.inputs.size());
            for (int in : g.inputs) vals.push_back(netValues_[static_cast<std::size_t>(in)]);
            const int out = evalGate(g.type, vals);
            if (out != netValues_[static_cast<std::size_t>(g.output)]) {
                netValues_[static_cast<std::size_t>(g.output)] = out;
                changed = true;
            }
        }
        if (!changed) {
            events_.clear();  // settled state overrides pending transitions
            return true;
        }
    }
    return false;
}

void LogicCircuit::step() {
    ++time_;
    // 1. apply due events (later insertions win for the same net)
    std::vector<Event> pending;
    pending.reserve(events_.size());
    for (const Event& e : events_) {
        if (e.time <= time_) {
            netValues_[static_cast<std::size_t>(e.net)] = bit(e.value);
        } else {
            pending.push_back(e);
        }
    }
    events_.swap(pending);
    // 2. evaluate gates; delay-0 changes iterate to a fixed point this tick
    for (int pass = 0; pass <= gateCount(); ++pass) {
        bool immediateChange = false;
        for (const GateInst& g : gates_) {
            std::vector<int> vals;
            vals.reserve(g.inputs.size());
            for (int in : g.inputs) vals.push_back(netValues_[static_cast<std::size_t>(in)]);
            const int out = evalGate(g.type, vals);
            const int current = netValues_[static_cast<std::size_t>(g.output)];
            if (out == current) continue;
            if (g.delay == 0) {
                netValues_[static_cast<std::size_t>(g.output)] = out;
                immediateChange = true;
                continue;
            }
            bool duplicate = false;
            for (const Event& e : events_) {
                if (e.net == g.output && e.value == out && e.time == time_ + g.delay) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate) events_.push_back(Event{time_ + g.delay, g.output, out});
        }
        if (!immediateChange) break;
    }
}

bool LogicCircuit::hasPendingEvents() const { return !events_.empty(); }

int LogicCircuit::netValue(int net) const {
    if (net < 0 || net >= netCount()) return 0;
    return netValues_[static_cast<std::size_t>(net)];
}

} // namespace digital
} // namespace cao2
