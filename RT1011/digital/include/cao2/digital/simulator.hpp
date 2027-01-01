/** @file include/cao2/digital/simulator.hpp
 *  @brief Component-level digital circuit simulator: three-valued logic,
 *         unit-delay gates, flip-flops and a tick-driven clock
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
#ifndef CAO2_DIGITAL_SIMULATOR_HPP_
#define CAO2_DIGITAL_SIMULATOR_HPP_

#include <vector>

namespace cao2 {
namespace digital {

/// Devices understood by DigitalSim. Logic levels are 0, 1 and -1 (unknown,
/// e.g. a floating net or a gate with an undriven input).
enum class LogicDevice {
    Switch,   ///< source: output pin drives `initial`; change with setSource()
    Clock,    ///< source: output toggles every `halfPeriod` ticks, starts low
    Not,      ///< 1 input, 1 output
    And,      ///< 2+ inputs, 1 output
    Or,       ///< 2+ inputs, 1 output
    Nand,     ///< 2+ inputs, 1 output
    Nor,      ///< 2+ inputs, 1 output
    Xor,      ///< 2+ inputs, 1 output
    Xnor,     ///< 2+ inputs, 1 output
    DFlipFlop,///< inputs {D, CLK}, outputs {Q, ~Q}; rising-edge, powers up Q=0
    Led,      ///< 1 input, no output (indicator only)
};

/// True for the combinational gate devices (Not/And/Or/Nand/Nor/Xor/Xnor).
bool isLogicGate(LogicDevice device);

/// Evaluate a combinational gate on three-valued inputs (-1 unknown / 0 / 1).
/// AND/NAND follow 0-dominance, OR/NOR follow 1-dominance, XOR/XNOR and NOT
/// propagate unknown. Returns -1 for unknown.
int evalLogicDevice(LogicDevice device, const std::vector<int>& inputs);

/// One element description handed to DigitalSim::addElement().
struct LogicElementSpec {
    LogicDevice device = LogicDevice::Switch;
    std::vector<int> inputs;   ///< input net indices
    std::vector<int> outputs;  ///< output net indices
    int initial = 0;           ///< Switch: initial level (0 or 1)
    int delay = 1;             ///< gate / clock-to-Q propagation delay in ticks (>= 1)
    int halfPeriod = 2;        ///< Clock: ticks per half period (>= 1)
};

/// Event-driven simulator with transport delays (default one tick per gate).
/// Nets start unknown (-1) on reset(); switches drive their level, clocks
/// start low, DFFs power up with Q=0 / ~Q=1. tick() advances simulated time
/// by one tick and drives clock edges; settle() drains pending events without
/// moving simulated time (used for combinational settling and after a switch
/// is toggled while paused).
class DigitalSim {
public:
    explicit DigitalSim(int netCount = 0);

    int netCount() const { return static_cast<int>(netValues_.size()); }
    /// Append an unknown net and return its index.
    int addNet();
    /// Validate and append an element; returns its index, or -1 on bad nets,
    /// wrong pin counts, invalid initial level or non-positive delay/period.
    int addElement(const LogicElementSpec& spec);
    int elementCount() const { return static_cast<int>(elements_.size()); }
    const LogicElementSpec& element(int index) const;

    /// Switch only: set the driven level (0/1). Schedules the net change at
    /// the current time; call settle() to propagate it immediately.
    bool setSource(int elementIndex, int value);
    /// Clock only: change the half period in ticks (>= 1); takes effect on
    /// the next tick()/reset().
    bool setClockHalfPeriod(int elementIndex, int ticks);

    /// Return to t=0: all nets unknown, sources re-driven, DFF Q=0/~Q=1,
    /// pending events cleared and combinational logic settled.
    void reset();

    /// Advance simulated time by one tick: clocks update for the new time,
    /// then every event due at or before it is applied in time order.
    void tick();

    /// Drain pending events in (time, insertion) order without advancing the
    /// clock phase, so gates with delay > 1 settle completely. Returns false
    /// if maxEvents was hit (e.g. an oscillating feedback loop); the queue
    /// then keeps the remaining events.
    bool settle(int maxEvents = 5000);

    int time() const { return time_; }
    /// Net level: -1 unknown, 0, or 1. Out-of-range nets read as -1.
    int netValue(int net) const;
    const std::vector<int>& netValues() const { return netValues_; }
    bool hasPendingEvents() const { return !events_.empty(); }
    int pendingEventCount() const { return static_cast<int>(events_.size()); }

private:
    struct Element {
        LogicElementSpec spec;
        int level = 0;     ///< Switch/Clock current driven level
        int q = 0;         ///< DFF stored state
        int outValue = -1; ///< gate output currently scheduled/applied
    };
    struct Event {
        int time = 0;
        int net = 0;
        int value = -1;
        long long seq = 0;
    };

    void schedule(int net, int value, int time);
    bool popDue(int time, Event& out);
    void applyEvent(const Event& e);
    void notifyNet(int net, int time, int oldValue, int newValue);
    int computeGate(const Element& e) const;

    std::vector<Element> elements_;
    std::vector<int> netValues_;
    std::vector<Event> events_;
    int time_ = 0;
    long long seq_ = 0;
};

} // namespace digital
} // namespace cao2
#endif
