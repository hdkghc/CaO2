/** @file src/backend.hpp
 *  @brief GTK-free backend helpers used by the GTK simulator and its tests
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
#ifndef CAO2_GUI_BACKEND_HPP_
#define CAO2_GUI_BACKEND_HPP_

#include <memory>
#include <string>
#include <vector>

namespace cao2 {
namespace gui {

/// evaluate one CAS expression (simplify + print); errors start with "ERR: "
std::string evalCas(const std::string& input);

/// parse and run a SPICE netlist; formatted node voltages and element states
std::string runCircuit(const std::string& netlistText);

/// parse whitespace/comma separated numbers; returns appended error text when
/// a token is not a finite number
std::vector<double> parseNumbers(const std::string& text, std::string* error = nullptr);

/// descriptive statistics + linear regression summary of a sample
std::string describeStats(const std::string& dataText);

/// one-line summary of a distribution: pdf, cdf, mean, variance, quantile
std::string describeDistribution(const std::string& family,
                                 const std::vector<double>& params, double x);

/// Quine-McCluskey minimal SOP: nVars, comma/space separated minterms
std::string minimizeDigital(int nVars, const std::vector<unsigned>& minterms);

/// truth table of a gate as text ("a b | out" rows); gate is one of
/// and/or/not/nand/nor/xor/xnor
std::string describeGate(const std::string& gate, int inputCount);

/// built-in SPICE example names (same set as the circuit CLI)
std::vector<std::string> circuitExampleNames();
/// netlist text of the index-th example (empty for an invalid index)
std::string circuitExample(int index);

/// Real-time (incremental) SPICE transient runner for interactive use: parses
/// a netlist, builds a step-by-step transient session from its `.tran step
/// stop` directive and records per-channel traces while the caller advances
/// it (one step, a batch, or paced by wall-clock time).
class CircuitLive {
public:
    CircuitLive();
    ~CircuitLive();
    CircuitLive(const CircuitLive&) = delete;
    CircuitLive& operator=(const CircuitLive&) = delete;

    /// Parse the netlist and configure the session (requires `.tran`).
    /// Returns false with error() set on parse / plan / setup failure.
    bool load(const std::string& netlistText);
    bool loaded() const;
    const std::string& error() const;

    /// Advance one time step and record its samples. Returns false when not
    /// loaded, already finished, or the step fails (then failed() is true).
    bool step();
    /// Advance up to maxSteps; returns the number of steps actually taken.
    int advance(int maxSteps);
    /// Wall-clock pacing: advance floor(accumulated wall time * speed / dt)
    /// steps (at most maxSteps and never past the stop time). speed = 1 means
    /// one second of circuit time per wall-clock second. Returns steps taken.
    int advanceRealtime(double elapsedWallSeconds, double speed, int maxSteps);
    /// Restart the run at t = 0 with zero state (keeps the loaded netlist).
    void reset();

    bool failed() const;
    bool finished() const;
    double dt() const;
    double stopTime() const;
    double time() const;   ///< current simulated time (end of last step)
    int nodeCount() const; ///< excluding ground
    int elementCount() const;
    int stepCount() const; ///< completed steps
    int totalSteps() const;

    /// Plot channels: V(node) for nodes 1..N, then I(element) for each
    /// element, in netlist order. Traces hold one sample per step, index 0
    /// is t = 0 (all zero).
    int channelCount() const;
    std::string channelName(int channel) const;
    const std::vector<double>& channelTrace(int channel) const;
    const std::vector<double>& timeTrace() const;

    /// Node voltage / element current formatting helpers for status display:
    /// "V(out) = 3.21 V" style summary of the latest sample of one channel
    std::string channelSummary(int channel) const;
    /// One-line run status: time, step progress, error or "已完成"
    std::string status() const;

    /// Interactive runtime tuning: elements whose value can be changed while
    /// the run is in progress — R / C / L and DC voltage/current sources
    /// (waveform-driven sources are excluded). In netlist order.
    int tunableCount() const;
    /// Label like "R1 (Ω)" / "V2 (V)"; empty for an invalid index.
    std::string tunableLabel(int index) const;
    /// Current value of the tunable element in SI units; 0 for an invalid index.
    double tunableValue(int index) const;
    /// Change one tunable value at runtime. Rejected (false) for an invalid
    /// index or value (e.g. R <= 0) without touching the run. On success the
    /// new value applies to every later step, companion history is kept and
    /// the current simulated time is recorded in markers(). Values survive
    /// reset(); load() rebuilds them from the netlist.
    bool setTunableValue(int index, double value);
    /// Simulated times (s) at which a tunable value changed since load/reset.
    std::vector<double> markers() const;

    /// Change one element value at runtime by netlist element index (order of
    /// the netlist's elements, e.g. from Schematic::toNetlist maps). Same
    /// rules as setTunableValue; works for R/C/L and DC sources.
    bool setElementValue(int elementIndex, double value);
    /// Latest solved state of one element in netlist order: voltage (pinA -
    /// pinB), current into pinA, absorbed power. False for an invalid index,
    /// or when nothing is loaded; values are zero before the first step.
    bool elementState(int elementIndex, double& voltage, double& current,
                      double& power) const;
    /// Latest terminal currents of one element in netlist order: out[0..2] are
    /// the currents entering terminals A/B/C (0 for unused terminals). Returns
    /// the terminal count, or 0 for an invalid index / before the first step.
    int elementTerminalCurrents(int elementIndex, double out[3]) const;
    /// Latest voltage of a node addressed by its SPICE name ("0"/"gnd" is
    /// always 0 V), e.g. the "n1" names in SchematicNetlist::nodeNames.
    /// False when not loaded or the name is unknown.
    bool nodeVoltage(const std::string& name, double& out) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace gui
} // namespace cao2
#endif
