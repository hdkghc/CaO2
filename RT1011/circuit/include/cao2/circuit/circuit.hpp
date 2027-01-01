/** @file include/cao2/circuit/circuit.hpp
 *  @brief Analog circuit simulation: scalar helpers, MNA DC/AC/transient solver
 *  @author hdkghc
 *  @version 0.5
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
#ifndef CAO2_CIRCUIT_HPP_
#define CAO2_CIRCUIT_HPP_

#include <complex>
#include <cstddef>
#include <initializer_list>
#include <utility>
#include <vector>

namespace cao2 {
namespace circuit {

/// module version string
const char* version();

// ============================================================================
// 1. Basic analog helpers (closed-form, MCU-friendly, no heap beyond vectors)
// ============================================================================

// ---- series / parallel equivalent values ----
/// sum of resistances; negative input -> 0
double seriesResistance(const std::vector<double>& ohms);
/// reciprocal of the sum of reciprocals; any r <= 0 -> 0
double parallelResistance(const std::vector<double>& ohms);
/// parallel capacitance = sum; negative -> 0
double parallelCapacitance(const std::vector<double>& farads);
/// series capacitance: 1/C = sum(1/Ci); any c <= 0 -> 0
double seriesCapacitance(const std::vector<double>& farads);
/// series inductance = sum; negative -> 0
double seriesInductance(const std::vector<double>& henries);
/// parallel inductance: 1/L = sum(1/Li); any l <= 0 -> 0
double parallelInductance(const std::vector<double>& henries);

// ---- dividers / power ----
/// output of a resistive divider: vin * r2 / (r1 + r2)
double voltageDivider(double vin, double r1, double r2);
/// current through r1 when itotal splits between r1 and r2 (parallel)
double currentDivider(double itotal, double r1, double r2);
/// DC power v * i
double dcPower(double v, double i);
/// RMS value of a sine wave from its peak value
double rmsFromPeak(double peak);

// ---- first-order transient (analytic) ----
/// RC charging step response v(t) = V (1 - e^{-t/RC})
double rcStep(double v, double r, double c, double t);
/// RC discharge v(t) = V0 e^{-t/RC}
double rcDischarge(double v0, double r, double c, double t);
/// RL current step response i(t) = (V/R)(1 - e^{-Rt/L})
double rlStep(double v, double r, double l, double t);
/// RL current decay i(t) = I0 e^{-Rt/L}
double rlDecay(double i0, double r, double l, double t);
/// RC time constant R*C
double rcTimeConstant(double r, double c);
/// RL time constant L/R
double rlTimeConstant(double r, double l);

// ---- AC / phasors / RLC ----
/// capacitive reactance Xc = 1/(2*pi*f*C); 0 when c<=0 or f<=0
double capacitiveReactance(double c, double f);
/// inductive reactance XL = 2*pi*f*L; 0 when f<=0 or l<0
double inductiveReactance(double l, double f);
/// impedance magnitude |Z| for a series RLC branch
double impedance(double r, double f, double c, double l);
/// impedance phase angle in degrees (atan2(XL - XC, R))
double impedancePhaseDeg(double r, double f, double c, double l);
/// complex impedance R + j(XL - XC)
std::complex<double> impedanceComplex(double r, double f, double c, double l);
/// series resonance frequency 1/(2*pi*sqrt(L*C)); l<=0 or c<=0 -> 0
double resonantFrequency(double l, double c);
/// series RLC damping ratio zeta = (R/2)*sqrt(C/L)
double seriesRlcDampingRatio(double r, double l, double c);
/// series RLC quality factor Q = (1/R)*sqrt(L/C)
double seriesRlcQuality(double r, double l, double c);
/// parallel RLC quality factor Q = R*sqrt(C/L)
double parallelRlcQuality(double r, double l, double c);
/// RC low/high-pass cutoff frequency 1/(2*pi*R*C)
double cutoffFrequencyRC(double r, double c);
/// RL cutoff frequency R/(2*pi*L)
double cutoffFrequencyRL(double r, double l);

// ---- diode (Shockley model, thermal voltage 25.852 mV at 300 K) ----
/// diode current I = Is * (exp(V/(n*Vt)) - 1)
double diodeCurrent(double v, double saturationCurrent = 1e-14, double ideality = 1.0);
/// small-signal conductance dI/dV
double diodeConductance(double v, double saturationCurrent = 1e-14, double ideality = 1.0);

// ---- BJT / MOSFET / JFET scalar drain/collector current helpers ----
/// NPN Ebers-Moll collector current for junction voltages vbe, vbc
double bjtCollectorCurrent(double vbe, double vbc, double saturationCurrent = 1e-14,
                           double forwardBeta = 100.0, double reverseBeta = 1.0);
/// Level-1 NMOS drain current (vgs, vds relative to source)
double mosfetDrainCurrent(double vgs, double vds, double vto = 1.0, double kp = 2e-5,
                          double lambda = 0.0);
/// N-channel JFET drain current (Shockley model, vto < 0)
double jfetDrainCurrent(double vgs, double vds, double vto = -2.0, double beta = 1e-4,
                        double lambda = 0.0);

// ============================================================================
// 2. Netlist-level linear solver (Modified Nodal Analysis)
// ----------------------------------------------------------------------------
// Nodes are numbered 1..nodeCount with node 0 = ground (datum).
// Sign conventions:
//   * VoltageSource: V(nodeA) - V(nodeB) = value (DC value, or AC amplitude).
//   * CurrentSource: drives `value` amperes into nodeA and out of nodeB.
//   * Vcvs  : V(nodeA) - V(nodeB) = value * (V(ctrlA) - V(ctrlB)).
//   * Vccs  : current nodeA->nodeB = value * (V(ctrlA) - V(ctrlB)).
//   * Cccs  : current nodeA->nodeB = value * I(ctrlElem), where ctrlElem is the
//             index (in `elements`) of a VoltageSource whose branch current is
//             the controlling current.
//   * Ccvs  : V(nodeA) - V(nodeB) = value * I(ctrlElem).
//   * Diode : anode = nodeA, cathode = nodeB; Shockley model with the
//             parameters diodeIs / diodeN.
//   * Bjt   : nodeA = collector, nodeB = base, nodeC = emitter; Ebers-Moll
//             with bjtIs / bjtBf / bjtBr, pnp = true for PNP.
//   * Mosfet: nodeA = drain, nodeB = gate, nodeC = source; level-1 model with
//             mosVto (positive NMOS, negative PMOS) / mosKp / mosLambda.
//   * Jfet  : nodeA = drain, nodeB = gate, nodeC = source; Shockley model with
//             jfetVto (negative for N-channel) / jfetBeta / jfetLambda.
//   * Switch: voltage-controlled switch between nodeA/nodeB; closed when
//             V(ctrlA)-V(ctrlB) > switchVth (with switchHys hysteresis); uses
//             switchRon / switchRoff.
//   * OpAmp : ideal op-amp, output between nodeA and nodeB driven so that
//             V(nodeA)-V(nodeB) = value * (V(ctrlA)-V(ctrlB)); no rail clamp.
//   * Capacitor / Inductor: `value` is C (F) / L (H).
// Nonlinear devices (Diode/Bjt/Mosfet/Jfet) are solved with a damped
// Newton-Raphson loop; switches are resolved by iterating their state.
// acSolve linearises every nonlinear device around the DC operating point
// (small-signal model).
// dcSolve    : capacitors open, inductors short, sources at their DC value.
// acSolve    : phasors at frequency `freq` (>0); sources use amplitude `value`
//              and phase `phaseDeg`; reactances j*w*L and 1/(j*w*C).
// transientSolve: zero initial state, backward-Euler or trapezoidal companion
//              models; VoltageSource / CurrentSource follow their `waveform`
//              (DC / SINE / PULSE) evaluated at each time step.
// ============================================================================

enum class ElementType {
    Resistor,
    Capacitor,
    Inductor,
    VoltageSource,
    CurrentSource,
    Vcvs,
    Vccs,
    Cccs,
    Ccvs,
    Diode,
    Bjt,
    Mosfet,
    Jfet,
    Switch,
    OpAmp,
};

/// time-domain waveform of an independent source (ignored by DC / AC analysis)
enum class Waveform {
    Dc,     ///< constant `value`
    Sine,   ///< sineOffset + sineAmplitude * sin(2*pi*sineFreq*t)
    Pulse,  ///< SPICE PULSE(v1 v2 delay rise fall width period)
    Pwl,    ///< piecewise-linear breakpoints (t, v) in `pwl`, clamped outside
    Exp,    ///< SPICE EXP(v1 v2 td1 tau1 td2 tau2)
};

struct Element {
    ElementType type = ElementType::Resistor;
    int nodeA = 0;          ///< positive terminal / first node (0 = ground)
    int nodeB = 0;          ///< negative terminal / second node
    double value = 0.0;     ///< R(ohm) / C(F) / L(H) / V(V) / I(A) / gain / gm / rm
    double phaseDeg = 0.0;  ///< AC source phase in degrees (ignored by DC/transient)
    int ctrlA = 0;          ///< VCVS / VCCS controlling node +
    int ctrlB = 0;          ///< VCVS / VCCS controlling node -
    int ctrlElem = -1;      ///< CCCS / CCVS: index of controlling VoltageSource

    // ---- transient source waveform (VoltageSource / CurrentSource) ----
    Waveform waveform = Waveform::Dc;
    // sine: offset + amplitude * sin(2*pi*freq*t)
    double sineOffset = 0.0;
    double sineAmplitude = 0.0;
    double sineFreq = 0.0;
    // pulse: v1 v2 delay rise fall width period
    double pulseV1 = 0.0;
    double pulseV2 = 0.0;
    double pulseDelay = 0.0;
    double pulseRise = 0.0;
    double pulseFall = 0.0;
    double pulseWidth = 0.0;
    double pulsePeriod = 0.0;
    // pwl: breakpoints (time, value); linear interpolation, clamped at the ends
    std::vector<std::pair<double, double>> pwl;
    // exp: v1 + (v2-v1)*(1-exp(-(t-td1)/tau1)) charging, decays to v1 from td2
    double expV1 = 0.0;
    double expV2 = 0.0;
    double expTd1 = 0.0;
    double expTau1 = 1e-6;
    double expTd2 = 0.0;
    double expTau2 = 1e-6;

    // ---- diode model (Shockley) ----
    double diodeIs = 1e-14;  ///< saturation current (A)
    double diodeN = 1.0;     ///< ideality factor

    // ---- multi-terminal devices ----
    int nodeC = 0;          ///< third terminal: BJT emitter, MOSFET/JFET source
    bool pnp = false;       ///< true for PNP BJT / PMOS / P-channel JFET

    // ---- BJT (Ebers-Moll) ----
    double bjtIs = 1e-14;   ///< transport saturation current (A)
    double bjtBf = 100.0;   ///< forward beta
    double bjtBr = 1.0;     ///< reverse beta

    // ---- MOSFET (level 1) ----
    double mosVto = 1.0;    ///< threshold voltage (NMOS +, PMOS -)
    double mosKp = 2e-5;    ///< transconductance parameter (A/V^2)
    double mosLambda = 0.0; ///< channel-length modulation (1/V)

    // ---- JFET (Shockley) ----
    double jfetVto = -2.0;  ///< pinch-off voltage (negative for N-channel)
    double jfetBeta = 1e-4; ///< transconductance parameter (A/V^2)
    double jfetLambda = 0.0;

    // ---- voltage-controlled switch ----
    double switchRon = 1.0;   ///< on resistance (ohm)
    double switchRoff = 1e9;  ///< off resistance (ohm)
    double switchVth = 0.5;   ///< threshold control voltage (V)
    double switchHys = 0.0;   ///< hysteresis half-band (V)
};

/// element factory helpers (aggregate construction sugar)
Element resistor(int a, int b, double ohms);
Element capacitor(int a, int b, double farads);
Element inductor(int a, int b, double henries);
Element voltageSource(int a, int b, double volts);
Element currentSource(int a, int b, double amps);
Element vcvs(int a, int b, int ctrlA, int ctrlB, double gain);
Element vccs(int a, int b, int ctrlA, int ctrlB, double gm);
Element cccs(int a, int b, int ctrlElem, double gain);
Element ccvs(int a, int b, int ctrlElem, double rm);
/// diode: anode = a, cathode = b
Element diode(int a, int b, double saturationCurrent = 1e-14, double ideality = 1.0);
/// BJT: c = collector, b = base, e = emitter
Element bjt(int c, int b, int e, bool pnp = false, double saturationCurrent = 1e-14,
            double forwardBeta = 100.0, double reverseBeta = 1.0);
/// MOSFET level 1: d = drain, g = gate, s = source
Element mosfet(int d, int g, int s, bool pmos = false, double vto = 1.0, double kp = 2e-5,
               double lambda = 0.0);
/// JFET: d = drain, g = gate, s = source
Element jfet(int d, int g, int s, bool pchannel = false, double vto = -2.0,
             double beta = 1e-4, double lambda = 0.0);
/// voltage-controlled switch between a and b, controlled by V(ctrlA)-V(ctrlB)
Element vcSwitch(int a, int b, int ctrlA, int ctrlB, double vth = 0.5, double ron = 1.0,
                 double roff = 1e9, double hys = 0.0);
/// ideal op-amp: output V(a)-V(b) = gain * (V(ctrlA)-V(ctrlB))
Element opamp(int a, int b, int ctrlA, int ctrlB, double gain = 1e6);

/// instantaneous value of an independent source's waveform at time t
double sourceValueAt(const Element& e, double t);

// ============================================================================
// Detailed analysis results (node voltages + every element's V/I/P)
// ============================================================================

/// Fixed-capacity terminal current list (at most 3 terminals per device:
/// 2 for two-terminal elements, 3 for BJT / MOSFET / JFET). Inline storage
/// avoids one heap allocation per element state per analysis point, which
/// dominates memory and time in large .dc / .ac sweeps.
struct TerminalCurrents {
    double values[3] = {0.0, 0.0, 0.0};
    unsigned char count = 0;

    std::size_t size() const { return count; }
    bool empty() const { return count == 0; }
    void clear() { count = 0; }
    void push_back(double v) {
        if (count < 3) values[count++] = v;
    }
    double operator[](std::size_t i) const { return i < count ? values[i] : 0.0; }
    double& operator[](std::size_t i) { return values[i < 3 ? i : 0]; }
    const double* begin() const { return values; }
    const double* end() const { return values + count; }
    TerminalCurrents& operator=(std::initializer_list<double> list) {
        count = 0;
        for (double v : list) push_back(v);
        return *this;
    }
    TerminalCurrents& operator=(const std::vector<double>& vec) {
        count = 0;
        for (double v : vec) push_back(v);
        return *this;
    }
};

/// Electrical state of one element at an operating point.
/// Sign convention: `current` is the current flowing into nodeA through the
/// element (passive sign convention), `voltage = V(nodeA) - V(nodeB)` and
/// `power` is the absorbed power (sum over all terminals for multi-terminal
/// devices). `terminalCurrents` holds the current entering each terminal in
/// order [nodeA, nodeB, (nodeC)].
struct ElementState {
    double voltage = 0.0;
    double current = 0.0;
    double power = 0.0;
    TerminalCurrents terminalCurrents;
};

struct DcAnalysis {
    bool ok = false;
    std::vector<double> nodeVoltages;      ///< size nodeCount+1, [0] = 0 V
    std::vector<ElementState> elements;    ///< one entry per element
};

/// Full DC operating point (Newton-solved when nonlinear devices are present).
DcAnalysis dcAnalyze(const std::vector<Element>& elements, int nodeCount);

struct AcElementState {
    std::complex<double> voltage{0.0, 0.0};
    std::complex<double> current{0.0, 0.0};  ///< phasor into nodeA
    std::complex<double> power{0.0, 0.0};    ///< absorbed complex power V*conj(I)
};

struct AcAnalysis {
    bool ok = false;
    std::vector<std::complex<double>> nodeVoltages;
    std::vector<AcElementState> elements;
};

/// Full AC steady state at `freq` (Hz); nonlinear devices are linearised at
/// the DC operating point.
AcAnalysis acAnalyze(const std::vector<Element>& elements, int nodeCount, double freq);

/// AC analysis with an explicit DC operating point (node voltages size
/// nodeCount+1) used to linearise nonlinear devices / resolve switches. Useful
/// when the AC source amplitudes differ from the DC source values.
AcAnalysis acAnalyzeFromOp(const std::vector<Element>& elements, int nodeCount, double freq,
                           const std::vector<double>& dcOpNodeVoltages);

/// DC operating point: node voltages (size nodeCount+1, [0] = 0 V).
/// Returns an empty vector when the circuit is invalid or singular.
std::vector<double> dcSolve(const std::vector<Element>& elements, int nodeCount);

/// AC steady state at frequency `freq` (Hz): complex node voltages
/// (size nodeCount+1, [0] = 0). Empty on invalid/singular/freq <= 0.
std::vector<std::complex<double>> acSolve(const std::vector<Element>& elements,
                                          int nodeCount, double freq);

enum class IntegrationMethod {
    BackwardEuler,
    Trapezoidal,
};

struct TransientResult {
    bool ok = false;
    std::vector<double> time;                       ///< time points t = 0..steps*dt
    std::vector<std::vector<double>> nodeVoltages;  ///< [node][time index]
    std::vector<std::vector<double>> elementVoltages;  ///< [element][time index]
    std::vector<std::vector<double>> elementCurrents;  ///< [element][time index]
};

/// Transient analysis of a linear circuit with zero initial state.
/// `dt` > 0, `steps` >= 1; independent sources are evaluated from their
/// waveform at t = k*dt (DC sources apply a step at t = 0+).
/// time[0] = 0 with all node voltages 0 (initial state), samples at t = k*dt.
TransientResult transientSolve(const std::vector<Element>& elements, int nodeCount,
                               double dt, int steps,
                               IntegrationMethod method = IntegrationMethod::Trapezoidal);

/// Incremental transient simulation for real-time / interactive use.
///
/// Holds the companion-model history (capacitor voltages, inductor currents,
/// switch states) so the caller can advance one time step at a time instead
/// of running the whole time range in one batch. Results are identical to
/// transientSolve for the same elements, dt, method and step index.
/// Element values / waveforms may be changed between steps, and reset()
/// restarts from t = 0.
class TransientSession {
public:
    TransientSession() = default;
    /// Configure the session (same validity rules as transientSolve:
    /// dt > 0 and valid elements). Check valid() afterwards.
    TransientSession(const std::vector<Element>& elements, int nodeCount, double dt,
                     IntegrationMethod method = IntegrationMethod::Trapezoidal);

    /// (Re)configure; returns valid(). Resets step count and all history.
    bool configure(const std::vector<Element>& elements, int nodeCount, double dt,
                   IntegrationMethod method = IntegrationMethod::Trapezoidal);

    /// true when configured with a solvable circuit (dt > 0, valid elements)
    bool valid() const { return valid_; }
    double dt() const { return dt_; }
    int step() const { return step_; }  ///< completed steps
    double time() const;                ///< step() * dt()

    /// Advance one time step. Returns false on a singular / unsolvable
    /// circuit without changing the current state: step(), nodeVoltages()
    /// and elementStates() stay at the last good step.
    bool advance();

    /// Node voltages at the current step (size nodeCount + 1, [0] = 0 V);
    /// all zero before the first advance().
    const std::vector<double>& nodeVoltages() const { return nodeVoltages_; }
    /// Per-element V/I/P/terminal currents at the current step.
    const std::vector<ElementState>& elementStates() const { return states_; }

    /// Change one element's `value` at runtime (R/C/L or DC source value).
    /// Rejected (false) for an invalid index or a value that would make the
    /// circuit invalid (e.g. R <= 0). Companion history is kept.
    bool setElementValue(int index, double value);
    /// Replace one whole element at runtime (e.g. a new source waveform).
    /// Rejected (false) for an invalid index / element; changing the type
    /// clears that element's companion history.
    bool setElement(int index, const Element& e);

    /// Restart from t = 0 with zero initial state, keeping the current
    /// elements (including runtime edits) and configuration.
    void reset();

private:
    std::vector<Element> elements_;
    int nodeCount_ = 0;
    double dt_ = 0.0;
    IntegrationMethod method_ = IntegrationMethod::Trapezoidal;
    int step_ = 0;
    bool valid_ = false;
    std::vector<double> sV_;  ///< per-element companion history voltage
    std::vector<double> sI_;  ///< per-element companion history current
    std::vector<char> sw_;    ///< per-element switch state
    std::vector<double> prevV_;  ///< node voltages at the previous step (Newton guess)
    std::vector<double> nodeVoltages_;
    std::vector<ElementState> states_;
};

struct TheveninResult {
    bool ok = false;
    double vth = 0.0;  ///< open-circuit voltage V(outA) - V(outB)
    double rth = 0.0;  ///< equivalent resistance seen from outA/outB
};

/// Thevenin equivalent of the linear network between outA and outB
/// (independent sources deactivated: voltage sources shorted, current
/// sources opened; dependent sources kept).
TheveninResult thevenin(const std::vector<Element>& elements, int nodeCount,
                        int outA, int outB);

} // namespace circuit
} // namespace cao2
#endif
