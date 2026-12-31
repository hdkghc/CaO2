/** @file tests/test_circuit_analog.cpp
 *  @brief Tests for the analog circuit module (helpers + MNA DC/AC/transient)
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
#include <cmath>
#include <complex>
#include <iostream>
#include <string>
#include <vector>

#include "cao2/circuit/circuit.hpp"

using namespace cao2::circuit;

static int g_fail = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n";     \
            ++g_fail;                                                        \
        }                                                                    \
    } while (0)

#define CHECK_NEAR(got, want, tol)                                            \
    do {                                                                      \
        const double g_ = (got);                                              \
        const double w_ = (want);                                             \
        if (!(std::fabs(g_ - w_) <= (tol))) {                                 \
            std::cerr << "FAIL line " << __LINE__ << ": " #got " = " << g_    \
                      << " want " << w_ << " (tol " << (tol) << ")\n";        \
            ++g_fail;                                                         \
        }                                                                     \
    } while (0)

static const double kPi = 3.14159265358979323846;

int main() {
    // ---- version ----
    CHECK(std::string(version()).rfind("circuit", 0) == 0);

    // ---- series / parallel equivalents ----
    CHECK_NEAR(seriesResistance({1, 2, 3}), 6.0, 1e-12);
    CHECK_NEAR(seriesResistance({1, -1}), 0.0, 1e-12);
    CHECK_NEAR(parallelResistance({2, 2}), 1.0, 1e-12);
    CHECK_NEAR(parallelResistance({1000, 2000}), 666.6666666667, 1e-6);
    CHECK_NEAR(parallelResistance({0}), 0.0, 1e-12);
    CHECK_NEAR(parallelCapacitance({1e-6, 2e-6}), 3e-6, 1e-15);
    CHECK_NEAR(seriesCapacitance({1e-6, 1e-6}), 0.5e-6, 1e-15);
    CHECK_NEAR(seriesInductance({1e-3, 2e-3}), 3e-3, 1e-15);
    CHECK_NEAR(parallelInductance({1e-3, 1e-3}), 0.5e-3, 1e-15);

    // ---- dividers / power ----
    CHECK_NEAR(voltageDivider(10, 1000, 2000), 6.6666666667, 1e-9);
    CHECK_NEAR(currentDivider(3, 100, 200), 2.0, 1e-12);
    CHECK_NEAR(currentDivider(3, 0, 200), 0.0, 1e-12);
    CHECK_NEAR(dcPower(2, 3), 6.0, 1e-12);
    CHECK_NEAR(rmsFromPeak(10), 7.0710678119, 1e-9);

    // ---- first-order transient (analytic) ----
    CHECK_NEAR(rcTimeConstant(1000, 1e-6), 1e-3, 1e-12);
    CHECK_NEAR(rcStep(5, 1000, 1e-6, 1e-3), 5.0 * (1.0 - std::exp(-1.0)), 1e-12);
    CHECK_NEAR(rcStep(5, 0, 1e-6, 1e-3), 0.0, 1e-12);
    CHECK_NEAR(rcDischarge(5, 1000, 1e-6, 1e-3), 5.0 * std::exp(-1.0), 1e-12);
    CHECK_NEAR(rlTimeConstant(10, 1e-3), 1e-4, 1e-12);
    CHECK_NEAR(rlStep(10, 10, 1e-3, 1e-4), 1.0 - std::exp(-1.0), 1e-12);
    CHECK_NEAR(rlDecay(2, 10, 1e-3, 1e-4), 2.0 * std::exp(-1.0), 1e-12);

    // ---- AC / RLC helpers ----
    CHECK_NEAR(capacitiveReactance(1e-6, 1000), 1.0 / (2 * kPi * 1000 * 1e-6), 1e-9);
    CHECK_NEAR(inductiveReactance(0.1, 1000), 2 * kPi * 1000 * 0.1, 1e-9);
    // f = 1/(2*pi) -> omega = 1; R=3, XL=4, no cap -> |Z|=5, phase=53.13 deg
    const double f1 = 1.0 / (2 * kPi);
    CHECK_NEAR(inductiveReactance(4, f1), 4.0, 1e-12);
    CHECK_NEAR(impedance(3, f1, 0, 4), 5.0, 1e-12);
    CHECK_NEAR(impedancePhaseDeg(3, f1, 0, 4), 53.1301023542, 1e-6);
    {
        const std::complex<double> z = impedanceComplex(3, f1, 0, 4);
        CHECK_NEAR(z.real(), 3.0, 1e-12);
        CHECK_NEAR(z.imag(), 4.0, 1e-12);
    }
    // LC tank resonance
    CHECK_NEAR(resonantFrequency(1e-3, 1e-6), 1.0 / (2 * kPi * std::sqrt(1e-9)), 1e-9);
    CHECK_NEAR(seriesRlcQuality(10, 1e-3, 1e-6), 0.1 * std::sqrt(1e3), 1e-9);
    CHECK_NEAR(seriesRlcDampingRatio(10, 1e-3, 1e-6), 5.0 * std::sqrt(1e-3), 1e-9);
    CHECK_NEAR(parallelRlcQuality(1000, 1e-3, 1e-6), 1000.0 * std::sqrt(1e-3), 1e-9);
    CHECK_NEAR(cutoffFrequencyRC(1000, 1e-6), 1.0 / (2 * kPi * 1e-3), 1e-9);
    CHECK_NEAR(cutoffFrequencyRL(10, 1e-3), 10.0 / (2 * kPi * 1e-3), 1e-9);

    // ---- DC MNA: resistive divider ----
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 10.0),
            resistor(1, 2, 1000.0),
            resistor(2, 0, 2000.0),
        };
        const std::vector<double> v = dcSolve(elems, 2);
        CHECK(v.size() == 3);
        if (v.size() == 3) {
            CHECK_NEAR(v[0], 0.0, 1e-12);
            CHECK_NEAR(v[1], 10.0, 1e-9);
            CHECK_NEAR(v[2], 6.6666666667, 1e-6);
        }
    }

    // ---- DC MNA: current source into a resistor ----
    {
        const std::vector<Element> elems = {
            currentSource(1, 0, 2.0),
            resistor(1, 0, 50.0),
        };
        const std::vector<double> v = dcSolve(elems, 1);
        CHECK(v.size() == 2);
        if (v.size() == 2) CHECK_NEAR(v[1], 100.0, 1e-9);
    }

    // ---- DC: inductor short, capacitor open ----
    {
        const std::vector<Element> withL = {
            voltageSource(1, 0, 5.0),
            resistor(1, 2, 10.0),
            inductor(2, 0, 1e-3),
        };
        const std::vector<double> vL = dcSolve(withL, 2);
        CHECK(vL.size() == 3);
        if (vL.size() == 3) CHECK_NEAR(vL[2], 0.0, 1e-9);

        const std::vector<Element> withC = {
            voltageSource(1, 0, 5.0),
            resistor(1, 2, 1000.0),
            capacitor(2, 0, 1e-6),
        };
        const std::vector<double> vC = dcSolve(withC, 2);
        CHECK(vC.size() == 3);
        if (vC.size() == 3) CHECK_NEAR(vC[2], 5.0, 1e-9);
    }

    // ---- DC: balanced Wheatstone bridge ----
    {
        const std::vector<Element> bridge = {
            voltageSource(1, 0, 12.0),
            resistor(1, 2, 1000.0),
            resistor(1, 3, 1000.0),
            resistor(2, 0, 1000.0),
            resistor(3, 0, 1000.0),
            resistor(2, 3, 1000.0),
        };
        const std::vector<double> v = dcSolve(bridge, 3);
        CHECK(v.size() == 4);
        if (v.size() == 4) {
            CHECK_NEAR(v[2], 6.0, 1e-9);
            CHECK_NEAR(v[3], 6.0, 1e-9);
        }
    }

    // ---- DC: voltage source between two non-ground nodes ----
    {
        const std::vector<Element> elems = {
            voltageSource(1, 2, 4.0),
            voltageSource(2, 0, 2.0),
            resistor(1, 0, 1000.0),
        };
        const std::vector<double> v = dcSolve(elems, 2);
        CHECK(v.size() == 3);
        if (v.size() == 3) {
            CHECK_NEAR(v[1], 6.0, 1e-9);
            CHECK_NEAR(v[2], 2.0, 1e-9);
        }
    }

    // ---- DC: VCVS (ideal controlled source) ----
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 5.0),
            vcvs(2, 0, 1, 0, 2.0),
            resistor(2, 0, 1000.0),
        };
        const std::vector<double> v = dcSolve(elems, 2);
        CHECK(v.size() == 3);
        if (v.size() == 3) CHECK_NEAR(v[2], 10.0, 1e-9);
    }

    // ---- DC: inverting op-amp modelled with a high-gain VCVS ----
    {
        // Vin=1V -> Rin=1k -> node2 (V-); Rf=10k node2->node3 (out);
        // V+ = ground; VCVS out = 1e5*(0 - V(node2))
        const std::vector<Element> elems = {
            voltageSource(1, 0, 1.0),
            resistor(1, 2, 1000.0),
            resistor(2, 3, 10000.0),
            vcvs(3, 0, 0, 2, 1e5),
        };
        const std::vector<double> v = dcSolve(elems, 3);
        CHECK(v.size() == 4);
        if (v.size() == 4) CHECK_NEAR(v[3], -10.0, 1e-2);
    }

    // ---- DC: singular / invalid circuits ----
    {
        // two conflicting voltage sources in parallel
        const std::vector<Element> conflict = {voltageSource(1, 0, 1.0), voltageSource(1, 0, 2.0)};
        CHECK(dcSolve(conflict, 1).empty());
        // floating node (resistor between two floating nodes)
        const std::vector<Element> floating = {resistor(1, 2, 100.0)};
        CHECK(dcSolve(floating, 2).empty());
        // invalid values / node indices
        CHECK(dcSolve({resistor(1, 0, -5.0)}, 1).empty());
        CHECK(dcSolve({resistor(2, 0, 5.0)}, 1).empty());
        // empty network with no nodes is trivially solvable
        CHECK(dcSolve({}, 0).size() == 1);
    }

    // ---- Thevenin equivalent ----
    {
        const std::vector<Element> divider = {
            voltageSource(1, 0, 10.0),
            resistor(1, 2, 1000.0),
            resistor(2, 0, 2000.0),
        };
        const TheveninResult t = thevenin(divider, 2, 2, 0);
        CHECK(t.ok);
        CHECK_NEAR(t.vth, 6.6666666667, 1e-6);
        CHECK_NEAR(t.rth, 666.6666666667, 1e-4);

        const std::vector<Element> nrt = {
            currentSource(1, 0, 0.002),
            resistor(1, 0, 1000.0),
        };
        const TheveninResult t2 = thevenin(nrt, 1, 1, 0);
        CHECK(t2.ok);
        CHECK_NEAR(t2.vth, 2.0, 1e-9);
        CHECK_NEAR(t2.rth, 1000.0, 1e-6);

        CHECK(!thevenin(divider, 2, 2, 2).ok);
        CHECK(!thevenin(divider, 2, 3, 0).ok);
    }

    // ---- AC: RC low-pass at cutoff (|H| = 1/sqrt(2), phase -45 deg) ----
    {
        const double r = 1000.0;
        const double c = 1e-6;
        const double fc = cutoffFrequencyRC(r, c);
        const std::vector<Element> elems = {
            voltageSource(1, 0, 1.0),
            resistor(1, 2, r),
            capacitor(2, 0, c),
        };
        const std::vector<std::complex<double>> v = acSolve(elems, 2, fc);
        CHECK(v.size() == 3);
        if (v.size() == 3) {
            CHECK_NEAR(std::abs(v[2]), 1.0 / std::sqrt(2.0), 1e-9);
            CHECK_NEAR(std::arg(v[2]) * 180.0 / kPi, -45.0, 1e-6);
        }
        // low frequency below cutoff -> output close to input
        const std::vector<std::complex<double>> vlow = acSolve(elems, 2, fc * 0.01);
        CHECK(vlow.size() == 3);
        if (vlow.size() == 3) CHECK_NEAR(std::abs(vlow[2]), 0.99995, 1e-3);
        // invalid frequency
        CHECK(acSolve(elems, 2, 0.0).empty());
        CHECK(acSolve(elems, 2, -10.0).empty());
    }

    // ---- AC: source phase / complex phasor ----
    {
        Element src = voltageSource(1, 0, 2.0);
        src.phaseDeg = 90.0;
        const std::vector<std::complex<double>> v = acSolve({src}, 1, 100.0);
        CHECK(v.size() == 2);
        if (v.size() == 2) {
            CHECK_NEAR(v[1].real(), 0.0, 1e-12);
            CHECK_NEAR(v[1].imag(), 2.0, 1e-12);
        }
    }

    // ---- AC: series RLC at resonance (voltage across R = source, |V_C| = Q*V) ----
    {
        const double r = 10.0;
        const double l = 1e-3;
        const double c = 1e-6;
        const double f0 = resonantFrequency(l, c);
        const std::vector<Element> elems = {
            voltageSource(1, 0, 1.0),
            resistor(1, 2, r),
            inductor(2, 3, l),
            capacitor(3, 0, c),
        };
        const std::vector<std::complex<double>> v = acSolve(elems, 3, f0);
        CHECK(v.size() == 4);
        if (v.size() == 4) {
            // at resonance V_R = 1 V so node 2 is at 0 V, and |V_C| = Q = 3.1623
            CHECK_NEAR(std::abs(v[2]), 0.0, 1e-9);
            CHECK_NEAR(std::abs(v[3]), std::sqrt(l / c) / r, 1e-6);
        }
    }

    // ---- transient: RC step (trapezoidal and backward Euler) ----
    {
        const double v0 = 5.0;
        const double r = 1000.0;
        const double c = 1e-6;  // tau = 1 ms
        const double dt = 10e-6;
        const int steps = 500;  // t = 5 ms = 5 tau
        const std::vector<Element> elems = {
            voltageSource(1, 0, v0),
            resistor(1, 2, r),
            capacitor(2, 0, c),
        };
        const TransientResult tr =
            transientSolve(elems, 2, dt, steps, IntegrationMethod::Trapezoidal);
        CHECK(tr.ok);
        CHECK(tr.time.size() == static_cast<std::size_t>(steps) + 1);
        CHECK(tr.nodeVoltages.size() == 3);
        if (tr.ok && tr.nodeVoltages.size() == 3) {
            CHECK_NEAR(tr.time.front(), 0.0, 1e-15);
            CHECK_NEAR(tr.time.back(), 0.005, 1e-12);
            CHECK_NEAR(tr.nodeVoltages[2][0], 0.0, 1e-12);
            CHECK_NEAR(tr.nodeVoltages[2][steps], v0 * (1.0 - std::exp(-5.0)), 1e-2);
            // at t = 1 ms (step 100) v = V(1 - e^-1)
            CHECK_NEAR(tr.nodeVoltages[2][100], v0 * (1.0 - std::exp(-1.0)), 1e-2);
            CHECK_NEAR(tr.nodeVoltages[1][steps], v0, 1e-6);
        }
        const TransientResult trBe =
            transientSolve(elems, 2, dt, steps, IntegrationMethod::BackwardEuler);
        CHECK(trBe.ok);
        if (trBe.ok && trBe.nodeVoltages.size() == 3)
            CHECK_NEAR(trBe.nodeVoltages[2][steps], v0 * (1.0 - std::exp(-5.0)), 0.15);
    }

    // ---- transient: RL step (node 2 = V * e^{-t/tau}) ----
    {
        const double v0 = 10.0;
        const double r = 10.0;
        const double l = 1e-3;  // tau = 0.1 ms
        const double dt = 1e-6;
        const int steps = 500;  // t = 5 tau
        const std::vector<Element> elems = {
            voltageSource(1, 0, v0),
            resistor(1, 2, r),
            inductor(2, 0, l),
        };
        const TransientResult tr =
            transientSolve(elems, 2, dt, steps, IntegrationMethod::Trapezoidal);
        CHECK(tr.ok);
        if (tr.ok && tr.nodeVoltages.size() == 3) {
            CHECK_NEAR(tr.nodeVoltages[2][steps], v0 * std::exp(-5.0), 1e-2);
            // steady state: inductor current = V/R -> node 2 -> 0 V
            CHECK_NEAR(tr.nodeVoltages[2][steps], 0.0, 0.1);
        }
    }

    // ---- transient: invalid arguments ----
    {
        const std::vector<Element> rc = {
            voltageSource(1, 0, 5.0),
            resistor(1, 2, 1000.0),
            capacitor(2, 0, 1e-6),
        };
        CHECK(!transientSolve(rc, 2, 0.0, 10).ok);
        CHECK(!transientSolve(rc, 2, 1e-5, 0).ok);
        const std::vector<Element> conflict = {voltageSource(1, 0, 1.0), voltageSource(1, 0, 2.0)};
        CHECK(!transientSolve(conflict, 1, 1e-5, 3).ok);
    }

    // ---- diode helpers and nonlinear DC / transient ----
    {
        CHECK_NEAR(diodeCurrent(0.0, 1e-14, 1.0), 0.0, 1e-15);
        CHECK(diodeCurrent(0.7, 1e-14, 1.0) > 1e-3);
        CHECK(diodeCurrent(0.7, 1e-14, 1.0) < 5e-2);
        CHECK_NEAR(diodeCurrent(-1.0, 1e-14, 1.0), -1e-14, 1e-15);
        CHECK(diodeConductance(0.7, 1e-14, 1.0) > 1e-2);
    }
    // forward-biased diode in series with 1k from 5 V: drop ~ 0.69 V
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 5.0),
            resistor(1, 2, 1000.0),
            diode(2, 0),
        };
        const std::vector<double> v = dcSolve(elems, 2);
        CHECK(v.size() == 3);
        if (v.size() == 3) {
            CHECK(v[2] > 0.66);
            CHECK(v[2] < 0.72);
            // KCL: resistor current equals diode current
            CHECK_NEAR((5.0 - v[2]) / 1000.0, diodeCurrent(v[2], 1e-14, 1.0), 1e-5);
        }
        // reverse-biased diode blocks: output pulled up to 5 V
        const std::vector<Element> rev = {
            voltageSource(1, 0, 5.0),
            resistor(1, 2, 1000.0),
            diode(0, 2),
        };
        const std::vector<double> vr = dcSolve(rev, 2);
        CHECK(vr.size() == 3);
        if (vr.size() == 3) CHECK_NEAR(vr[2], 5.0, 1e-6);
        // diode model parameters (ideality) affect the drop
        CHECK(dcSolve({voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                       diode(2, 0, 1e-9, 1.0)},
                      2)
                  .size() == 3);
    }

    // half-wave rectifier (sin source + diode + RC load) via transientSolve
    {
        Element src = voltageSource(1, 0, 0.0);
        src.waveform = Waveform::Sine;
        src.sineOffset = 0.0;
        src.sineAmplitude = 5.0;
        src.sineFreq = 1000.0;
        const std::vector<Element> elems = {
            src,
            resistor(1, 2, 10.0),
            diode(2, 3),
            capacitor(3, 0, 10e-6),
            resistor(3, 0, 10000.0),
        };
        const TransientResult tr =
            transientSolve(elems, 3, 10e-6, 500, IntegrationMethod::Trapezoidal);
        CHECK(tr.ok);
        if (tr.ok && tr.nodeVoltages.size() == 4) {
            const std::vector<double>& vout = tr.nodeVoltages[3];
            double vmax = 0.0;
            for (double x : vout) vmax = std::max(vmax, x);
            CHECK(vmax > 3.5);
            CHECK(vmax < 4.5);
            CHECK(vout.back() > 3.0);
        }
    }

    if (g_fail == 0) {
        std::cout << "test_circuit_analog: all checks passed\n";
        return 0;
    }
    std::cerr << "test_circuit_analog: " << g_fail << " failure(s)\n";
    return 1;
}
