/** @file tests/test_circuit_devices.cpp
 *  @brief Tests for BJT/MOSFET/JFET/switch/op-amp devices and full V/I/P info
 *  @author hdkghc
 *  @version 0.4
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
#include <cmath>
#include <complex>
#include <iostream>
#include <string>
#include <vector>

#include "cao2/circuit/circuit.hpp"
#include "cao2/circuit/spice.hpp"

using namespace cao2::circuit;
using namespace cao2::circuit::spice;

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

static double nodeV(const Netlist& net, const std::vector<double>& v, const char* name) {
    const int idx = net.findNode(name);
    if (idx < 0 || static_cast<std::size_t>(idx) >= v.size()) return NAN;
    return v[static_cast<std::size_t>(idx)];
}

int main() {
    // ======================================================================
    // 1. Detailed DC / AC / transient information
    // ======================================================================
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 10.0),
            resistor(1, 2, 1000.0),
            resistor(2, 0, 2000.0),
        };
        const DcAnalysis a = dcAnalyze(elems, 2);
        CHECK(a.ok);
        CHECK(a.nodeVoltages.size() == 3);
        CHECK(a.elements.size() == 3);
        if (a.ok && a.elements.size() == 3) {
            CHECK_NEAR(a.nodeVoltages[2], 6.6666666667, 1e-6);
            // series current 10/3000 A flows node1 -> node2 -> ground
            CHECK_NEAR(a.elements[1].voltage, 3.3333333333, 1e-6);
            CHECK_NEAR(a.elements[1].current, 10.0 / 3000.0, 1e-9);
            CHECK_NEAR(a.elements[1].power, (10.0 / 3000.0) * (10.0 / 3000.0) * 1000.0, 1e-9);
            // voltage source delivers power: absorbed power is negative
            CHECK_NEAR(a.elements[0].current, -10.0 / 3000.0, 1e-9);
            CHECK_NEAR(a.elements[0].power, -10.0 * 10.0 / 3000.0, 1e-9);
            CHECK_NEAR(a.elements[2].current, 10.0 / 3000.0, 1e-9);
            // KCL: sum of terminal currents into each node is zero
            CHECK_NEAR(a.elements[0].terminalCurrents[0] + a.elements[1].terminalCurrents[0], 0.0,
                       1e-9);
            CHECK_NEAR(a.elements[1].terminalCurrents[1] + a.elements[2].terminalCurrents[0], 0.0,
                       1e-9);
        }
        CHECK(!dcAnalyze({resistor(1, 0, -1.0)}, 1).ok);
    }

    // AC: RC low-pass element phasors
    {
        const double r = 1000.0;
        const double c = 1e-6;
        const double fc = cutoffFrequencyRC(r, c);
        const std::vector<Element> elems = {
            voltageSource(1, 0, 1.0),
            resistor(1, 2, r),
            capacitor(2, 0, c),
        };
        const AcAnalysis a = acAnalyze(elems, 2, fc);
        CHECK(a.ok);
        CHECK(a.elements.size() == 3);
        if (a.ok && a.elements.size() == 3) {
            CHECK_NEAR(std::abs(a.nodeVoltages[2]), 1.0 / std::sqrt(2.0), 1e-9);
            CHECK_NEAR(std::abs(a.elements[1].current), 1.0 / (r * std::sqrt(2.0)), 1e-9);
            CHECK_NEAR(std::abs(a.elements[1].current), std::abs(a.elements[2].current), 1e-9);
            // resistor absorbs real power, capacitor absorbs reactive (imaginary) power
            CHECK(a.elements[1].power.real() > 0.0);
            CHECK(std::fabs(a.elements[1].power.imag()) < 1e-12);
            CHECK(std::fabs(a.elements[2].power.real()) < 1e-12);
            CHECK(a.elements[2].power.imag() < 0.0);
        }
        CHECK(!acAnalyze(elems, 2, 0.0).ok);
    }

    // AC with diode: small-signal current reported (linearised at DC op)
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 5.0),
            resistor(1, 2, 1000.0),
            diode(2, 0),
        };
        AcAnalysis a = acAnalyze(elems, 2, 100.0);
        CHECK(a.ok);
        if (a.ok && a.elements.size() == 3) {
            CHECK_NEAR(std::abs(a.elements[1].current), std::abs(a.elements[2].current), 1e-12);
            CHECK(std::abs(a.elements[2].current) > 0.0);
        }
    }

    // Transient: element voltages/currents recorded over time
    {
        const double v0 = 5.0, r = 1000.0, c = 1e-6, dt = 10e-6;
        const std::vector<Element> elems = {
            voltageSource(1, 0, v0),
            resistor(1, 2, r),
            capacitor(2, 0, c),
        };
        const TransientResult tr =
            transientSolve(elems, 2, dt, 100, IntegrationMethod::Trapezoidal);
        CHECK(tr.ok);
        CHECK(tr.elementVoltages.size() == 3);
        CHECK(tr.elementCurrents.size() == 3);
        if (tr.ok && tr.elementCurrents.size() == 3) {
            CHECK(tr.elementCurrents[2].size() == 101);
            // initial capacitor current ~ V/R = 5 mA
            CHECK_NEAR(tr.elementCurrents[2][1], 5.0 / 1000.0, 2e-4);
            // after 1 tau (t = 1 ms, step 100) current = (V/R) e^-1
            CHECK_NEAR(tr.elementCurrents[2][100], (5.0 / 1000.0) * std::exp(-1.0), 2e-5);
            // resistor current == capacitor current at every recorded step
            CHECK_NEAR(tr.elementCurrents[1][50], tr.elementCurrents[2][50], 1e-6);
            CHECK_NEAR(tr.elementVoltages[2][100], tr.nodeVoltages[2][100], 1e-12);
            // voltage source supplies -i
            CHECK_NEAR(tr.elementCurrents[0][10], -tr.elementCurrents[1][10], 1e-9);
        }
    }

    // ======================================================================
    // 2. Devices via API
    // ======================================================================
    // BJT NPN operating point with base resistor
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 10.0),   // vcc
            voltageSource(2, 0, 5.0),    // bias
            resistor(2, 3, 100e3),       // rb
            resistor(1, 4, 1000.0),      // rc
            bjt(4, 3, 0, false, 1e-14, 100.0, 1.0),
        };
        const DcAnalysis a = dcAnalyze(elems, 4);
        CHECK(a.ok);
        if (a.ok && a.elements.size() == 5) {
            const double vb = a.nodeVoltages[3];
            const double vc = a.nodeVoltages[4];
            CHECK(vb > 0.6 && vb < 0.75);
            CHECK(vc > 5.0 && vc < 6.5);
            const ElementState& q = a.elements[4];
            CHECK(q.terminalCurrents.size() == 3);
            const double ic = q.terminalCurrents[0];
            const double ib = q.terminalCurrents[1];
            const double ie = q.terminalCurrents[2];
            CHECK(ic > 3e-3 && ic < 6e-3);
            CHECK_NEAR(ic / ib, 100.0, 0.5);
            CHECK_NEAR(ic + ib + ie, 0.0, 1e-9);
            CHECK_NEAR((10.0 - vc) / 1000.0, ic, 1e-6);
            // reverse junction beta influence check via scalar helper
            CHECK_NEAR(bjtCollectorCurrent(0.7, 0.0, 1e-14, 100.0, 1.0),
                       diodeCurrent(0.7, 1e-14, 1.0), 1e-6);
        }
    }

    // BJT PNP simple bias: emitter at 10 V, base at 9.3 V, collector to ground via 1k
    {
        Element q = bjt(2, 1, 3, true, 1e-14, 100.0, 1.0);
        q.nodeA = 2;  // collector
        q.nodeB = 1;  // base
        q.nodeC = 3;  // emitter
        const std::vector<Element> elems = {
            voltageSource(3, 0, 10.0),  // emitter supply
            voltageSource(1, 0, 9.3),   // base bias (VEB = 0.7 V)
            resistor(2, 0, 1000.0),     // collector load to ground
            q,
        };
        const DcAnalysis a = dcAnalyze(elems, 3);
        CHECK(a.ok);
        if (a.ok && a.elements.size() == 4) {
            const double vc = a.nodeVoltages[2];
            CHECK(vc > 0.0);
            const ElementState& qs = a.elements[3];
            CHECK(qs.current < 0.0);  // PNP collector current flows out of the collector
            CHECK_NEAR(-qs.current * 1000.0, vc, 1e-6);
            CHECK_NEAR(qs.terminalCurrents[0] + qs.terminalCurrents[1] + qs.terminalCurrents[2], 0.0,
                       1e-9);
        }
    }

    // MOSFET NMOS in saturation: Vd = 10 - 0.5*kp*(vgs-vto)^2 * RD
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 10.0),
            voltageSource(2, 0, 3.0),
            resistor(1, 3, 1000.0),
            mosfet(3, 2, 0, false, 1.0, 1e-3, 0.0),
        };
        const DcAnalysis a = dcAnalyze(elems, 3);
        CHECK(a.ok);
        if (a.ok && a.elements.size() == 4) {
            CHECK_NEAR(a.nodeVoltages[3], 8.0, 1e-6);
            CHECK_NEAR(a.elements[3].current, 2e-3, 1e-9);
            CHECK_NEAR(a.elements[3].terminalCurrents[1], 0.0, 1e-12);  // gate current
            CHECK_NEAR(a.elements[3].terminalCurrents[2], -2e-3, 1e-9);
        }
        CHECK_NEAR(mosfetDrainCurrent(2.0, 5.0, 1.0, 1e-3, 0.0), 5e-4, 1e-9);  // vov=1, 0.5*1m*1
    }

    // MOSFET PMOS: source 10 V, gate 7 V, drain to ground via 1k -> Vd = 2 V
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 10.0),
            voltageSource(2, 0, 7.0),
            resistor(3, 0, 1000.0),
            mosfet(3, 2, 1, true, -1.0, 1e-3, 0.0),  // d=3 g=2 s=1
        };
        const DcAnalysis a = dcAnalyze(elems, 3);
        CHECK(a.ok);
        if (a.ok && a.elements.size() == 4) {
            CHECK_NEAR(a.nodeVoltages[3], 2.0, 1e-5);
            CHECK_NEAR(a.elements[3].current, -2e-3, 1e-8);  // current leaves drain into load
        }
    }

    // JFET NJF: vgs=0, vto=-2, beta=1e-4 -> Id = 0.4 mA, Vd = 10 - 0.4 = 9.6 V
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 10.0),
            voltageSource(2, 0, 0.0),
            resistor(1, 3, 1000.0),
            jfet(3, 2, 0, false, -2.0, 1e-4, 0.0),
        };
        const DcAnalysis a = dcAnalyze(elems, 3);
        CHECK(a.ok);
        if (a.ok && a.elements.size() == 4) {
            CHECK_NEAR(a.nodeVoltages[3], 9.6, 1e-5);
            CHECK_NEAR(a.elements[3].current, 4e-4, 1e-9);
        }
        CHECK_NEAR(jfetDrainCurrent(0.0, 5.0, -2.0, 1e-4, 0.0), 4e-4, 1e-9);
    }

    // Voltage-controlled switch: on and off
    {
        const std::vector<Element> on = {
            voltageSource(1, 0, 10.0),
            voltageSource(2, 0, 5.0),
            vcSwitch(1, 3, 2, 0, 2.0, 1.0, 1e9),
            resistor(3, 0, 1000.0),
        };
        const DcAnalysis aon = dcAnalyze(on, 3);
        CHECK(aon.ok);
        if (aon.ok) CHECK_NEAR(aon.nodeVoltages[3], 10.0 * 1000.0 / 1001.0, 1e-6);

        const std::vector<Element> off = {
            voltageSource(1, 0, 10.0),
            voltageSource(2, 0, 0.0),
            vcSwitch(1, 3, 2, 0, 2.0, 1.0, 1e9),
            resistor(3, 0, 1000.0),
        };
        const DcAnalysis aoff = dcAnalyze(off, 3);
        CHECK(aoff.ok);
        if (aoff.ok) CHECK(aoff.nodeVoltages[3] < 1e-3);
    }

    // Ideal op-amp inverting amplifier
    {
        const std::vector<Element> elems = {
            voltageSource(1, 0, 1.0),
            resistor(1, 2, 1000.0),
            resistor(2, 3, 10000.0),
            opamp(3, 0, 0, 2, 1e6),
        };
        const DcAnalysis a = dcAnalyze(elems, 3);
        CHECK(a.ok);
        if (a.ok) CHECK_NEAR(a.nodeVoltages[3], -10.0, 1e-2);
    }

    // ======================================================================
    // 3. SPICE netlists with new cards and full result info
    // ======================================================================
    {
        const Netlist net = parseNetlist(
            "VCC vcc 0 10\n"
            "VBIAS bs 0 5\n"
            "RB bs b 100k\n"
            "RC vcc c 1k\n"
            "Q1 c b 0 qn\n"
            ".model qn npn(is=1e-14 bf=100 br=1)\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.opElements.size() == net.elements.size());
        if (r.ok && r.opElements.size() == net.elements.size()) {
            const int iq = net.findElement("q1");
            const int irc = net.findElement("rc");
            CHECK(iq >= 0 && irc >= 0);
            if (iq >= 0 && irc >= 0) {
                CHECK(r.opElements[iq].terminalCurrents.size() == 3);
                CHECK_NEAR(r.opElements[irc].current, r.opElements[iq].current, 1e-6);
                CHECK(r.opElements[irc].power > 0.0);
            }
        }
    }
    {
        const Netlist net = parseNetlist(
            "VDD vdd 0 10\n"
            "VG g 0 3\n"
            "RD vdd d 1k\n"
            "M1 d g 0 nmod\n"
            ".model nmod nmos(vto=1 kp=1m lambda=0)\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        if (r.ok) {
            CHECK_NEAR(nodeV(net, r.op, "d"), 8.0, 1e-6);
            CHECK_NEAR(r.opElements[net.findElement("m1")].current, 2e-3, 1e-9);
        }
    }
    {
        const Netlist net = parseNetlist(
            "VDD vdd 0 10\n"
            "VG g 0 0\n"
            "RD vdd d 1k\n"
            "J1 d g 0 jm\n"
            ".model jm njf(vto=-2 beta=1e-4 lambda=0)\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        if (r.ok) CHECK_NEAR(nodeV(net, r.op, "d"), 9.6, 1e-5);
    }
    {
        const Netlist net = parseNetlist(
            "V1 in 0 10\n"
            "Vc ctrl 0 5\n"
            "S1 in out ctrl 0 sw1\n"
            "R1 out 0 1k\n"
            ".model sw1 sw(ron=1 roff=1e9 vth=2)\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        if (r.ok) CHECK_NEAR(nodeV(net, r.op, "out"), 10.0 * 1000.0 / 1001.0, 1e-6);
    }
    {
        const Netlist net = parseNetlist(
            "V1 in 0 1\n"
            "R1 in n1 1k\n"
            "R2 n1 out 10k\n"
            "O1 out 0 0 n1 1e6\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        if (r.ok) CHECK_NEAR(nodeV(net, r.op, "out"), -10.0, 1e-2);
    }

    // model type mismatches are rejected with line info
    {
        CHECK(!parseNetlist("Q1 c b 0 dm\n.model dm d(is=1e-14)\n").ok);
        CHECK(!parseNetlist("M1 d g s qn\n.model qn npn()\n").ok);
        CHECK(!parseNetlist("S1 a b c 0 qn\n.model qn npn()\n").ok);
        CHECK(!parseNetlist("J1 d g s nm\n.model nm nmos(vto=1)\n").ok);
        CHECK(!parseNetlist("M1 d g s nomodel\n").ok);
    }

    // .dc and .ac result structs carry element states
    {
        const Netlist net = parseNetlist(
            "V1 in 0 0\n"
            "R1 in out 1k\n"
            "R2 out 0 1k\n"
            ".dc V1 0 4 2\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.dc.size() == 3);
        if (r.ok && r.dc.size() == 3) {
            CHECK(r.dc[2].elements.size() == 3);
            CHECK_NEAR(r.dc[2].elements[1].current, 2e-3, 1e-6);  // V1=4 -> I=2 mA
            CHECK_NEAR(r.dc[2].elements[1].power, 4e-3, 1e-6);
        }
    }
    {
        const Netlist net = parseNetlist(
            "V1 in 0 AC 1 0\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".ac lin 1 159.15494309 159.15494309\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.ac.size() == 1);
        if (r.ok && r.ac.size() == 1) {
            CHECK(r.ac[0].elements.size() == 3);
            CHECK_NEAR(std::abs(r.ac[0].elements[1].current),
                       std::abs(r.ac[0].elements[2].current), 1e-9);
        }
    }
    // .tran populates element currents
    {
        const SpiceResult r = runSpice(
            "V1 in 0 DC 5\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".tran 50u 1m\n");
        CHECK(r.ok);
        CHECK(r.tran.ok);
        if (r.tran.ok) {
            CHECK(r.tran.elementCurrents.size() == 3);
            if (r.tran.elementCurrents.size() == 3) {
                CHECK(r.tran.elementCurrents[2].size() == r.tran.time.size());
                CHECK(r.tran.elementCurrents[2][1] > 4e-3);
                CHECK(r.tran.elementCurrents[2].back() < 2.5e-3);
            }
        }
    }

    if (g_fail == 0) {
        std::cout << "test_circuit_devices: all checks passed\n";
        return 0;
    }
    std::cerr << "test_circuit_devices: " << g_fail << " failure(s)\n";
    return 1;
}
