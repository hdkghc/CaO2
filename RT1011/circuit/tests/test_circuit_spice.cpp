/** @file tests/test_circuit_spice.cpp
 *  @brief Tests for the SPICE-style netlist parser and analysis runner
 *  @author hdkghc
 *  @version 0.3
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
    // 1. Parsing
    // ======================================================================
    {
        const Netlist net = parseNetlist(
            "* resistive divider\n"
            "V1 in 0 DC 10 ; supply\n"
            "R1 in out 1k\n"
            "R2 out 0 2k\n"
            ".op\n"
            ".end\n");
        CHECK(net.ok);
        CHECK(net.nodeCount() == 2);
        CHECK(net.findNode("in") == 1);
        CHECK(net.findNode("OUT") == 2);  // case-insensitive
        CHECK(net.findNode("missing") == -1);
        CHECK(net.elements.size() == 3);
        if (net.elements.size() == 3) {
            CHECK(net.elements[0].name == "v1");
            CHECK_NEAR(net.elements[0].element.value, 10.0, 1e-12);
            CHECK(net.elements[0].element.type == ElementType::VoltageSource);
            CHECK(net.elements[1].name == "r1");
            CHECK_NEAR(net.elements[1].element.value, 1000.0, 1e-9);
            CHECK(net.elements[2].name == "r2");
            CHECK_NEAR(net.elements[2].element.value, 2000.0, 1e-9);
        }
        CHECK(net.findElement("R1") == 1);
        CHECK(net.findElement("nope") == -1);
        CHECK(net.hasOp);
    }

    // engineering suffixes and trailing unit letters
    {
        const Netlist net = parseNetlist(
            "R1 a 0 2.2meg\n"
            "C1 a 0 10u\n"
            "L1 a 0 4.7m\n"
            "R2 b 0 4.7k\n"
            "C2 b 0 100n\n"
            "R3 c 0 1kohm\n"
            "C3 c 0 2.5uF\n"
            "R4 d 0 1e3\n");
        CHECK(net.ok);
        CHECK(net.elements.size() == 8);
        if (net.elements.size() == 8) {
            CHECK_NEAR(net.elements[0].element.value, 2.2e6, 1e-3);
            CHECK_NEAR(net.elements[1].element.value, 1e-5, 1e-15);
            CHECK_NEAR(net.elements[2].element.value, 4.7e-3, 1e-15);
            CHECK_NEAR(net.elements[3].element.value, 4700.0, 1e-9);
            CHECK_NEAR(net.elements[4].element.value, 1e-7, 1e-15);
            CHECK_NEAR(net.elements[5].element.value, 1000.0, 1e-9);
            CHECK_NEAR(net.elements[6].element.value, 2.5e-6, 1e-15);
            CHECK_NEAR(net.elements[7].element.value, 1000.0, 1e-9);
        }
    }

    // source specs: DC / AC with phase / SIN / PULSE, continuation lines
    {
        const Netlist net = parseNetlist(
            "V1 in 0\n"
            "+ DC 5 AC 2 90\n"
            "+ SIN(1 0.5 1k)\n"
            "V2 a 0 PULSE(0 5 10u 1u 1u 0.5m 1m)\n"
            "I1 b 0 1m\n"
            "R1 in 0 1k\n");
        CHECK(net.ok);
        CHECK(net.elements.size() == 4);
        if (net.elements.size() == 4) {
            const SpiceElement& v1 = net.elements[0];
            CHECK_NEAR(v1.element.value, 5.0, 1e-12);
            CHECK_NEAR(v1.acMag, 2.0, 1e-12);
            CHECK_NEAR(v1.acPhaseDeg, 90.0, 1e-12);
            CHECK(v1.element.waveform == Waveform::Sine);
            CHECK_NEAR(v1.element.sineOffset, 1.0, 1e-12);
            CHECK_NEAR(v1.element.sineAmplitude, 0.5, 1e-12);
            CHECK_NEAR(v1.element.sineFreq, 1000.0, 1e-9);

            const SpiceElement& v2 = net.elements[1];
            CHECK(v2.element.waveform == Waveform::Pulse);
            CHECK_NEAR(v2.element.pulseV1, 0.0, 1e-12);
            CHECK_NEAR(v2.element.pulseV2, 5.0, 1e-12);
            CHECK_NEAR(v2.element.pulseDelay, 1e-5, 1e-15);
            CHECK_NEAR(v2.element.pulseRise, 1e-6, 1e-15);
            CHECK_NEAR(v2.element.pulseFall, 1e-6, 1e-15);
            CHECK_NEAR(v2.element.pulseWidth, 5e-4, 1e-15);
            CHECK_NEAR(v2.element.pulsePeriod, 1e-3, 1e-15);

            CHECK(net.elements[2].element.type == ElementType::CurrentSource);
            CHECK_NEAR(net.elements[2].element.value, 1e-3, 1e-15);
        }
    }

    // dependent sources E/G/F/H (F/H allow forward references)
    {
        const Netlist net = parseNetlist(
            "E1 out 0 in 0 2\n"
            "G1 out2 0 in 0 1m\n"
            "F1 out3 0 VB 2\n"
            "H1 out4 0 VB 1k\n"
            "VB in 0 5\n"
            "R1 in 0 1k\n");
        CHECK(net.ok);
        CHECK(net.elements.size() == 6);
        if (net.elements.size() == 6) {
            CHECK(net.elements[0].element.type == ElementType::Vcvs);
            CHECK_NEAR(net.elements[0].element.value, 2.0, 1e-12);
            CHECK(net.elements[1].element.type == ElementType::Vccs);
            CHECK_NEAR(net.elements[1].element.value, 1e-3, 1e-15);
            CHECK(net.elements[2].element.type == ElementType::Cccs);
            CHECK(net.elements[2].element.ctrlElem == 4);  // VB
            CHECK(net.elements[3].element.type == ElementType::Ccvs);
            CHECK(net.elements[3].element.ctrlElem == 4);
        }
    }

    // parse error reporting
    {
        const Netlist e1 = parseNetlist("R1 a 0\n");
        CHECK(!e1.ok);
        CHECK(e1.errorLine == 1);
        const Netlist e2 = parseNetlist("R1 a 0 abc\n");
        CHECK(!e2.ok);
        const Netlist e3 = parseNetlist(".unknown\n");
        CHECK(!e3.ok);
        CHECK(e3.errorLine == 1);
        const Netlist e4 = parseNetlist("X1 a 0 foo\n");
        CHECK(!e4.ok);
        const Netlist e5 = parseNetlist("+ R1 a 0 1k\n");
        CHECK(!e5.ok);
        const Netlist e6 = parseNetlist("F1 a 0 VX 2\n");
        CHECK(!e6.ok);
        CHECK(e6.errorLine == 1);
        const Netlist e7 = parseNetlist("R1 a 0 1k\nF1 b 0 R1 2\n");
        CHECK(!e7.ok);
        CHECK(e7.errorLine == 2);
        const Netlist e8 = parseNetlist("R1 a 0 1k\n.dc V1 0 10 0\n");
        CHECK(!e8.ok);
        const Netlist e9 = parseNetlist("R1 a 0 1k\n.ac foo 10 1 1k\n");
        CHECK(!e9.ok);
        const Netlist e10 = parseNetlist("R1 a 0 1k\n.tran 0 1m\n");
        CHECK(!e10.ok);
    }

    // ======================================================================
    // 2. .op operating point
    // ======================================================================
    {
        const Netlist net = parseNetlist(
            "V1 in 0 DC 10\n"
            "R1 in out 1k\n"
            "R2 out 0 2k\n"
            ".op\n"
            ".end\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.hasOp);
        CHECK_NEAR(nodeV(net, r.op, "in"), 10.0, 1e-9);
        CHECK_NEAR(nodeV(net, r.op, "out"), 6.6666666667, 1e-6);
    }

    // no analysis directive defaults to .op; BOM/uppercase tolerant
    {
        const SpiceResult r = runSpice("V1 IN 0 5\nR1 IN 0 1k\n");
        CHECK(r.ok);
        CHECK(r.hasOp);
        CHECK(r.op.size() == 2);
        if (r.op.size() == 2) CHECK_NEAR(r.op[1], 5.0, 1e-9);
    }

    // singular circuit reports failure
    {
        const SpiceResult r = runSpice("V1 a 0 1\nV2 a 0 2\n.op\n");
        CHECK(!r.ok);
        CHECK(!r.error.empty());
    }

    // ======================================================================
    // 3. .dc sweep
    // ======================================================================
    {
        const Netlist net = parseNetlist(
            "V1 in 0 DC 0\n"
            "R1 in out 1k\n"
            "R2 out 0 1k\n"
            ".dc V1 0 10 2\n"
            ".end\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.dc.size() == 6);
        if (r.dc.size() == 6) {
            CHECK_NEAR(r.dc[0].sweepValue, 0.0, 1e-12);
            CHECK_NEAR(r.dc[3].sweepValue, 6.0, 1e-12);
            CHECK_NEAR(nodeV(net, r.dc[3].nodeVoltages, "out"), 3.0, 1e-9);
            CHECK_NEAR(r.dc[5].sweepValue, 10.0, 1e-12);
            CHECK_NEAR(nodeV(net, r.dc[5].nodeVoltages, "out"), 5.0, 1e-9);
        }
    }

    // .dc with a non-source target fails
    {
        const SpiceResult r = runSpice("V1 a 0 1\nR1 a 0 1k\n.dc R1 0 5 1\n");
        CHECK(!r.ok);
    }

    // ======================================================================
    // 4. .ac sweep
    // ======================================================================
    {
        const Netlist net = parseNetlist(
            "V1 in 0 AC 1 0\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".ac lin 1 159.15494309 159.15494309\n"
            ".end\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.ac.size() == 1);
        if (r.ac.size() == 1) {
            const std::complex<double> vout = r.ac[0].nodeVoltages[net.findNode("out")];
            CHECK_NEAR(std::abs(vout), 1.0 / std::sqrt(2.0), 1e-6);
            CHECK_NEAR(std::arg(vout) * 180.0 / kPi, -45.0, 1e-4);
        }
    }

    // .ac dec point generation: 10 -> 1k, 10 points/decade -> 21 points
    {
        const Netlist net = parseNetlist(
            "V1 in 0 AC 1 0\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".ac dec 10 10 1k\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.ac.size() == 21);
        if (r.ac.size() == 21) {
            CHECK_NEAR(r.ac.front().freq, 10.0, 1e-9);
            CHECK_NEAR(r.ac.back().freq, 1000.0, 1e-6);
            // far above cutoff (159 Hz): strong attenuation
            const double mag = std::abs(r.ac.back().nodeVoltages[net.findNode("out")]);
            CHECK(mag < 0.2);
        }
    }

    // .ac lin 5 from 100 to 500 -> 5 points incl. endpoints
    {
        const Netlist net = parseNetlist(
            "V1 in 0 AC 1\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".ac lin 5 100 500\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.ac.size() == 5);
        if (r.ac.size() == 5) {
            CHECK_NEAR(r.ac[0].freq, 100.0, 1e-9);
            CHECK_NEAR(r.ac[2].freq, 300.0, 1e-9);
            CHECK_NEAR(r.ac[4].freq, 500.0, 1e-9);
        }
    }

    // AC source phase from the AC card
    {
        const Netlist net = parseNetlist(
            "V1 in 0 AC 2 90\n"
            "R1 in 0 1k\n"
            ".ac lin 1 100 100\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        if (r.ok && r.ac.size() == 1) {
            const std::complex<double> vin = r.ac[0].nodeVoltages[net.findNode("in")];
            CHECK_NEAR(vin.real(), 0.0, 1e-9);
            CHECK_NEAR(vin.imag(), 2.0, 1e-9);
        }
    }

    // ======================================================================
    // 5. .tran
    // ======================================================================
    // RC step response through the deck
    {
        const Netlist net = parseNetlist(
            "V1 in 0 DC 5\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".tran 10u 5m\n"
            ".end\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.tran.ok);
        if (r.tran.ok) {
            const int n = r.tran.nodeVoltages[net.findNode("out")].size();
            CHECK(n == 501);
            if (n == 501) {
                const auto& vout = r.tran.nodeVoltages[net.findNode("out")];
                CHECK_NEAR(vout[0], 0.0, 1e-12);
                CHECK_NEAR(vout[500], 5.0 * (1.0 - std::exp(-5.0)), 1e-2);
                CHECK_NEAR(vout[100], 5.0 * (1.0 - std::exp(-1.0)), 1e-2);
            }
        }
    }

    // PULSE source: on for 0.5 ms (tau 0.1 ms), then off
    {
        const Netlist net = parseNetlist(
            "V1 in 0 PULSE(0 5 0 1n 1n 0.5m 1m)\n"
            "R1 in out 1k\n"
            "C1 out 0 0.1u\n"
            ".tran 5u 1m\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.tran.ok);
        if (r.tran.ok) {
            const auto& vout = r.tran.nodeVoltages[net.findNode("out")];
            // t = 0.4 ms (index 80) -> nearly fully charged
            CHECK(vout[80] > 4.0);
            // t = 1 ms (index 200) -> discharged through R
            CHECK(vout[200] < 0.5);
            CHECK(vout[0] < 0.01);
        }
    }

    // SIN source through the RC low-pass: attenuated amplitude
    {
        const Netlist net = parseNetlist(
            "V1 in 0 SIN(0 1 1k)\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".tran 5u 1m\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.tran.ok);
        if (r.tran.ok) {
            const auto& vout = r.tran.nodeVoltages[net.findNode("out")];
            double vmax = 0.0;
            for (std::size_t k = 25; k < vout.size(); ++k) vmax = std::max(vmax, vout[k]);
            // expected amplitude ~ 1/sqrt(1+(2*pi*1k*1k*1u)^2) ~ 0.157
            CHECK(vmax > 0.05);
            CHECK(vmax < 0.35);
        }
    }

    // ======================================================================
    // 6. dependent sources via netlist
    // ======================================================================
    // VCVS: E1 out 0 in 0 2 with 5 V input -> 10 V
    {
        const Netlist net = parseNetlist(
            "V1 in 0 5\n"
            "E1 out 0 in 0 2\n"
            "R1 out 0 1k\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK_NEAR(nodeV(net, r.op, "out"), 10.0, 1e-9);
    }

    // VCCS: G1 0 out in 0 1m with 5 V control and 2k load -> 10 V
    {
        const Netlist net = parseNetlist(
            "V1 in 0 5\n"
            "G1 0 out in 0 1m\n"
            "R1 out 0 2k\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK_NEAR(nodeV(net, r.op, "out"), 10.0, 1e-6);
    }

    // CCCS: I(V1) = -10 mA (V1 supplies 1k load), F1 out 0 V1 2 -> out = +20 V
    {
        const Netlist net = parseNetlist(
            "V1 in 0 10\n"
            "R1 in 0 1k\n"
            "F1 out 0 V1 2\n"
            "R2 out 0 1k\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK_NEAR(nodeV(net, r.op, "out"), 20.0, 1e-6);
    }

    // CCVS: H1 out 0 V1 2k -> out = rm * I(V1) = 2k * (-10 mA) = -20 V
    {
        const Netlist net = parseNetlist(
            "V1 in 0 10\n"
            "R1 in 0 1k\n"
            "H1 out 0 V1 2k\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK_NEAR(nodeV(net, r.op, "out"), -20.0, 1e-6);
    }

    // ======================================================================
    // 7. diodes (.model + Newton-Raphson)
    // ======================================================================
    // forward diode: drop around 0.69 V
    {
        const Netlist net = parseNetlist(
            "V1 in 0 5\n"
            "R1 in out 1k\n"
            "D1 out 0 dm\n"
            ".model dm d(is=1e-14 n=1)\n"
            ".op\n");
        CHECK(net.ok);
        CHECK(net.elements.size() == 3);
        if (net.elements.size() == 3) {
            CHECK(net.elements[2].element.type == ElementType::Diode);
            CHECK_NEAR(net.elements[2].element.diodeIs, 1e-14, 1e-20);
            CHECK_NEAR(net.elements[2].element.diodeN, 1.0, 1e-12);
        }
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        if (r.ok) {
            const double vout = nodeV(net, r.op, "out");
            CHECK(vout > 0.66);
            CHECK(vout < 0.72);
            CHECK_NEAR((5.0 - vout) / 1000.0, diodeCurrent(vout, 1e-14, 1.0), 1e-5);
        }
    }

    // reverse diode: no conduction, output at supply rail
    {
        const Netlist net = parseNetlist(
            "V1 in 0 5\n"
            "R1 in out 1k\n"
            "D1 0 out\n"
            ".op\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK_NEAR(nodeV(net, r.op, "out"), 5.0, 1e-6);
    }

    // model parameters: larger Is -> smaller forward drop
    {
        const Netlist netDefault = parseNetlist(
            "V1 in 0 5\nR1 in out 1k\nD1 out 0\n.op\n");
        const Netlist netBigIs = parseNetlist(
            "V1 in 0 5\nR1 in out 1k\nD1 out 0 dm\n.model dm d(is=1e-9 n=1)\n.op\n");
        CHECK(netDefault.ok && netBigIs.ok);
        const SpiceResult r1 = runNetlist(netDefault);
        const SpiceResult r2 = runNetlist(netBigIs);
        CHECK(r1.ok && r2.ok);
        if (r1.ok && r2.ok)
            CHECK(nodeV(netBigIs, r2.op, "out") < nodeV(netDefault, r1.op, "out"));
    }

    // diode model parse errors
    {
        CHECK(!parseNetlist("D1 a 0 nomodel\n").ok);
        CHECK(!parseNetlist("D1 a 0 dm\n.model dm q(is=1e-12)\n").ok);
        CHECK(!parseNetlist("D1 a 0 dm\n.model dm d(foo=1)\n").ok);
    }

    // .dc sweep across the diode knee
    {
        const Netlist net = parseNetlist(
            "V1 in 0 0\n"
            "R1 in out 1k\n"
            "D1 out 0\n"
            ".dc V1 0 5 1\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.dc.size() == 6);
        if (r.dc.size() == 6) {
            CHECK_NEAR(nodeV(net, r.dc[0].nodeVoltages, "out"), 0.0, 1e-9);
            double prev = -1.0;
            for (const DcPoint& p : r.dc) {
                const double vout = nodeV(net, p.nodeVoltages, "out");
                CHECK(vout > prev);  // monotonic
                prev = vout;
            }
            const double v5 = nodeV(net, r.dc[5].nodeVoltages, "out");
            CHECK(v5 > 0.66);
            CHECK(v5 < 0.72);
        }
    }

    // .tran half-wave rectifier with smoothing capacitor
    {
        const Netlist net = parseNetlist(
            "V1 in 0 SIN(0 5 1k)\n"
            "RS in a 10\n"
            "D1 a out\n"
            "C1 out 0 10u\n"
            "RL out 0 10k\n"
            ".tran 10u 5m\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.tran.ok);
        if (r.tran.ok) {
            const std::vector<double>& vout = r.tran.nodeVoltages[net.findNode("out")];
            double vmax = 0.0;
            for (double x : vout) vmax = std::max(vmax, x);
            CHECK(vmax > 3.5);
            CHECK(vmax < 4.5);
            CHECK(vout.back() > 3.0);
        }
    }

    // .ac linearises the diode at the DC operating point (rd ~ 6.4 ohm)
    {
        const Netlist net = parseNetlist(
            "V1 in 0 DC 5 AC 0.01\n"
            "R1 in out 1k\n"
            "D1 out 0\n"
            ".ac lin 1 100 100\n");
        CHECK(net.ok);
        const SpiceResult r = runNetlist(net);
        CHECK(r.ok);
        CHECK(r.ac.size() == 1);
        if (r.ac.size() == 1) {
            const double vin = std::abs(r.ac[0].nodeVoltages[net.findNode("in")]);
            const double vout = std::abs(r.ac[0].nodeVoltages[net.findNode("out")]);
            CHECK_NEAR(vin, 0.01, 1e-9);
            CHECK(vout > 4e-5);
            CHECK(vout < 9e-5);
        }
    }

    // parse failure in runSpice returns error with line info
    {
        const SpiceResult r = runSpice("R1 a 0\n");
        CHECK(!r.ok);
        CHECK(r.error.find("line 1") != std::string::npos);
    }

    // ======================================================================
    // PWL / EXP sources
    // ======================================================================
    {
        const SpiceResult r = runSpice(
            "* pwl ramp\n"
            "V1 in 0 PWL(0 0 1m 5 2m 5)\n"
            "R1 in 0 1k\n"
            ".tran 0.25m 2m\n"
            ".end\n");
        CHECK(r.ok);
        CHECK(r.tran.ok);
        const int idx = r.tran.time.size() > 4 ? static_cast<int>(std::lround(0.25e-3 / 0.25e-3)) : -1;
        CHECK(idx > 0 && static_cast<std::size_t>(idx) < r.tran.time.size());
        if (idx > 0 && static_cast<std::size_t>(idx) < r.tran.time.size()) {
            // node "in" is node index 1
            CHECK_NEAR(r.tran.nodeVoltages[1][static_cast<std::size_t>(idx)], 1.25, 1e-3);
            CHECK_NEAR(r.tran.nodeVoltages[1].back(), 5.0, 1e-3);
        }
    }
    {
        const SpiceResult bad = runSpice("V1 in 0 PWL(0 0 1)\nR1 in 0 1k\n.tran 1m 2m\n.end\n");
        CHECK(!bad.ok);
        CHECK(bad.error.find("line 1") != std::string::npos);
        const SpiceResult bad2 = runSpice("V1 in 0 PWL(0)\nR1 in 0 1k\n.end\n");
        CHECK(!bad2.ok);
    }
    {
        const SpiceResult r = runSpice(
            "* exp source\n"
            "V1 in 0 EXP(0 5 0 1m 2m 1m)\n"
            "R1 in 0 1k\n"
            ".tran 0.5m 3m\n"
            ".end\n");
        CHECK(r.ok && r.tran.ok);
        const double t1 = 5.0 * (1.0 - std::exp(-1.0));
        const double t2 = 5.0 * (1.0 - std::exp(-2.0));
        const double t3 = 5.0 * (1.0 - std::exp(-3.0)) - 5.0 * (1.0 - std::exp(-1.0));
        if (r.tran.time.size() >= 7 && r.tran.nodeVoltages.size() >= 2) {
            CHECK_NEAR(r.tran.nodeVoltages[1][2], t1, 1e-3);  // t = 1 ms
            CHECK_NEAR(r.tran.nodeVoltages[1][4], t2, 1e-3);  // t = 2 ms
            CHECK_NEAR(r.tran.nodeVoltages[1][6], t3, 1e-3);  // t = 3 ms
        } else {
            CHECK(false);
        }
    }
    {
        Element e;
        e.type = ElementType::VoltageSource;
        e.value = 9.0;
        e.waveform = Waveform::Pwl;
        e.pwl = {{0.0, 0.0}, {1.0, 2.0}, {2.0, 0.0}};
        CHECK_NEAR(sourceValueAt(e, -1.0), 0.0, 1e-12);
        CHECK_NEAR(sourceValueAt(e, 0.5), 1.0, 1e-12);
        CHECK_NEAR(sourceValueAt(e, 1.5), 1.0, 1e-12);
        CHECK_NEAR(sourceValueAt(e, 5.0), 0.0, 1e-12);
        Element empty;
        empty.value = 3.0;
        empty.waveform = Waveform::Pwl;
        CHECK_NEAR(sourceValueAt(empty, 1.0), 3.0, 1e-12);
    }

    if (g_fail == 0) {
        std::cout << "test_circuit_spice: all checks passed\n";
        return 0;
    }
    std::cerr << "test_circuit_spice: " << g_fail << " failure(s)\n";
    return 1;
}
