/** @file tests/test_circuit_realtime.cpp
 *  @brief Tests for the incremental transient session (real-time stepping)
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
#include <cmath>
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

// Step a session to the end and compare every sample with the batch solver.
static bool matchesBatch(const std::vector<Element>& elems, int nodeCount, double dt, int steps,
                         IntegrationMethod method) {
    const TransientResult batch = transientSolve(elems, nodeCount, dt, steps, method);
    if (!batch.ok) return false;
    TransientSession s(elems, nodeCount, dt, method);
    if (!s.valid()) return false;
    if (s.step() != 0 || s.time() != 0.0) return false;
    if (s.nodeVoltages().size() != static_cast<std::size_t>(nodeCount) + 1) return false;
    if (s.elementStates().size() != elems.size()) return false;
    for (double v : s.nodeVoltages())
        if (v != 0.0) return false;
    for (int k = 1; k <= steps; ++k) {
        if (!s.advance()) return false;
        if (s.step() != k) return false;
        if (std::fabs(s.time() - batch.time[static_cast<std::size_t>(k)]) > 1e-15) return false;
        for (int n = 0; n <= nodeCount; ++n) {
            if (std::fabs(s.nodeVoltages()[static_cast<std::size_t>(n)] -
                          batch.nodeVoltages[static_cast<std::size_t>(n)]
                                            [static_cast<std::size_t>(k)]) > 1e-12)
                return false;
        }
        for (std::size_t i = 0; i < elems.size(); ++i) {
            if (std::fabs(s.elementStates()[i].voltage -
                          batch.elementVoltages[i][static_cast<std::size_t>(k)]) > 1e-9)
                return false;
            if (std::fabs(s.elementStates()[i].current -
                          batch.elementCurrents[i][static_cast<std::size_t>(k)]) > 1e-12)
                return false;
        }
    }
    return true;
}

int main() {
    // ---- configuration validation ----
    {
        std::vector<Element> rc = {voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                                   capacitor(2, 0, 1e-6)};
        TransientSession badDt(rc, 2, 0.0);
        CHECK(!badDt.valid());
        CHECK(!badDt.advance());
        CHECK(badDt.nodeVoltages().empty());

        TransientSession negDt(rc, 2, -1e-4);
        CHECK(!negDt.valid());

        TransientSession badR({resistor(1, 0, 0.0)}, 1, 1e-4);
        CHECK(!badR.valid());

        TransientSession badNode(rc, 1, 1e-4);
        CHECK(!badNode.valid());

        TransientSession ok(rc, 2, 1e-4);
        CHECK(ok.valid());
        CHECK(ok.dt() == 1e-4);
        CHECK(ok.time() == 0.0);
        CHECK(!ok.configure(rc, 2, 0.0));
        CHECK(!ok.valid());
        CHECK(ok.configure(rc, 2, 1e-4, IntegrationMethod::BackwardEuler));
        CHECK(ok.valid());
    }

    // ---- step-by-step results identical to the batch solver ----
    {
        const std::vector<Element> rc = {voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                                         capacitor(2, 0, 1e-6)};
        CHECK(matchesBatch(rc, 2, 1e-4, 20, IntegrationMethod::Trapezoidal));
        CHECK(matchesBatch(rc, 2, 1e-4, 20, IntegrationMethod::BackwardEuler));

        const std::vector<Element> rl = {voltageSource(1, 0, 3.0), resistor(1, 2, 100.0),
                                         inductor(2, 0, 10e-3)};
        CHECK(matchesBatch(rl, 2, 1e-5, 50, IntegrationMethod::Trapezoidal));

        // half-wave rectifier: nonlinear diode + sine source + RC load
        std::vector<Element> rect;
        Element src = voltageSource(1, 0, 0.0);
        src.waveform = Waveform::Sine;
        src.sineOffset = 0.0;
        src.sineAmplitude = 5.0;
        src.sineFreq = 1000.0;
        rect.push_back(src);
        rect.push_back(resistor(1, 2, 10.0));
        rect.push_back(diode(2, 3));
        rect.push_back(capacitor(3, 0, 10e-6));
        rect.push_back(resistor(3, 0, 10e3));
        CHECK(matchesBatch(rect, 3, 10e-6, 100, IntegrationMethod::Trapezoidal));
    }

    // ---- runtime element value changes ----
    {
        std::vector<Element> rc = {voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                                   capacitor(2, 0, 1e-6)};
        TransientSession s(rc, 2, 1e-4);
        CHECK(s.valid());
        for (int i = 0; i < 5; ++i) CHECK(s.advance());
        const double vBefore = s.nodeVoltages()[2];
        // step response of RC (tau = 1 ms) after 0.5 ms: rising towards 5 V
        const TransientResult ref = transientSolve(rc, 2, 1e-4, 5);
        CHECK(ref.ok);
        CHECK_NEAR(vBefore, ref.nodeVoltages[2].back(), 1e-12);
        CHECK(vBefore > 1.5 && vBefore < 2.5);

        CHECK(!s.setElementValue(0, std::nan("")));  // NaN rejected
        CHECK(!s.setElementValue(1, 0.0));           // R <= 0 rejected
        CHECK(!s.setElementValue(-1, 1.0));          // bad index
        CHECK(!s.setElementValue(99, 1.0));
        CHECK(s.setElementValue(0, 10.0));           // source 5 V -> 10 V
        CHECK(s.setElementValue(1, 2000.0));         // R 1k -> 2k
        for (int i = 0; i < 20; ++i) CHECK(s.advance());
        CHECK(s.nodeVoltages()[2] > vBefore + 2.5);
    }

    // ---- runtime element replacement (waveform / source value) ----
    {
        std::vector<Element> rc = {voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                                   capacitor(2, 0, 1e-6)};
        TransientSession s(rc, 2, 1e-4);
        for (int i = 0; i < 10; ++i) CHECK(s.advance());
        const double charged = s.nodeVoltages()[2];
        CHECK(charged > 3.0);

        CHECK(!s.setElement(-1, voltageSource(1, 0, 1.0)));
        CHECK(!s.setElement(0, voltageSource(1, 99, 1.0)));  // node out of range
        // source discharged to 0 V: capacitor must now decay
        CHECK(s.setElement(0, voltageSource(1, 0, 0.0)));
        CHECK(s.advance());
        CHECK(s.nodeVoltages()[2] < charged);
        for (int i = 0; i < 10; ++i) CHECK(s.advance());
        CHECK(s.nodeVoltages()[2] < charged * 0.5);
    }

    // ---- reset restarts from zero with the same elements ----
    {
        std::vector<Element> rc = {voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                                   capacitor(2, 0, 1e-6)};
        TransientSession s(rc, 2, 1e-4);
        std::vector<double> first;
        for (int i = 0; i < 5; ++i) {
            CHECK(s.advance());
            first.push_back(s.nodeVoltages()[2]);
        }
        s.reset();
        CHECK(s.step() == 0);
        CHECK(s.time() == 0.0);
        CHECK(s.nodeVoltages()[2] == 0.0);
        for (int i = 0; i < 5; ++i) {
            CHECK(s.advance());
            CHECK_NEAR(s.nodeVoltages()[2], first[static_cast<std::size_t>(i)], 1e-12);
        }
    }

    // ---- singular circuit: advance fails, state stays at the last good step ----
    {
        std::vector<Element> rc = {voltageSource(1, 0, 5.0), resistor(1, 2, 1000.0),
                                   capacitor(2, 0, 1e-6)};
        TransientSession s(rc, 2, 1e-4);
        for (int i = 0; i < 3; ++i) CHECK(s.advance());
        const double vSaved = s.nodeVoltages()[2];
        const double iSaved = s.elementStates()[1].current;
        // turn the resistor into a 7 V source across the 5 V source: singular
        CHECK(s.setElement(1, voltageSource(1, 0, 7.0)));
        CHECK(!s.advance());
        CHECK(s.step() == 3);
        CHECK(s.nodeVoltages()[2] == vSaved);
        CHECK(s.elementStates()[1].current == iSaved);
    }

    {
        // singular from the very first step
        std::vector<Element> bad = {voltageSource(1, 0, 1.0), voltageSource(1, 0, 2.0),
                                    resistor(1, 0, 1000.0)};
        TransientSession s(bad, 1, 1e-4);
        CHECK(s.valid());
        CHECK(!s.advance());
        CHECK(s.step() == 0);
        CHECK(s.nodeVoltages()[1] == 0.0);
    }

    if (g_fail == 0) {
        std::cout << "test_circuit_realtime: all checks passed\n";
        return 0;
    }
    std::cerr << "test_circuit_realtime: " << g_fail << " failure(s)\n";
    return 1;
}
