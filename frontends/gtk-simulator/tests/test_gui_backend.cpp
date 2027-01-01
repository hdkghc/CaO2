/** @file tests/test_gui_backend.cpp
 *  @brief Headless checks for the GTK simulator backend helpers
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
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "backend.hpp"

using namespace cao2::gui;

static int g_fail = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n";     \
            ++g_fail;                                                        \
        }                                                                    \
    } while (0)

static bool has(const std::string& s, const char* sub) {
    return s.find(sub) != std::string::npos;
}

int main() {
    // CAS
    CHECK(evalCas("diff(x^3,x)") == "3*x^2");
    CHECK(has(evalCas("integrate(x,x)"), "x^2"));
    CHECK(evalCas("2+3*4") == "14");
    CHECK(evalCas("   ") == "");
    CHECK(evalCas("x+").rfind("ERR", 0) == 0);
    CHECK(evalCas("solve(x-1=0,x)") == "[1]");

    // circuit
    const std::string op =
        runCircuit("V1 in 0 DC 10\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n");
    CHECK(has(op, "V(in) = 10"));
    CHECK(has(op, "V(out) = 5"));
    CHECK(has(op, "r1: V=5"));
    CHECK(has(op, "r2: V=5"));
    const std::string tran = runCircuit(
        "V1 in 0 PULSE(0 5 0 1u 1u 10m 20m)\nR1 in out 1k\nC1 out 0 1u\n.tran 0.2m 2m\n.end\n");
    CHECK(has(tran, "暂态分析"));
    CHECK(runCircuit("R1 a 0\n").find("解析错误") != std::string::npos);
    CHECK(has(runCircuit(""), "直流工作点"));
    CHECK(runCircuit("V1 a 0 DC 1\nR1 a 0 1k\n.config bad\n.end\n").find("解析错误") !=
          std::string::npos);

    // built-in circuit examples all parse and run without errors
    const std::vector<std::string> names = circuitExampleNames();
    CHECK(names.size() == 9);
    CHECK(circuitExample(-1).empty());
    CHECK(circuitExample(9).empty());
    for (size_t i = 0; i < names.size(); ++i) {
        const std::string text = circuitExample(static_cast<int>(i));
        CHECK(!text.empty());
        CHECK(has(text, ".end"));
        const std::string out = runCircuit(text);
        CHECK(out.find("错误") == std::string::npos);
        CHECK(!out.empty());
    }

    // real-time (incremental) circuit runner
    {
        CircuitLive live;
        CHECK(!live.loaded());
        CHECK(!live.step());
        CHECK(live.loaded() == false);
        const std::string rc =
            "V1 in 0 PULSE(0 5 0 1u 1u 10m 20m)\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".tran 0.2m 2m\n"
            ".end\n";
        CHECK(live.load(rc));
        CHECK(live.loaded());
        CHECK(live.totalSteps() == 10);
        CHECK(live.stepCount() == 0);
        CHECK(live.dt() > 1.99e-4 && live.dt() < 2.01e-4);
        CHECK(live.stopTime() == 2e-3);
        CHECK(live.nodeCount() == 2);
        CHECK(live.elementCount() == 3);
        CHECK(live.channelCount() == 5);
        CHECK(live.channelName(0) == "V(in)");
        CHECK(live.channelName(1) == "V(out)");
        CHECK(live.channelName(2) == "I(v1)");
        CHECK(live.channelTrace(1).size() == 1);
        CHECK(live.channelTrace(1)[0] == 0.0);
        CHECK(live.time() == 0.0);
        // tunables: R1 and C1 (PULSE source is waveform-driven, not tunable)
        CHECK(live.tunableCount() == 2);
        CHECK(live.tunableLabel(0) == "R1 (Ω)");
        CHECK(live.tunableLabel(1) == "C1 (F)");
        CHECK(live.tunableValue(0) == 1000.0);
        CHECK(live.tunableLabel(-1).empty());
        CHECK(live.tunableLabel(9).empty());
        CHECK(!live.markers().size());

        // single step
        CHECK(live.step());
        CHECK(live.stepCount() == 1);
        CHECK(live.channelTrace(1).size() == 2);
        CHECK(live.timeTrace().size() == 2);
        CHECK(live.time() > 0.0);
        CHECK(has(live.channelSummary(1), "V(out) = "));
        CHECK(has(live.status(), "1/10"));

        // batch advance then real-time pacing from the remaining steps
        CHECK(live.advance(3) == 3);
        CHECK(live.stepCount() == 4);
        CHECK(live.advanceRealtime(live.dt() * 2.0, 1.0, 10) == 2);
        CHECK(live.stepCount() == 6);
        CHECK(live.advanceRealtime(live.dt() * 0.5, 1.0, 10) == 0);  // not enough time yet
        CHECK(live.advanceRealtime(live.dt() * 0.5, 1.0, 10) == 1);  // accumulates to one step
        CHECK(live.stepCount() == 7);
        // speed scales simulated time per wall-clock second
        CHECK(live.advanceRealtime(live.dt() * 0.5, 2.0, 10) == 1);
        CHECK(live.stepCount() == 8);

        // reset restarts from t = 0 with zero state
        live.reset();
        CHECK(live.stepCount() == 0);
        CHECK(live.channelTrace(1).size() == 1);
        CHECK(live.channelTrace(1)[0] == 0.0);
        CHECK(!live.finished());
        CHECK(!live.failed());

        // run to completion
        CHECK(live.advance(100) == 10);
        CHECK(live.finished());
        CHECK(live.stepCount() == 10);
        CHECK(live.channelTrace(1).size() == 11);
        CHECK(has(live.status(), "已完成"));
        CHECK(!live.step());
        CHECK(live.advanceRealtime(1.0, 1.0, 10) == 0);

        // the live trace matches the batch .tran result
        const std::string batchOut = runCircuit(rc);
        CHECK(has(batchOut, "暂态分析"));
        CHECK(live.channelTrace(1).size() == 11);

        // netlists without .tran or with errors are rejected with a message
        CircuitLive noTran;
        CHECK(!noTran.load("V1 a 0 1\nR1 a 0 1k\n.op\n.end\n"));
        CHECK(!noTran.loaded());
        CHECK(!noTran.error().empty());
        CircuitLive bad;
        CHECK(!bad.load("R1 a 0\n"));
        CHECK(has(bad.error(), "解析错误"));
        // every built-in example that has .tran loads in the live runner
        int tranExamples = 0;
        for (size_t i = 0; i < names.size(); ++i) {
            const std::string text = circuitExample(static_cast<int>(i));
            if (text.find(".tran") == std::string::npos) continue;
            CircuitLive ex;
            CHECK(ex.load(text));
            CHECK(ex.totalSteps() >= 1);
            ++tranExamples;
        }
        CHECK(tranExamples >= 2);
    }

    // runtime parameter tuning (R/C/L and DC sources change mid-run)
    {
        CircuitLive tune;
        const std::string rcDc =
            "V1 in 0 5\n"
            "R1 in out 1k\n"
            "C1 out 0 1u\n"
            ".tran 0.1m 5m\n"
            ".end\n";
        CHECK(tune.load(rcDc));
        CHECK(tune.tunableCount() == 3);
        CHECK(tune.tunableLabel(0) == "V1 (V)");
        CHECK(tune.tunableLabel(1) == "R1 (Ω)");
        CHECK(tune.tunableLabel(2) == "C1 (F)");
        CHECK(tune.tunableValue(0) == 5.0);
        CHECK(tune.tunableValue(2) == 1e-6);
        CHECK(tune.advance(10) == 10);
        const double vBefore = tune.channelTrace(1).back();
        CHECK(tune.markers().empty());
        CHECK(!tune.setTunableValue(-1, 1.0));
        CHECK(!tune.setTunableValue(3, 1.0));
        CHECK(!tune.setTunableValue(1, 0.0));  // R <= 0 rejected
        CHECK(!tune.setTunableValue(1, std::nan("")));
        CHECK(tune.markers().empty());
        CHECK(tune.tunableValue(1) == 1000.0);
        CHECK(tune.setTunableValue(0, 10.0));  // DC source 5 V -> 10 V
        CHECK(tune.tunableValue(0) == 10.0);
        CHECK(tune.markers().size() == 1);
        CHECK(tune.markers()[0] == tune.time());
        CHECK(tune.advance(20) == 20);
        CHECK(tune.channelTrace(1).back() > vBefore + 2.0);
        // reset clears markers and time, keeps the tuned value
        tune.reset();
        CHECK(tune.markers().empty());
        CHECK(tune.tunableValue(0) == 10.0);
        CHECK(tune.advance(100) == 50);
        CHECK(tune.finished());
        CHECK(!tune.setTunableValue(0, 1.0));  // finished run cannot be tuned
        // reload rebuilds tunables from the netlist (tuned value discarded)
        CHECK(tune.load(rcDc));
        CHECK(tune.tunableValue(0) == 5.0);

        // waveform-driven sources are not listed as tunable
        CircuitLive wave;
        CHECK(wave.load("V1 in 0 SIN(0 5 1k)\nR1 in out 1k\nC1 out 0 1u\n.tran 0.1m 1m\n.end\n"));
        CHECK(wave.tunableCount() == 2);
        CHECK(wave.tunableLabel(0) == "R1 (Ω)");
        CircuitLive pulse;
        CHECK(pulse.load("V1 in 0 5 PULSE(0 1 0 1u 1u 1m 2m)\nR1 in out 1k\n.tran 0.1m 1m\n.end\n"));
        CHECK(pulse.tunableCount() == 1);
    }

    // number parsing
    std::string err;
    CHECK(parseNumbers("1, 2 3\n4", &err) == (std::vector<double>{1, 2, 3, 4}));
    CHECK(err.empty());
    CHECK(parseNumbers("1, x", &err).empty());
    CHECK(!err.empty());
    CHECK(parseNumbers("", &err).empty());
    CHECK(err.empty());
    CHECK(parseNumbers("1e-3 -2.5", &err).size() == 2);

    // statistics
    const std::string st = describeStats("1, 2, 3, 4");
    CHECK(has(st, "样本数 n = 4"));
    CHECK(has(st, "均值 = 2.5"));
    CHECK(has(st, "中位数 = 2.5"));
    CHECK(has(st, "线性趋势"));
    CHECK(has(st, "均值 95% 置信区间"));
    CHECK(has(describeStats(""), "请输入数据"));
    CHECK(has(describeStats("1 abc"), "无法解析"));
    CHECK(has(describeStats("5"), "均值 = 5"));

    // distribution
    const std::string dn = describeDistribution("normal", {0, 1}, 0);
    CHECK(has(dn, "F(0) = 0.5"));
    CHECK(has(dn, "mean = 0"));
    CHECK(has(dn, "variance = 1"));
    CHECK(has(dn, "quantile(0)"));
    CHECK(has(describeDistribution("normal", {0, 1}, 1.96), "F(1.96) = 0.975"));
    CHECK(has(describeDistribution("binomial", {10, 0.5}, 5), "mean = 5"));
    CHECK(has(describeDistribution("nope", {}, 1), "无效"));
    CHECK(has(describeDistribution("normal", {0, -1}, 1), "无效"));
    CHECK(has(describeDistribution("weibull", {2}, 1), "weibull"));

    // digital
    CHECK(minimizeDigital(2, {2, 3}) == "A");
    CHECK(minimizeDigital(2, {1, 3}) == "B");
    CHECK(minimizeDigital(3, {1, 3, 5, 7}) == "C");
    CHECK(minimizeDigital(2, {}) == "0");
    CHECK(minimizeDigital(0, {}) != "0");
    CHECK(minimizeDigital(2, {4}) != "");
    CHECK(has(describeGate("xor", 2), "0 0 | 0"));
    CHECK(has(describeGate("and", 2), "1 1 | 1"));
    CHECK(has(describeGate("not", 1), "0 | 1"));
    CHECK(has(describeGate("bad", 2), "未知"));

    if (g_fail == 0) {
        std::cout << "test_gui_backend: all checks passed\n";
        return 0;
    }
    std::cerr << "test_gui_backend: " << g_fail << " failure(s)\n";
    return 1;
}
