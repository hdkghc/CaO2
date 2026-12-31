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
