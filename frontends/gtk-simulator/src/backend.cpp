/** @file src/backend.cpp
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
#include "backend.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <sstream>

#include "cao2/circuit/spice.hpp"
#include "cao2/digital/digital.hpp"
#include "cao2/distribution/distribution.hpp"
#include "cao2/statistics/statistics.hpp"
#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

namespace cao2 {
namespace gui {

namespace {

std::string fmt(double v, int prec = 6) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

std::string nodeName(const cao2::circuit::spice::Netlist& net, int index) {
    if (index < 0 || static_cast<std::size_t>(index) >= net.nodes.size())
        return "?";
    return net.nodes[static_cast<std::size_t>(index)];
}

void appendElements(std::ostringstream& os,
                    const std::vector<cao2::circuit::spice::SpiceElement>& defs,
                    const std::vector<cao2::circuit::ElementState>& states) {
    const std::size_t n = std::min(defs.size(), states.size());
    for (std::size_t i = 0; i < n; ++i) {
        const cao2::circuit::ElementState& s = states[i];
        os << "  " << defs[i].name << ": V=" << fmt(s.voltage) << " V, I=" << fmt(s.current)
           << " A, P=" << fmt(s.power) << " W";
        if (!s.terminalCurrents.empty()) {
            os << " [端子电流:";
            for (double tc : s.terminalCurrents) os << " " << fmt(tc, 4);
            os << "]";
        }
        os << "\n";
    }
}

} // namespace

std::string evalCas(const std::string& input) {
    if (input.find_first_not_of(" \t\r\n") == std::string::npos) return "";
    CAS::Parser p;
    CAS::Exptree* tree = p.parse(input);
    if (!tree) return "ERR: " + p.getError();
    CAS::Exptree* result = CAS::simplify(tree);
    std::string out = CAS::printTree(result);
    CAS::freeTree(result);
    return out;
}

std::string runCircuit(const std::string& netlistText) {
    using namespace cao2::circuit;
    using namespace cao2::circuit::spice;
    const Netlist net = parseNetlist(netlistText);
    if (!net.ok) {
        std::ostringstream os;
        os << "解析错误 (第 " << net.errorLine << " 行): " << net.error;
        return os.str();
    }
    const SpiceResult r = runNetlist(net);
    if (!r.ok) return "仿真错误: " + r.error;
    std::ostringstream os;
    if (r.hasOp) {
        os << "== 直流工作点 (.op) ==\n";
        for (std::size_t i = 1; i < r.op.size(); ++i) {
            os << "  V(" << nodeName(net, static_cast<int>(i)) << ") = " << fmt(r.op[i])
               << " V\n";
        }
        os << "器件状态:\n";
        appendElements(os, net.elements, r.opElements);
    }
    if (!r.dc.empty()) {
        os << "== 直流扫描 (.dc) ==\n  " << r.dc.size() << " 个点，扫描源 " << net.dcSource
           << " = [" << fmt(net.dcStart) << ", " << fmt(net.dcStop) << "]\n";
        const std::size_t show = std::min<std::size_t>(r.dc.size(), 8);
        for (std::size_t k = 0; k < show; ++k) {
            const DcPoint& p = r.dc[k];
            os << "  sweep=" << fmt(p.sweepValue) << ":";
            for (std::size_t i = 1; i < p.nodeVoltages.size(); ++i) {
                os << " V(" << nodeName(net, static_cast<int>(i)) << ")="
                   << fmt(p.nodeVoltages[i], 5) << "V";
            }
            os << "\n";
        }
    }
    if (!r.ac.empty()) {
        os << "== 交流分析 (.ac) ==\n  " << r.ac.size() << " 个频点 ["
           << fmt(net.acFStart) << ", " << fmt(net.acFStop) << "] Hz\n";
        const std::size_t show = std::min<std::size_t>(r.ac.size(), 8);
        for (std::size_t k = 0; k < show; ++k) {
            const AcPoint& p = r.ac[k];
            os << "  f=" << fmt(p.freq) << " Hz:";
            for (std::size_t i = 1; i < p.nodeVoltages.size(); ++i) {
                const std::complex<double> v = p.nodeVoltages[i];
                os << " |V(" << nodeName(net, static_cast<int>(i)) << ")|="
                   << fmt(std::abs(v), 5) << "V(" << fmt(std::arg(v) * 180.0 / 3.14159265358979, 4)
                   << "deg)";
            }
            os << "\n";
        }
    }
    if (r.tran.ok) {
        os << "== 暂态分析 (.tran) ==\n  " << r.tran.time.size() << " 个时间点，t = ["
           << fmt(r.tran.time.front()) << ", " << fmt(r.tran.time.back()) << "] s\n";
        const std::size_t last = r.tran.time.size() - 1;
        os << "  末端:";
        for (std::size_t i = 1; i < r.tran.nodeVoltages.size(); ++i) {
            os << " V(" << nodeName(net, static_cast<int>(i)) << ")="
               << fmt(r.tran.nodeVoltages[i][last], 5) << "V";
        }
        os << "\n";
    }
    if (os.str().empty()) os << "(没有分析指令；添加 .op/.dc/.ac/.tran)\n";
    return os.str();
}

std::vector<double> parseNumbers(const std::string& text, std::string* error) {
    if (error) error->clear();
    std::vector<double> out;
    std::string cleaned;
    cleaned.reserve(text.size());
    for (char c : text) {
        cleaned += (c == ',' || c == ';') ? ' ' : c;
    }
    std::istringstream is(cleaned);
    std::string tok;
    while (is >> tok) {
        char* end = nullptr;
        const double v = std::strtod(tok.c_str(), &end);
        if (end == tok.c_str() || *end != '\0' || !std::isfinite(v)) {
            if (error) *error = "无法解析的数值: " + tok;
            return {};
        }
        out.push_back(v);
    }
    return out;
}

std::string describeStats(const std::string& dataText) {
    std::string err;
    const std::vector<double> xs = parseNumbers(dataText, &err);
    if (!err.empty()) return err;
    if (xs.empty()) return "请输入数据（逗号或空格分隔）";
    using namespace cao2::statistics;
    const Summary s = summarize(xs);
    std::ostringstream os;
    os << "样本数 n = " << s.count << "\n";
    os << "均值 = " << fmt(s.mean) << "  中位数 = " << fmt(s.median) << "\n";
    os << "方差(总体) = " << fmt(s.variance) << "  标准差 = " << fmt(s.stddev) << "\n";
    os << "方差(样本) = " << fmt(s.sampleVariance) << "  标准差 = " << fmt(s.sampleStddev)
       << "\n";
    os << "最小 = " << fmt(s.min) << "  最大 = " << fmt(s.max) << "  极差 = " << fmt(s.range)
       << "\n";
    os << "Q1 = " << fmt(s.q1) << "  Q3 = " << fmt(s.q3) << "  IQR = " << fmt(s.iqr)
       << "\n";
    os << "偏度 = " << fmt(s.skewness) << "  峰度(超额) = " << fmt(s.kurtosis) << "\n";
    if (xs.size() >= 2) {
        const LinearFit fit = linearRegression(
            [&]() {
                std::vector<double> idx(xs.size());
                for (std::size_t i = 0; i < xs.size(); ++i)
                    idx[i] = static_cast<double>(i + 1);
                return idx;
            }(),
            xs);
        os << "线性趋势(以上标为 x): y = " << fmt(fit.slope) << " x + " << fmt(fit.intercept)
           << "  r2 = " << fmt(fit.r2) << "\n";
    }
    const BoxPlot bp = boxPlot(xs);
    os << "离群值(1.5 IQR):";
    if (bp.outliers.empty()) os << " 无";
    for (double v : bp.outliers) os << " " << fmt(v);
    os << "\n";
    return os.str();
}

std::string describeDistribution(const std::string& family,
                                 const std::vector<double>& params, double x) {
    using namespace cao2::distribution;
    Distribution d;
    if (!familyFromName(family, params, d)) return "无效的分布名称或参数";
    std::ostringstream os;
    os << familyName(d.family) << ":\n";
    os << "  f(" << fmt(x) << ") = " << fmt(d.pdf(x)) << "\n";
    os << "  F(" << fmt(x) << ") = " << fmt(d.cdf(x)) << "\n";
    os << "  mean = " << fmt(d.mean()) << "  variance = " << fmt(d.variance()) << "\n";
    if (x >= 0.0 && x <= 1.0)
        os << "  quantile(" << fmt(x) << ") = " << fmt(d.quantile(x)) << "\n";
    Rng rng(20260101ULL);
    const std::vector<double> samples = sampleDistribution(rng, d, 2000);
    double mean = 0.0;
    for (double v : samples) mean += v;
    if (!samples.empty()) mean /= static_cast<double>(samples.size());
    os << "  sample mean (n=2000) = " << fmt(mean, 5) << "\n";
    return os.str();
}

std::string minimizeDigital(int nVars, const std::vector<unsigned>& minterms) {
    using namespace cao2::digital;
    if (nVars < 1 || nVars > 8) return "变量数需在 1..8";
    const unsigned limit = 1u << nVars;
    for (unsigned m : minterms) {
        if (m >= limit) return "最小项超出范围";
    }
    const std::vector<Implicant> terms = minimizeSop(nVars, minterms);
    return sopToString(terms, nVars);
}

std::string describeGate(const std::string& gate, int inputCount) {
    using namespace cao2::digital;
    if (inputCount < 1 || inputCount > 8) return "输入数需在 1..8";
    std::string g;
    for (char c : gate) {
        if (c != ' ') g += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    Gate kind;
    if (g == "and") kind = Gate::And;
    else if (g == "or") kind = Gate::Or;
    else if (g == "not") kind = Gate::Not;
    else if (g == "nand") kind = Gate::Nand;
    else if (g == "nor") kind = Gate::Nor;
    else if (g == "xor") kind = Gate::Xor;
    else if (g == "xnor") kind = Gate::Xnor;
    else return "未知门类型: " + gate;
    const auto table = truthTable(kind, inputCount);
    std::ostringstream os;
    for (int i = 0; i < inputCount; ++i) os << static_cast<char>('A' + i) << " ";
    os << "| Y\n";
    for (const auto& row : table) {
        for (int i = 0; i < inputCount; ++i) os << row[static_cast<std::size_t>(i)] << " ";
        os << "| " << row.back() << "\n";
    }
    return os.str();
}

} // namespace gui
} // namespace cao2
