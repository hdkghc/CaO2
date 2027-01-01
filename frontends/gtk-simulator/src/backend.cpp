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
        const IntervalEstimate ci = meanConfidenceInterval(xs, 0.95);
        if (ci.ok) {
            os << "均值 95% 置信区间: [" << fmt(ci.lower) << ", " << fmt(ci.upper) << "]\n";
        }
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

namespace {

struct CircuitExample {
    const char* name;
    const char* netlist;
};

const CircuitExample kCircuitExamples[] = {
    {"rc_lowpass",
     "* RC low-pass filter\n"
     "V1 in 0 DC 5 AC 1\n"
     "R1 in out 1k\n"
     "C1 out 0 1u\n"
     ".op\n"
     ".ac dec 10 10 10k\n"
     ".tran 50u 5m\n"
     ".end\n"},
    {"divider",
     "* resistive divider\n"
     "V1 in 0 12\n"
     "R1 in out 4.7k\n"
     "R2 out 0 10k\n"
     ".op\n"
     ".end\n"},
    {"bjt_ce",
     "* NPN common-emitter amplifier\n"
     "VCC vcc 0 10\n"
     "VIN in 0 DC 2 AC 0.01\n"
     "RB in b 47k\n"
     "RC vcc c 2.2k\n"
     "RE e 0 470\n"
     "Q1 c b e qn\n"
     ".model qn npn(is=1e-14 bf=150 br=1)\n"
     ".op\n"
     ".ac dec 5 100 1meg\n"
     ".end\n"},
    {"mosfet_cs",
     "* NMOS common-source stage\n"
     "VDD vdd 0 10\n"
     "VGG g 0 DC 3 AC 0.01\n"
     "RD vdd d 1k\n"
     "M1 d g 0 nmod\n"
     ".model nmod nmos(vto=1 kp=1m lambda=0.01)\n"
     ".op\n"
     ".ac dec 5 100 1meg\n"
     ".end\n"},
    {"halfwave",
     "* half-wave rectifier\n"
     "V1 in 0 SIN(0 5 1k)\n"
     "RS in a 10\n"
     "D1 a out\n"
     "C1 out 0 10u\n"
     "RL out 0 10k\n"
     ".tran 10u 5m\n"
     ".end\n"},
    {"rlc",
     "* series RLC resonance\n"
     "V1 in 0 AC 1\n"
     "R1 in a 10\n"
     "L1 a b 1m\n"
     "C1 b 0 1u\n"
     ".ac dec 20 100 100k\n"
     ".end\n"},
    {"switch",
     "* voltage-controlled switch\n"
     "V1 in 0 10\n"
     "VC ctrl 0 5\n"
     "S1 in out ctrl 0 sw1\n"
     "R1 out 0 1k\n"
     ".model sw1 sw(ron=1 roff=1e9 vth=2)\n"
     ".op\n"
     ".end\n"},
    {"opamp",
     "* inverting op-amp\n"
     "V1 in 0 1\n"
     "R1 in n1 1k\n"
     "R2 n1 out 10k\n"
     "O1 out 0 0 n1 1e6\n"
     ".op\n"
     ".end\n"},
    {"jfet_cs",
     "* N-JFET stage\n"
     "VDD vdd 0 10\n"
     "VG g 0 0\n"
     "RD vdd d 1k\n"
     "J1 d g 0 jm\n"
     ".model jm njf(vto=-2 beta=1e-4 lambda=0)\n"
     ".op\n"
     ".end\n"},
};

} // namespace

std::vector<std::string> circuitExampleNames() {
    std::vector<std::string> out;
    for (const CircuitExample& ex : kCircuitExamples) out.push_back(ex.name);
    return out;
}

std::string circuitExample(int index) {
    const int count = static_cast<int>(sizeof(kCircuitExamples) / sizeof(kCircuitExamples[0]));
    if (index < 0 || index >= count) return std::string();
    return kCircuitExamples[index].netlist;
}

// ---- real-time (incremental) circuit runner ----

struct CircuitLive::Impl {
    cao2::circuit::spice::Netlist net;
    cao2::circuit::TransientSession session;
    bool loaded = false;
    bool failed = false;
    std::string error;
    int totalSteps = 0;
    double dt = 0.0;
    double stop = 0.0;
    int nodeCount = 0;
    int elementCount = 0;
    double accumulator = 0.0;  ///< unspent wall-clock-scaled circuit time (s)
    std::vector<std::string> names;
    std::vector<std::vector<double>> traces;  ///< [channel][step]
    std::vector<double> times;
    std::vector<int> tunableIndex;            ///< element index per tunable
    std::vector<std::string> tunableLabels;
    std::vector<double> tunableValues;
    std::vector<double> markers;              ///< simulated times of value changes
    std::vector<cao2::circuit::ElementState> lastStates;  ///< latest element V/I/P

    bool finished() const {
        return loaded && session.valid() && session.step() >= totalSteps;
    }

    void record() {
        const std::vector<double>& nv = session.nodeVoltages();
        const std::vector<cao2::circuit::ElementState>& es = session.elementStates();
        int ch = 0;
        for (int n = 1; n <= nodeCount; ++n) {
            traces[ch++].push_back(n < static_cast<int>(nv.size()) ? nv[n] : 0.0);
        }
        for (int i = 0; i < elementCount; ++i) {
            traces[ch++].push_back(i < static_cast<int>(es.size()) ? es[i].current : 0.0);
        }
        times.push_back(session.time());
        lastStates = es;
    }
};

CircuitLive::CircuitLive() : impl_(new Impl()) {}
CircuitLive::~CircuitLive() = default;

bool CircuitLive::load(const std::string& netlistText) {
    using namespace cao2::circuit;
    using namespace cao2::circuit::spice;
    Impl& d = *impl_;
    d = Impl{};
    const Netlist net = parseNetlist(netlistText);
    if (!net.ok) {
        d.error = "解析错误 (第 " + std::to_string(net.errorLine) + " 行): " + net.error;
        return false;
    }
    if (!net.hasTran) {
        d.error = "实时仿真需要 .tran step stop 指令";
        return false;
    }
    int steps = 0;
    double dt = 0.0;
    std::string planError;
    if (!transientPlan(net, steps, dt, planError)) {
        d.error = "仿真错误: " + planError;
        return false;
    }
    std::vector<Element> elems;
    elems.reserve(net.elements.size());
    for (const SpiceElement& se : net.elements) elems.push_back(se.element);
    const int nodeCount = net.nodeCount();
    if (!d.session.configure(elems, nodeCount, dt, IntegrationMethod::Trapezoidal)) {
        d.error = "仿真错误: 电路无效，无法求解";
        return false;
    }
    d.net = net;
    d.nodeCount = nodeCount;
    d.elementCount = static_cast<int>(elems.size());
    d.totalSteps = steps;
    d.dt = dt;
    d.stop = net.tranStop;
    d.names.reserve(static_cast<std::size_t>(d.nodeCount + d.elementCount));
    for (int n = 1; n <= nodeCount; ++n) d.names.push_back("V(" + net.nodes[static_cast<std::size_t>(n)] + ")");
    for (const SpiceElement& se : net.elements) d.names.push_back("I(" + se.name + ")");
    // runtime-tunable elements: R/C/L and DC-only sources
    for (int i = 0; i < d.elementCount; ++i) {
        const Element& el = net.elements[static_cast<std::size_t>(i)].element;
        const char* unit = nullptr;
        switch (el.type) {
        case ElementType::Resistor: unit = "Ω"; break;
        case ElementType::Capacitor: unit = "F"; break;
        case ElementType::Inductor: unit = "H"; break;
        case ElementType::VoltageSource:
            if (el.waveform == Waveform::Dc) unit = "V";
            break;
        case ElementType::CurrentSource:
            if (el.waveform == Waveform::Dc) unit = "A";
            break;
        default: break;
        }
        if (!unit) continue;
        std::string name = net.elements[static_cast<std::size_t>(i)].name;
        for (char& c : name) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        d.tunableIndex.push_back(i);
        d.tunableLabels.push_back(name + " (" + unit + ")");
        d.tunableValues.push_back(el.value);
    }
    d.traces.assign(d.names.size(), std::vector<double>());
    const std::size_t reserveCount =
        static_cast<std::size_t>(steps) + 1 < 256 ? static_cast<std::size_t>(steps) + 1 : 256;
    for (auto& t : d.traces) t.reserve(reserveCount);
    d.times.reserve(reserveCount);
    d.loaded = true;
    d.failed = false;
    d.record();
    return true;
}

bool CircuitLive::loaded() const { return impl_->loaded; }
const std::string& CircuitLive::error() const { return impl_->error; }

bool CircuitLive::step() {
    Impl& d = *impl_;
    if (!d.loaded || d.failed || d.finished()) return false;
    if (!d.session.advance()) {
        d.failed = true;
        d.error = "仿真错误: 瞬态求解失败";
        return false;
    }
    d.record();
    return true;
}

int CircuitLive::advance(int maxSteps) {
    int done = 0;
    while (done < maxSteps && step()) ++done;
    return done;
}

int CircuitLive::advanceRealtime(double elapsedWallSeconds, double speed, int maxSteps) {
    Impl& d = *impl_;
    if (!d.loaded || d.failed || d.finished()) return 0;
    if (!(elapsedWallSeconds > 0.0) || !(speed > 0.0) || maxSteps <= 0) return 0;
    d.accumulator += elapsedWallSeconds * speed;
    const double ready = std::floor(d.accumulator / d.dt + 1e-9);
    if (!(ready >= 1.0)) return 0;
    const int remaining = d.totalSteps - d.session.step();
    int want = remaining;
    if (ready < static_cast<double>(want)) want = static_cast<int>(ready);
    if (want > maxSteps) want = maxSteps;
    if (want <= 0) return 0;
    const int done = advance(want);
    d.accumulator -= static_cast<double>(done) * d.dt;
    const double cap = d.dt * static_cast<double>(maxSteps);
    if (d.accumulator > cap) d.accumulator = cap;
    if (d.accumulator < 0.0 || d.finished()) d.accumulator = 0.0;
    return done;
}

void CircuitLive::reset() {
    Impl& d = *impl_;
    if (!d.loaded) return;
    d.session.reset();
    d.failed = false;
    d.accumulator = 0.0;
    d.error.clear();
    d.markers.clear();
    for (auto& t : d.traces) t.clear();
    d.times.clear();
    d.record();
}

bool CircuitLive::failed() const { return impl_->failed; }
bool CircuitLive::finished() const { return impl_->finished(); }
double CircuitLive::dt() const { return impl_->dt; }
double CircuitLive::stopTime() const { return impl_->stop; }
double CircuitLive::time() const { return impl_->times.empty() ? 0.0 : impl_->times.back(); }
int CircuitLive::nodeCount() const { return impl_->nodeCount; }
int CircuitLive::elementCount() const { return impl_->elementCount; }
int CircuitLive::stepCount() const { return impl_->session.step(); }
int CircuitLive::totalSteps() const { return impl_->totalSteps; }

int CircuitLive::channelCount() const { return static_cast<int>(impl_->names.size()); }

std::string CircuitLive::channelName(int channel) const {
    const Impl& d = *impl_;
    if (channel < 0 || channel >= static_cast<int>(d.names.size())) return std::string();
    return d.names[static_cast<std::size_t>(channel)];
}

const std::vector<double>& CircuitLive::channelTrace(int channel) const {
    static const std::vector<double> kEmpty;
    const Impl& d = *impl_;
    if (channel < 0 || channel >= static_cast<int>(d.traces.size())) return kEmpty;
    return d.traces[static_cast<std::size_t>(channel)];
}

const std::vector<double>& CircuitLive::timeTrace() const { return impl_->times; }

std::string CircuitLive::channelSummary(int channel) const {
    const Impl& d = *impl_;
    if (channel < 0 || channel >= static_cast<int>(d.traces.size())) return std::string();
    const std::vector<double>& t = d.traces[static_cast<std::size_t>(channel)];
    if (t.empty()) return d.names[static_cast<std::size_t>(channel)] + " = -";
    const char* unit = channel < d.nodeCount ? " V" : " A";
    return d.names[static_cast<std::size_t>(channel)] + " = " + fmt(t.back()) + unit;
}

std::string CircuitLive::status() const {
    const Impl& d = *impl_;
    if (!d.loaded) return d.error.empty() ? "未加载" : d.error;
    if (d.failed) return d.error;
    std::ostringstream os;
    os << "t = " << fmt(d.times.empty() ? 0.0 : d.times.back()) << " s / " << fmt(d.stop)
       << " s  (" << d.session.step() << "/" << d.totalSteps << " 步)";
    if (d.finished()) os << "  已完成";
    return os.str();
}

int CircuitLive::tunableCount() const { return static_cast<int>(impl_->tunableIndex.size()); }

std::string CircuitLive::tunableLabel(int index) const {
    const Impl& d = *impl_;
    if (index < 0 || index >= static_cast<int>(d.tunableLabels.size())) return std::string();
    return d.tunableLabels[static_cast<std::size_t>(index)];
}

double CircuitLive::tunableValue(int index) const {
    const Impl& d = *impl_;
    if (index < 0 || index >= static_cast<int>(d.tunableValues.size())) return 0.0;
    return d.tunableValues[static_cast<std::size_t>(index)];
}

bool CircuitLive::setElementValue(int elementIndex, double value) {
    Impl& d = *impl_;
    if (!d.loaded || d.failed || d.finished()) return false;
    if (elementIndex < 0 || elementIndex >= d.elementCount) return false;
    if (!d.session.setElementValue(elementIndex, value)) return false;
    for (std::size_t t = 0; t < d.tunableIndex.size(); ++t) {
        if (d.tunableIndex[t] == elementIndex) d.tunableValues[t] = value;
    }
    d.markers.push_back(d.times.empty() ? 0.0 : d.times.back());
    return true;
}

bool CircuitLive::setTunableValue(int index, double value) {
    Impl& d = *impl_;
    if (index < 0 || index >= static_cast<int>(d.tunableIndex.size())) return false;
    return setElementValue(d.tunableIndex[static_cast<std::size_t>(index)], value);
}

std::vector<double> CircuitLive::markers() const { return impl_->markers; }

bool CircuitLive::elementState(int elementIndex, double& voltage, double& current,
                               double& power) const {
    const Impl& d = *impl_;
    if (elementIndex < 0 || elementIndex >= static_cast<int>(d.lastStates.size())) return false;
    const cao2::circuit::ElementState& st = d.lastStates[static_cast<std::size_t>(elementIndex)];
    voltage = st.voltage;
    current = st.current;
    power = st.power;
    return true;
}

int CircuitLive::elementTerminalCurrents(int elementIndex, double out[3]) const {
    const Impl& d = *impl_;
    if (!out) return 0;
    out[0] = out[1] = out[2] = 0.0;
    if (elementIndex < 0 || elementIndex >= static_cast<int>(d.lastStates.size())) return 0;
    const cao2::circuit::TerminalCurrents& tc =
        d.lastStates[static_cast<std::size_t>(elementIndex)].terminalCurrents;
    const int n = static_cast<int>(tc.size());
    for (int k = 0; k < n && k < 3; ++k) out[k] = tc[static_cast<std::size_t>(k)];
    return n;
}

bool CircuitLive::nodeVoltage(const std::string& name, double& out) const {
    const Impl& d = *impl_;
    if (!d.loaded) return false;
    const int idx = d.net.findNode(name);
    if (idx < 0) return false;
    if (idx == 0) {
        out = 0.0;
        return true;
    }
    const std::size_t ch = static_cast<std::size_t>(idx - 1);
    if (ch >= d.traces.size()) return false;
    const std::vector<double>& tr = d.traces[ch];
    out = tr.empty() ? 0.0 : tr.back();
    return true;
}

} // namespace gui
} // namespace cao2
