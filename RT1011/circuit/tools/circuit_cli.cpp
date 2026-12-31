/** @file tools/circuit_cli.cpp
 *  @brief Interactive Linux CLI for the analog circuit simulator (cao2_circuit)
 *  @author hdkghc
 *  @version 0.4
 *  Copyright (C) 2026 hdkghc (peitongxin@outlook.com)
 *
 *  GPLv3 or later.
 */
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cao2/circuit/circuit.hpp"
#include "cao2/circuit/spice.hpp"

using namespace cao2::circuit;
using namespace cao2::circuit::spice;

namespace {

const double kPi = 3.14159265358979323846;

std::string toLower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string trim(const std::string& s) {
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::vector<std::string> tokens(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream iss(line);
    std::string t;
    while (iss >> t) out.push_back(t);
    return out;
}

// SPICE-style number with engineering suffix (1k, 2.2meg, 10u ...)
bool parseEng(const std::string& token, double& out) {
    const std::string t = toLower(trim(token));
    if (t.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(t.c_str(), &end);
    if (end == t.c_str()) return false;
    const std::string suf(end);
    double mult = 1.0;
    if (suf.compare(0, 3, "meg") == 0) mult = 1e6;
    else if (suf.compare(0, 3, "mil") == 0) mult = 25.4e-6;
    else if (!suf.empty()) {
        switch (suf[0]) {
        case 't': mult = 1e12; break;
        case 'g': mult = 1e9; break;
        case 'k': mult = 1e3; break;
        case 'm': mult = 1e-3; break;
        case 'u': mult = 1e-6; break;
        case 'n': mult = 1e-9; break;
        case 'p': mult = 1e-12; break;
        case 'f': mult = 1e-15; break;
        default: break;
        }
    }
    out = v * mult;
    return true;
}

std::string fmt(double v, int prec = 5) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    if (v == 0.0) return "0";
    std::ostringstream os;
    os << std::setprecision(prec) << std::defaultfloat << v;
    return os.str();
}

std::string fmtC(const std::complex<double>& c) {
    const double mag = std::abs(c);
    const double deg = std::arg(c) * 180.0 / kPi;
    return fmt(mag) + "\u2220" + fmt(deg) + "\u00b0";
}

const char* typeName(ElementType t) {
    switch (t) {
    case ElementType::Resistor: return "resistor";
    case ElementType::Capacitor: return "capacitor";
    case ElementType::Inductor: return "inductor";
    case ElementType::VoltageSource: return "Vsource";
    case ElementType::CurrentSource: return "Isource";
    case ElementType::Vcvs: return "VCVS";
    case ElementType::Vccs: return "VCCS";
    case ElementType::Cccs: return "CCCS";
    case ElementType::Ccvs: return "CCVS";
    case ElementType::Diode: return "diode";
    case ElementType::Bjt: return "BJT";
    case ElementType::Mosfet: return "MOSFET";
    case ElementType::Jfet: return "JFET";
    case ElementType::Switch: return "switch";
    case ElementType::OpAmp: return "opamp";
    }
    return "?";
}

bool isThreeTerminal(ElementType t) {
    return t == ElementType::Bjt || t == ElementType::Mosfet || t == ElementType::Jfet;
}

const char* terminalNames(ElementType t) {
    switch (t) {
    case ElementType::Bjt: return "C B E";
    case ElementType::Mosfet:
    case ElementType::Jfet: return "D G S";
    default: return "A B";
    }
}

void printOp(const Netlist& net, const SpiceResult& r) {
    if (!r.hasOp) return;
    std::cout << "\n=== DC 工作点 (.op) ===\n";
    std::cout << "节点电压 (V):\n";
    std::cout << "  " << std::left << std::setw(12) << "node" << std::setw(14) << "V(V)" << "\n";
    for (std::size_t n = 0; n < net.nodes.size() && n < r.op.size(); ++n) {
        std::cout << "  " << std::left << std::setw(12) << net.nodes[n] << std::setw(14)
                  << fmt(r.op[n]) << "\n";
    }
    std::cout << "器件状态 (V = V(nodeA)-V(nodeB), I = 流入 nodeA, P = 吸收功率):\n";
    std::cout << "  " << std::left << std::setw(8) << "name" << std::setw(11) << "type"
              << std::setw(13) << "V(V)" << std::setw(13) << "I(A)" << std::setw(13) << "P(W)"
              << "extra\n";
    for (std::size_t i = 0; i < net.elements.size() && i < r.opElements.size(); ++i) {
        const SpiceElement& se = net.elements[i];
        const ElementState& st = r.opElements[i];
        std::cout << "  " << std::left << std::setw(8) << se.name << std::setw(11)
                  << typeName(se.element.type) << std::setw(13) << fmt(st.voltage)
                  << std::setw(13) << fmt(st.current) << std::setw(13) << fmt(st.power);
        if (st.terminalCurrents.size() >= 3) {
            const char* tn = terminalNames(se.element.type);
            std::cout << "I[" << tn << "]=(" << fmt(st.terminalCurrents[0]) << ","
                      << fmt(st.terminalCurrents[1]) << "," << fmt(st.terminalCurrents[2]) << ")";
        }
        std::cout << "\n";
    }
    std::cout << "\n";
}

void printDc(const Netlist& net, const SpiceResult& r) {
    if (r.dc.empty()) return;
    std::cout << "\n=== 直流扫描 (.dc) " << r.dc.size() << " 点 ===\n";
    std::cout << "  " << std::left << std::setw(12) << "sweep";
    for (std::size_t n = 1; n < net.nodes.size(); ++n)
        std::cout << std::setw(13) << ("V(" + net.nodes[n] + ")");
    std::cout << "\n";
    for (const DcPoint& p : r.dc) {
        std::cout << "  " << std::left << std::setw(12) << fmt(p.sweepValue);
        for (std::size_t n = 1; n < net.nodes.size(); ++n) {
            const double v = (n < p.nodeVoltages.size()) ? p.nodeVoltages[n] : 0.0;
            std::cout << std::setw(13) << fmt(v);
        }
        std::cout << "\n";
    }
    std::cout << "提示: 用 'dcelem <器件名>' 查看某个器件的 V/I/P，或 'export dc 文件.csv' 导出全部器件信息。\n\n";
}

void printAc(const Netlist& net, const SpiceResult& r) {
    if (r.ac.empty()) return;
    std::cout << "\n=== 交流分析 (.ac) " << r.ac.size() << " 个频点 ===\n";
    for (const AcPoint& p : r.ac) {
        std::cout << "  f=" << fmt(p.freq) << " Hz : ";
        for (std::size_t n = 1; n < net.nodes.size(); ++n) {
            const std::complex<double> v =
                (n < p.nodeVoltages.size()) ? p.nodeVoltages[n] : std::complex<double>(0, 0);
            std::cout << net.nodes[n] << "=" << fmtC(v) << "  ";
        }
        std::cout << "\n";
    }
    std::cout << "提示: 'acnode <节点名>' / 'acelem <器件名>' 查看详细相量，'export ac 文件.csv' 导出全部。\n\n";
}

void printTran(const Netlist& net, const SpiceResult& r) {
    if (!r.tran.ok) return;
    const std::size_t nTime = r.tran.time.size();
    std::cout << "\n=== 瞬态分析 (.tran) " << (nTime - 1) << " 步, t=0.."
              << fmt(r.tran.time.back()) << " s ===\n";
    const std::size_t maxRows = 10;
    std::vector<std::size_t> idx;
    if (nTime <= maxRows) {
        for (std::size_t k = 0; k < nTime; ++k) idx.push_back(k);
    } else {
        for (std::size_t i = 0; i < maxRows; ++i)
            idx.push_back(i * (nTime - 1) / (maxRows - 1));
        std::sort(idx.begin(), idx.end());
        idx.erase(std::unique(idx.begin(), idx.end()), idx.end());
    }
    std::cout << "采样 (节点电压 V):\n";
    std::cout << "  " << std::left << std::setw(13) << "t(s)";
    for (std::size_t n = 1; n < net.nodes.size(); ++n)
        std::cout << std::setw(14) << ("V(" + net.nodes[n] + ")");
    std::cout << "\n";
    for (std::size_t k : idx) {
        std::cout << "  " << std::left << std::setw(14) << fmt(r.tran.time[k]);
        for (std::size_t n = 1; n < net.nodes.size(); ++n) {
            const double v = (n < r.tran.nodeVoltages.size() &&
                              k < r.tran.nodeVoltages[n].size())
                                 ? r.tran.nodeVoltages[n][k]
                                 : 0.0;
            std::cout << std::setw(14) << fmt(v);
        }
        std::cout << "\n";
    }
    std::cout << "采样 (器件电流 I, A):\n";
    std::cout << "  " << std::left << std::setw(14) << "t(s)";
    for (std::size_t i = 0; i < net.elements.size(); ++i)
        std::cout << std::setw(14) << ("I(" + net.elements[i].name + ")");
    std::cout << "\n";
    for (std::size_t k : idx) {
        std::cout << "  " << std::left << std::setw(14) << fmt(r.tran.time[k]);
        for (std::size_t i = 0; i < net.elements.size() && i < r.tran.elementCurrents.size();
             ++i) {
            const double c = (k < r.tran.elementCurrents[i].size())
                                 ? r.tran.elementCurrents[i][k]
                                 : 0.0;
            std::cout << std::setw(14) << fmt(c);
        }
        std::cout << "\n";
    }
    std::cout << "提示: 'tnode <节点> [条数]' / 'telem <器件> [条数]' 查看完整波形，"
                 "'export tran 文件.csv' 导出全部节点电压与器件电压/电流。\n\n";
}

void printNetSummary(const Netlist& net) {
    std::cout << "节点 (" << net.nodeCount() << "): ";
    for (std::size_t n = 1; n < net.nodes.size(); ++n) std::cout << net.nodes[n] << " ";
    std::cout << "\n器件 (" << net.elements.size() << "):\n";
    for (const SpiceElement& se : net.elements) {
        std::cout << "  " << std::left << std::setw(8) << se.name << std::setw(11)
                  << typeName(se.element.type);
        const Element& e = se.element;
        switch (e.type) {
        case ElementType::Vcvs:
        case ElementType::OpAmp:
        case ElementType::Switch:
            std::cout << "nA=" << net.nodes[static_cast<std::size_t>(e.nodeA)]
                      << " nB=" << net.nodes[static_cast<std::size_t>(e.nodeB)]
                      << " ctrlA=" << net.nodes[static_cast<std::size_t>(e.ctrlA)]
                      << " ctrlB=" << net.nodes[static_cast<std::size_t>(e.ctrlB)]
                      << " value=" << fmt(e.value);
            break;
        case ElementType::Vccs:
            std::cout << "nA=" << net.nodes[static_cast<std::size_t>(e.nodeA)]
                      << " nB=" << net.nodes[static_cast<std::size_t>(e.nodeB)]
                      << " ctrlA=" << net.nodes[static_cast<std::size_t>(e.ctrlA)]
                      << " ctrlB=" << net.nodes[static_cast<std::size_t>(e.ctrlB)]
                      << " gm=" << fmt(e.value);
            break;
        case ElementType::Bjt:
        case ElementType::Mosfet:
        case ElementType::Jfet:
            std::cout << "A=" << net.nodes[static_cast<std::size_t>(e.nodeA)]
                      << " B=" << net.nodes[static_cast<std::size_t>(e.nodeB)]
                      << " C=" << net.nodes[static_cast<std::size_t>(e.nodeC)]
                      << (e.pnp ? " (P)" : " (N)");
            break;
        default:
            std::cout << "nA=" << net.nodes[static_cast<std::size_t>(e.nodeA)]
                      << " nB=" << net.nodes[static_cast<std::size_t>(e.nodeB)]
                      << " value=" << fmt(e.value);
            if (e.waveform == Waveform::Sine) std::cout << " SIN";
            if (e.waveform == Waveform::Pulse) std::cout << " PULSE";
            break;
        }
        std::cout << "\n";
    }
    std::cout << "分析指令: ";
    if (net.hasOp) std::cout << ".op ";
    if (net.hasDc) std::cout << ".dc ";
    if (net.hasAc) std::cout << ".ac ";
    if (net.hasTran) std::cout << ".tran ";
    if (!net.hasOp && !net.hasDc && !net.hasAc && !net.hasTran) std::cout << "(默认 .op)";
    std::cout << "\n";
}

struct Example {
    const char* name;
    const char* desc;
    const char* deck;
};

const Example kExamples[] = {
    {"rc_lowpass", "RC 低通滤波器 (.op/.ac/.tran)",
     "* RC low-pass filter\n"
     "V1 in 0 DC 5 AC 1\n"
     "R1 in out 1k\n"
     "C1 out 0 1u\n"
     ".op\n"
     ".ac dec 10 10 10k\n"
     ".tran 50u 5m\n"},
    {"divider", "电阻分压 (.op)",
     "* resistive divider\n"
     "V1 in 0 12\n"
     "R1 in out 4.7k\n"
     "R2 out 0 10k\n"
     ".op\n"},
    {"bjt_ce", "BJT 共射放大 (NPN Ebers-Moll, .op/.ac)",
     "* NPN common-emitter amplifier\n"
     "VCC vcc 0 10\n"
     "VIN in 0 DC 2 AC 0.01\n"
     "RB in b 47k\n"
     "RC vcc c 2.2k\n"
     "RE e 0 470\n"
     "Q1 c b e qn\n"
     ".model qn npn(is=1e-14 bf=150 br=1)\n"
     ".op\n"
     ".ac dec 5 100 1meg\n"},
    {"mosfet_cs", "MOSFET 共源放大 (NMOS level-1, .op/.ac)",
     "* NMOS common-source stage\n"
     "VDD vdd 0 10\n"
     "VGG g 0 DC 3 AC 0.01\n"
     "RD vdd d 1k\n"
     "M1 d g 0 nmod\n"
     ".model nmod nmos(vto=1 kp=1m lambda=0.01)\n"
     ".op\n"
     ".ac dec 5 100 1meg\n"},
    {"halfwave", "二极管半波整流 + 滤波电容 (.tran)",
     "* half-wave rectifier\n"
     "V1 in 0 SIN(0 5 1k)\n"
     "RS in a 10\n"
     "D1 a out\n"
     "C1 out 0 10u\n"
     "RL out 0 10k\n"
     ".tran 10u 5m\n"},
    {"rlc", "RLC 串联谐振 (.ac)",
     "* series RLC resonance\n"
     "V1 in 0 AC 1\n"
     "R1 in a 10\n"
     "L1 a b 1m\n"
     "C1 b 0 1u\n"
     ".ac dec 20 100 100k\n"},
    {"switch", "压控开关 (.op)",
     "* voltage-controlled switch\n"
     "V1 in 0 10\n"
     "VC ctrl 0 5\n"
     "S1 in out ctrl 0 sw1\n"
     "R1 out 0 1k\n"
     ".model sw1 sw(ron=1 roff=1e9 vth=2)\n"
     ".op\n"},
    {"opamp", "理想运放反相放大 (.op)",
     "* inverting op-amp\n"
     "V1 in 0 1\n"
     "R1 in n1 1k\n"
     "R2 n1 out 10k\n"
     "O1 out 0 0 n1 1e6\n"
     ".op\n"},
    {"jfet_cs", "JFET 共源 (.op)",
     "* N-JFET stage\n"
     "VDD vdd 0 10\n"
     "VG g 0 0\n"
     "RD vdd d 1k\n"
     "J1 d g 0 jm\n"
     ".model jm njf(vto=-2 beta=1e-4 lambda=0)\n"
     ".op\n"},
};
const int kExampleCount = static_cast<int>(sizeof(kExamples) / sizeof(kExamples[0]));

void printHelp() {
    std::cout <<
        "\n可用命令:\n"
        "  help                          显示本帮助\n"
        "  examples                      列出内置示例电路\n"
        "  example <n>                   载入第 n 个示例\n"
        "  load <文件>                   从文件载入 SPICE 网表\n"
        "  paste                         交互粘贴网表(以单独一行 .end 或 . 结束)\n"
        "  netlist                       显示当前网表\n"
        "  list                          显示节点/器件摘要\n"
        "  run                           运行网表中所有分析指令\n"
        "  op                            直流工作点(节点电压 + 每个器件 V/I/P/端子电流)\n"
        "  dc <源> <起> <止> <步>         直流扫描 (参数支持 1k/10u 等后缀)\n"
        "  ac <lin|dec|oct> <点> <f1> <f2> 交流扫描\n"
        "  tran <步长> <停止时间>         瞬态分析\n"
        "\n查询(针对最近一次分析结果):\n"
        "  v [节点]                      op 节点电压\n"
        "  i <器件> / p <器件>           op 器件电流 / 吸收功率\n"
        "  terms <器件>                  op 器件各端子电流\n"
        "  kcl                          op KCL 节点电流和校验\n"
        "  dcelem <器件>                dc 扫描中该器件的 V/I/P\n"
        "  acnode <节点> / acelem <器件> ac 相量(幅值∠相位)/交流功率\n"
        "  tnode <节点> [条数]           tran 节点波形(默认最多采样 20 行)\n"
        "  telem <器件> [条数]           tran 器件 V/I 波形\n"
        "\n其他:\n"
        "  export [op|dc|ac|tran] <文件> 导出 CSV(缺省用最近一次分析类型)\n"
        "  clear                         清空网表与结果\n"
        "  quit / exit                   退出\n\n";
}

void printExamples() {
    std::cout << "\n内置示例:\n";
    for (int i = 0; i < kExampleCount; ++i)
        std::cout << "  " << (i + 1) << ") " << std::left << std::setw(14) << kExamples[i].name
                  << kExamples[i].desc << "\n";
    std::cout << "用 'example <编号>' 载入。\n\n";
}

std::size_t pickSampleCount(std::size_t total, std::size_t want) {
    if (want == 0) want = 20;
    if (total <= want) return total;
    return want;
}

bool readFile(const std::string& path, std::string& out) {
    std::ifstream in(path);
    if (!in) return false;
    std::ostringstream ss;
    ss << in.rdbuf();
    out = ss.str();
    return true;
}

bool writeFile(const std::string& path, const std::string& content) {
    std::ofstream out(path);
    if (!out) return false;
    out << content;
    return static_cast<bool>(out);
}

} // namespace

int main() {
    std::cout << "CaO2 circuit simulator CLI " << version() << "  (输入 help 查看命令, example 1 开始体验)\n";
    std::string deck;
    Netlist net;
    bool hasNet = false;
    SpiceResult last;
    std::string lastKind;

    auto loadDeck = [&](const std::string& text) {
        deck = text;
        net = parseNetlist(text);
        hasNet = net.ok;
        last = SpiceResult{};
        lastKind.clear();
        if (!net.ok) {
            std::cout << "网表解析失败 (line " << net.errorLine << "): " << net.error << "\n";
        } else {
            std::cout << "网表已载入: " << net.nodeCount() << " 个节点, " << net.elements.size()
                      << " 个器件\n";
        }
    };

    std::string line;
    while (true) {
        std::cout << "cao2> " << std::flush;
        if (!std::getline(std::cin, line)) break;
        std::vector<std::string> tok = tokens(line);
        if (tok.empty()) continue;
        const std::string cmd = toLower(tok[0]);

        auto requireNet = [&]() -> bool {
            if (!hasNet) {
                std::cout << "错误: 还没有有效网表。先 'example 1' 或 'load <文件>'。\n";
                return false;
            }
            return true;
        };

        if (cmd == "quit" || cmd == "exit") {
            break;
        } else if (cmd == "help" || cmd == "?") {
            printHelp();
        } else if (cmd == "examples") {
            printExamples();
        } else if (cmd == "example") {
            if (tok.size() < 2) { printExamples(); continue; }
            int idx = 0;
            double n = 0;
            if (!parseEng(tok[1], n) || n < 1 || n > kExampleCount) {
                std::cout << "错误: 示例编号 1.." << kExampleCount << "\n";
                continue;
            }
            idx = static_cast<int>(n);
            loadDeck(kExamples[idx - 1].deck);
            std::cout << "已载入示例: " << kExamples[idx - 1].name << " — "
                      << kExamples[idx - 1].desc << "\n";
        } else if (cmd == "load") {
            if (tok.size() < 2) {
                std::cout << "用法: load <文件>\n";
                continue;
            }
            std::string text;
            if (!readFile(tok[1], text)) {
                std::cout << "错误: 无法读取文件 " << tok[1] << "\n";
                continue;
            }
            loadDeck(text);
        } else if (cmd == "paste") {
            std::cout << "请输入 SPICE 网表，以单独一行 .end（或 .）结束:\n";
            std::string pasted, l;
            while (std::getline(std::cin, l)) {
                const std::string tl = toLower(trim(l));
                if (tl == "." || tl == ".end") {
                    pasted += l + "\n";
                    break;
                }
                pasted += l + "\n";
            }
            loadDeck(pasted);
        } else if (cmd == "clear") {
            deck.clear();
            net = Netlist{};
            hasNet = false;
            last = SpiceResult{};
            lastKind.clear();
            std::cout << "已清空。\n";
        } else if (cmd == "netlist") {
            if (requireNet()) std::cout << "\n----- 当前网表 -----\n" << deck << "\n--------------------\n";
        } else if (cmd == "list" || cmd == "nodes" || cmd == "elems") {
            if (!requireNet()) continue;
            if (cmd == "list") {
                printNetSummary(net);
            } else if (cmd == "nodes") {
                for (std::size_t n = 0; n < net.nodes.size(); ++n)
                    std::cout << n << ": " << net.nodes[n] << "\n";
            } else {
                for (std::size_t i = 0; i < net.elements.size(); ++i)
                    std::cout << i << ": " << net.elements[i].name << " "
                              << typeName(net.elements[i].element.type) << "\n";
            }
        } else if (cmd == "op") {
            if (!requireNet()) continue;
            Netlist n = net;
            n.hasOp = true;
            n.hasDc = n.hasAc = n.hasTran = false;
            SpiceResult r = runNetlist(n);
            if (!r.ok) { std::cout << "求解失败: " << r.error << "\n"; continue; }
            printOp(net, r);
            last = std::move(r);
            lastKind = "op";
        } else if (cmd == "dc") {
            if (!requireNet()) continue;
            double start = 0, stop = 0, step = 0;
            if (tok.size() < 5 || !parseEng(tok[2], start) || !parseEng(tok[3], stop) ||
                !parseEng(tok[4], step)) {
                std::cout << "用法: dc <源名> <起> <止> <步>\n";
                continue;
            }
            Netlist n = net;
            n.hasOp = n.hasAc = n.hasTran = false;
            n.hasDc = true;
            n.dcSource = toLower(tok[1]);
            n.dcStart = start;
            n.dcStop = stop;
            n.dcStep = step;
            SpiceResult r = runNetlist(n);
            if (!r.ok) { std::cout << "求解失败: " << r.error << "\n"; continue; }
            printDc(net, r);
            last = std::move(r);
            lastKind = "dc";
        } else if (cmd == "ac") {
            if (!requireNet()) continue;
            double pts = 0, f1 = 0, f2 = 0;
            if (tok.size() < 5 || !parseEng(tok[2], pts) || !parseEng(tok[3], f1) ||
                !parseEng(tok[4], f2)) {
                std::cout << "用法: ac <lin|dec|oct> <点> <fstart> <fstop>\n";
                continue;
            }
            const std::string sweep = toLower(tok[1]);
            if (sweep != "lin" && sweep != "dec" && sweep != "oct") {
                std::cout << "错误: 扫描类型必须是 lin/dec/oct\n";
                continue;
            }
            Netlist n = net;
            n.hasOp = n.hasDc = n.hasTran = false;
            n.hasAc = true;
            n.acSweep = sweep;
            n.acPoints = static_cast<int>(pts + 0.5);
            n.acFStart = f1;
            n.acFStop = f2;
            SpiceResult r = runNetlist(n);
            if (!r.ok) { std::cout << "求解失败: " << r.error << "\n"; continue; }
            printAc(net, r);
            last = std::move(r);
            lastKind = "ac";
        } else if (cmd == "tran") {
            if (!requireNet()) continue;
            double step = 0, stop = 0;
            if (tok.size() < 3 || !parseEng(tok[1], step) || !parseEng(tok[2], stop)) {
                std::cout << "用法: tran <步长> <停止时间>\n";
                continue;
            }
            Netlist n = net;
            n.hasOp = n.hasDc = n.hasAc = false;
            n.hasTran = true;
            n.tranStep = step;
            n.tranStop = stop;
            SpiceResult r = runNetlist(n);
            if (!r.ok) { std::cout << "求解失败: " << r.error << "\n"; continue; }
            printTran(net, r);
            last = std::move(r);
            lastKind = "tran";
        } else if (cmd == "run") {
            if (!requireNet()) continue;
            SpiceResult r = runNetlist(net);
            if (!r.ok) { std::cout << "求解失败: " << r.error << "\n"; continue; }
            if (r.hasOp) printOp(net, r);
            if (!r.dc.empty()) printDc(net, r);
            if (!r.ac.empty()) printAc(net, r);
            if (r.tran.ok) printTran(net, r);
            last = std::move(r);
            lastKind = "run";
        } else if (cmd == "v") {
            if (last.op.empty()) { std::cout << "还没有 op 结果。先运行 'op' 或 'run'。\n"; continue; }
            if (tok.size() < 2) {
                for (std::size_t n = 0; n < net.nodes.size() && n < last.op.size(); ++n)
                    std::cout << "  V(" << net.nodes[n] << ") = " << fmt(last.op[n]) << " V\n";
            } else {
                const int idx = net.findNode(tok[1]);
                if (idx < 0) { std::cout << "未知节点: " << tok[1] << "\n"; continue; }
                std::cout << "V(" << net.nodes[static_cast<std::size_t>(idx)] << ") = "
                          << fmt(last.op[static_cast<std::size_t>(idx)]) << " V\n";
            }
        } else if (cmd == "i" || cmd == "p" || cmd == "terms") {
            if (last.opElements.empty()) { std::cout << "还没有 op 结果。先运行 'op'。\n"; continue; }
            if (tok.size() < 2) { std::cout << "用法: " << cmd << " <器件名>\n"; continue; }
            const int idx = net.findElement(tok[1]);
            if (idx < 0 || static_cast<std::size_t>(idx) >= last.opElements.size()) {
                std::cout << "未知器件: " << tok[1] << "\n";
                continue;
            }
            const std::size_t u = static_cast<std::size_t>(idx);
            const ElementState& st = last.opElements[u];
            if (cmd == "i") {
                std::cout << "I(" << net.elements[u].name << ") = " << fmt(st.current)
                          << " A (流入 nodeA)\n";
            } else if (cmd == "p") {
                std::cout << "P(" << net.elements[u].name << ") = " << fmt(st.power)
                          << " W (吸收功率)\n";
            } else {
                const char* tn = terminalNames(net.elements[u].element.type);
                std::cout << "端子电流 [" << tn << "]: ";
                for (std::size_t k = 0; k < st.terminalCurrents.size(); ++k)
                    std::cout << fmt(st.terminalCurrents[k]) << (k + 1 < st.terminalCurrents.size() ? ", " : "");
                std::cout << " A\n";
            }
        } else if (cmd == "kcl") {
            if (last.opElements.empty() || last.op.empty()) {
                std::cout << "还没有 op 结果。先运行 'op'。\n";
                continue;
            }
            std::vector<double> sum(net.nodes.size(), 0.0);
            for (std::size_t i = 0; i < net.elements.size() && i < last.opElements.size(); ++i) {
                const Element& e = net.elements[i].element;
                const ElementState& st = last.opElements[i];
                if (st.terminalCurrents.empty()) continue;
                const int nodes[3] = {e.nodeA, e.nodeB, e.nodeC};
                const int nt = isThreeTerminal(e.type) ? 3 : 2;
                for (int k = 0; k < nt; ++k) {
                    const int nd = nodes[k];
                    if (nd > 0 && static_cast<std::size_t>(nd) < sum.size() &&
                        static_cast<std::size_t>(k) < st.terminalCurrents.size())
                        sum[static_cast<std::size_t>(nd)] += st.terminalCurrents[static_cast<std::size_t>(k)];
                }
            }
            double worst = 0.0;
            for (std::size_t n = 1; n < sum.size(); ++n) worst = std::max(worst, std::fabs(sum[n]));
            std::cout << "KCL 校验: 最大节点电流和 = " << fmt(worst) << " A\n";
            for (std::size_t n = 1; n < sum.size(); ++n) {
                if (std::fabs(sum[n]) > 1e-9)
                    std::cout << "  节点 " << net.nodes[n] << ": sum I = " << fmt(sum[n]) << " A\n";
            }
        } else if (cmd == "dcelem") {
            if (last.dc.empty()) { std::cout << "还没有 dc 结果。先运行 'dc'。\n"; continue; }
            if (tok.size() < 2) { std::cout << "用法: dcelem <器件名>\n"; continue; }
            const int idx = net.findElement(tok[1]);
            if (idx < 0) { std::cout << "未知器件: " << tok[1] << "\n"; continue; }
            const std::size_t u = static_cast<std::size_t>(idx);
            std::cout << "  " << std::left << std::setw(12) << "sweep" << std::setw(13) << "V(V)"
                      << std::setw(13) << "I(A)" << std::setw(13) << "P(W)" << "\n";
            for (const DcPoint& p : last.dc) {
                const ElementState st = (u < p.elements.size()) ? p.elements[u] : ElementState{};
                std::cout << "  " << std::left << std::setw(12) << fmt(p.sweepValue)
                          << std::setw(13) << fmt(st.voltage) << std::setw(13) << fmt(st.current)
                          << std::setw(13) << fmt(st.power) << "\n";
            }
        } else if (cmd == "acnode") {
            if (last.ac.empty()) { std::cout << "还没有 ac 结果。先运行 'ac'。\n"; continue; }
            if (tok.size() < 2) { std::cout << "用法: acnode <节点名>\n"; continue; }
            const int idx = net.findNode(tok[1]);
            if (idx < 0) { std::cout << "未知节点: " << tok[1] << "\n"; continue; }
            for (const AcPoint& p : last.ac) {
                const std::complex<double> v =
                    (static_cast<std::size_t>(idx) < p.nodeVoltages.size())
                        ? p.nodeVoltages[static_cast<std::size_t>(idx)]
                        : std::complex<double>(0, 0);
                std::cout << "  f=" << fmt(p.freq) << " Hz  V=" << fmtC(v) << "\n";
            }
        } else if (cmd == "acelem") {
            if (last.ac.empty()) { std::cout << "还没有 ac 结果。先运行 'ac'。\n"; continue; }
            if (tok.size() < 2) { std::cout << "用法: acelem <器件名>\n"; continue; }
            const int idx = net.findElement(tok[1]);
            if (idx < 0) { std::cout << "未知器件: " << tok[1] << "\n"; continue; }
            const std::size_t u = static_cast<std::size_t>(idx);
            std::cout << "  " << std::left << std::setw(12) << "freq(Hz)" << std::setw(18)
                      << "V" << std::setw(18) << "I" << "P(W)\n";
            for (const AcPoint& p : last.ac) {
                const AcElementState st =
                    (u < p.elements.size()) ? p.elements[u] : AcElementState{};
                std::cout << "  " << std::left << std::setw(12) << fmt(p.freq) << std::setw(18)
                          << fmtC(st.voltage) << std::setw(18) << fmtC(st.current)
                          << fmt(st.power.real()) << (st.power.imag() >= 0 ? "+j" : "-j")
                          << fmt(std::fabs(st.power.imag())) << "\n";
            }
        } else if (cmd == "tnode" || cmd == "telem") {
            if (!last.tran.ok) { std::cout << "还没有 tran 结果。先运行 'tran'。\n"; continue; }
            if (tok.size() < 2) { std::cout << "用法: " << cmd << " <名称> [条数]\n"; continue; }
            std::size_t want = 20;
            if (tok.size() >= 3) {
                double w = 20;
                if (parseEng(tok[2], w) && w >= 1) want = static_cast<std::size_t>(w);
            }
            const std::size_t nTime = last.tran.time.size();
            const std::size_t count = pickSampleCount(nTime, want);
            std::vector<std::size_t> idx;
            if (nTime <= count) {
                for (std::size_t k = 0; k < nTime; ++k) idx.push_back(k);
            } else {
                for (std::size_t i = 0; i < count; ++i)
                    idx.push_back(i * (nTime - 1) / (count - 1));
                std::sort(idx.begin(), idx.end());
                idx.erase(std::unique(idx.begin(), idx.end()), idx.end());
            }
            if (cmd == "tnode") {
                const int nidx = net.findNode(tok[1]);
                if (nidx < 0 || static_cast<std::size_t>(nidx) >= last.tran.nodeVoltages.size()) {
                    std::cout << "未知节点: " << tok[1] << "\n";
                    continue;
                }
                const std::vector<double>& series =
                    last.tran.nodeVoltages[static_cast<std::size_t>(nidx)];
                std::cout << "  " << std::left << std::setw(13) << "t(s)" << "V(V)\n";
                for (std::size_t k : idx)
                    std::cout << "  " << std::left << std::setw(13) << fmt(last.tran.time[k])
                              << fmt(series[k]) << "\n";
            } else {
                const int eidx = net.findElement(tok[1]);
                if (eidx < 0 || static_cast<std::size_t>(eidx) >= last.tran.elementCurrents.size()) {
                    std::cout << "未知器件: " << tok[1] << "\n";
                    continue;
                }
                const std::size_t u = static_cast<std::size_t>(eidx);
                const std::vector<double>& vs = last.tran.elementVoltages[u];
                const std::vector<double>& cs = last.tran.elementCurrents[u];
                std::cout << "  " << std::left << std::setw(13) << "t(s)" << std::setw(13)
                          << "V(V)" << "I(A)\n";
                for (std::size_t k : idx)
                    std::cout << "  " << std::left << std::setw(13) << fmt(last.tran.time[k])
                              << std::setw(13) << fmt(vs[k]) << fmt(cs[k]) << "\n";
            }
        } else if (cmd == "export") {
            if (lastKind.empty()) { std::cout << "还没有可导出的结果。\n"; continue; }
            std::string kind = lastKind;
            std::string path;
            if (tok.size() == 2) {
                path = tok[1];
            } else if (tok.size() >= 3) {
                kind = toLower(tok[1]);
                path = tok[2];
            } else {
                std::cout << "用法: export [op|dc|ac|tran] <文件.csv>\n";
                continue;
            }
            std::ostringstream csv;
            csv << std::setprecision(10);
            if (kind == "op") {
                if (last.op.empty()) { std::cout << "没有 op 数据可导出。\n"; continue; }
                csv << "# node voltages\nnode,voltage\n";
                for (std::size_t n = 0; n < net.nodes.size() && n < last.op.size(); ++n)
                    csv << net.nodes[n] << "," << last.op[n] << "\n";
                csv << "# element states\nelement,type,voltage,current,power,term0,term1,term2\n";
                for (std::size_t i = 0; i < net.elements.size() && i < last.opElements.size(); ++i) {
                    const ElementState& st = last.opElements[i];
                    csv << net.elements[i].name << "," << typeName(net.elements[i].element.type)
                        << "," << st.voltage << "," << st.current << "," << st.power;
                    for (std::size_t k = 0; k < 3; ++k)
                        csv << "," << (k < st.terminalCurrents.size() ? st.terminalCurrents[k] : 0.0);
                    csv << "\n";
                }
            } else if (kind == "dc") {
                if (last.dc.empty()) { std::cout << "没有 dc 数据可导出。\n"; continue; }
                csv << "sweep";
                for (std::size_t n = 1; n < net.nodes.size(); ++n) csv << ",V_" << net.nodes[n];
                for (const SpiceElement& se : net.elements)
                    csv << ",I_" << se.name << ",P_" << se.name;
                csv << "\n";
                for (const DcPoint& p : last.dc) {
                    csv << p.sweepValue;
                    for (std::size_t n = 1; n < net.nodes.size(); ++n)
                        csv << "," << (n < p.nodeVoltages.size() ? p.nodeVoltages[n] : 0.0);
                    for (std::size_t i = 0; i < net.elements.size(); ++i) {
                        const ElementState st =
                            (i < p.elements.size()) ? p.elements[i] : ElementState{};
                        csv << "," << st.current << "," << st.power;
                    }
                    csv << "\n";
                }
            } else if (kind == "ac") {
                if (last.ac.empty()) { std::cout << "没有 ac 数据可导出。\n"; continue; }
                csv << "freq";
                for (std::size_t n = 1; n < net.nodes.size(); ++n)
                    csv << ",V_" << net.nodes[n] << "_mag,V_" << net.nodes[n] << "_phase_deg";
                for (const SpiceElement& se : net.elements)
                    csv << ",I_" << se.name << "_mag,I_" << se.name << "_phase_deg,P_" << se.name
                        << "_real,P_" << se.name << "_imag";
                csv << "\n";
                for (const AcPoint& p : last.ac) {
                    csv << p.freq;
                    for (std::size_t n = 1; n < net.nodes.size(); ++n) {
                        const std::complex<double> v =
                            (n < p.nodeVoltages.size()) ? p.nodeVoltages[n]
                                                        : std::complex<double>(0, 0);
                        csv << "," << std::abs(v) << ","
                            << std::arg(v) * 180.0 / kPi;
                    }
                    for (std::size_t i = 0; i < net.elements.size(); ++i) {
                        const AcElementState st =
                            (i < p.elements.size()) ? p.elements[i] : AcElementState{};
                        csv << "," << std::abs(st.current) << ","
                            << std::arg(st.current) * 180.0 / kPi << "," << st.power.real() << ","
                            << st.power.imag();
                    }
                    csv << "\n";
                }
            } else if (kind == "tran") {
                if (!last.tran.ok) { std::cout << "没有 tran 数据可导出。\n"; continue; }
                csv << "time";
                for (std::size_t n = 1; n < net.nodes.size(); ++n) csv << ",V_" << net.nodes[n];
                for (const SpiceElement& se : net.elements)
                    csv << ",I_" << se.name << ",V_" << se.name;
                csv << "\n";
                for (std::size_t k = 0; k < last.tran.time.size(); ++k) {
                    csv << last.tran.time[k];
                    for (std::size_t n = 1; n < net.nodes.size(); ++n) {
                        const double v =
                            (n < last.tran.nodeVoltages.size() &&
                             k < last.tran.nodeVoltages[n].size())
                                ? last.tran.nodeVoltages[n][k]
                                : 0.0;
                        csv << "," << v;
                    }
                    for (std::size_t i = 0; i < net.elements.size(); ++i) {
                        const double cur =
                            (i < last.tran.elementCurrents.size() &&
                             k < last.tran.elementCurrents[i].size())
                                ? last.tran.elementCurrents[i][k]
                                : 0.0;
                        const double vol =
                            (i < last.tran.elementVoltages.size() &&
                             k < last.tran.elementVoltages[i].size())
                                ? last.tran.elementVoltages[i][k]
                                : 0.0;
                        csv << "," << cur << "," << vol;
                    }
                    csv << "\n";
                }
            } else {
                std::cout << "不支持的类型: " << kind << " (用 op/dc/ac/tran)\n";
                continue;
            }
            if (writeFile(path, csv.str())) std::cout << "已导出 " << kind << " -> " << path << "\n";
            else std::cout << "错误: 无法写入 " << path << "\n";
        } else {
            std::cout << "未知命令: " << tok[0] << " (输入 help 查看命令)\n";
        }
    }
    std::cout << "bye\n";
    return 0;
}
