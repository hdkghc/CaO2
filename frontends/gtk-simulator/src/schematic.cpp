/** @file src/schematic.cpp
 *  @brief Editable circuit schematic model + SPICE netlist generation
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
#include "schematic.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <map>
#include <sstream>
#include <utility>

namespace cao2 {
namespace gui {

namespace {

using Kind = SchematicComponent::Kind;

int kindIndex(Kind kind) { return static_cast<int>(kind); }

bool valueValid(Kind kind, double value) {
    if (!std::isfinite(value)) return false;
    switch (kind) {
    case Kind::Resistor:
    case Kind::Capacitor:
    case Kind::Inductor:
        return value > 0.0;
    case Kind::VoltageSource:
    case Kind::CurrentSource:
        return true;
    case Kind::Diode:
    case Kind::Ground:
        return true;
    }
    return false;
}

std::string toLower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

long long vertexKey(int x, int y) {
    return (static_cast<long long>(x) << 32) | static_cast<unsigned int>(y);
}

struct Dsu {
    std::vector<int> parent;
    std::vector<unsigned char> rank;

    int add() {
        const int idx = static_cast<int>(parent.size());
        parent.push_back(idx);
        rank.push_back(0);
        return idx;
    }
    int find(int a) {
        int root = a;
        while (parent[static_cast<std::size_t>(root)] != root)
            root = parent[static_cast<std::size_t>(root)];
        while (parent[static_cast<std::size_t>(a)] != root) {
            const int next = parent[static_cast<std::size_t>(a)];
            parent[static_cast<std::size_t>(a)] = root;
            a = next;
        }
        return root;
    }
    void unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (rank[static_cast<std::size_t>(a)] < rank[static_cast<std::size_t>(b)])
            std::swap(a, b);
        parent[static_cast<std::size_t>(b)] = a;
        if (rank[static_cast<std::size_t>(a)] == rank[static_cast<std::size_t>(b)])
            ++rank[static_cast<std::size_t>(a)];
    }
};

// ---------------------------------------------------------------------------
// Gate chip netlist expansion
// ---------------------------------------------------------------------------
// Each gate becomes a small SPICE subcircuit using only elements the parser
// understands: voltage-controlled switches S (ideal model), level-1 MOSFETs M
// (CMOS model), or NPN BJTs Q plus resistors R (RTL model).  A hidden DC
// source drives the gate's internal supply node from ground.  Every generated
// element records which gate pin (if any) each terminal attaches to so the
// schematic can compute per-pin currents for wire-flow animation.
struct GateEmitter {
    const SchematicGate& g;
    std::vector<std::string> pinName;
    std::string pre;      ///< lowercase gate name, unique prefix
    std::string vddName;  ///< internal supply node name
    int& ordinal;
    std::ostringstream& os;

    struct End {
        std::string name;
        int pin = -1;
    };
    struct Elem {
        int ordinal = 0;
        End t[3];
        int n = 0;
    };
    std::vector<Elem> elems;

    GateEmitter(const SchematicGate& gate, std::vector<std::string> pins, int& ord,
                std::ostringstream& out)
        : g(gate), pinName(std::move(pins)), ordinal(ord), os(out) {
        pre = toLower(g.name);
        vddName = pre + "_vdd";
    }

    End P(int pin) const { return End{pinName[static_cast<std::size_t>(pin)], pin}; }
    End I(const std::string& tag) const { return End{pre + "_" + tag, -1}; }
    End Z() const { return End{"0", -1}; }
    End Sup() const { return End{vddName, -1}; }

    void record(int ord, const End* t, int n) {
        Elem e;
        e.ordinal = ord;
        e.n = n;
        for (int k = 0; k < n; ++k) e.t[k] = t[k];
        elems.push_back(e);
    }
    void addV(const std::string& tag, const End& a, const End& b, double v) {
        os << "V" << pre << tag << " " << a.name << " " << b.name << " " << v << "\n";
        End t[2] = {a, b};
        record(ordinal++, t, 2);
    }
    void addR(const std::string& tag, const End& a, const End& b, double r) {
        os << "R" << pre << tag << " " << a.name << " " << b.name << " " << r << "\n";
        End t[2] = {a, b};
        record(ordinal++, t, 2);
    }
    void addC(const std::string& tag, const End& a, const End& b, double c) {
        os << "C" << pre << tag << " " << a.name << " " << b.name << " " << c << "\n";
        End t[2] = {a, b};
        record(ordinal++, t, 2);
    }
    void addM(const std::string& tag, const End& d, const End& gate, const End& s, bool pmos) {
        os << "M" << pre << tag << " " << d.name << " " << gate.name << " " << s.name << " "
           << pre << (pmos ? "p" : "n") << "\n";
        End t[3] = {d, gate, s};
        record(ordinal++, t, 3);
    }
    void addQ(const std::string& tag, const End& c, const End& b, const End& e) {
        os << "Q" << pre << tag << " " << c.name << " " << b.name << " " << e.name << " " << pre
           << "q\n";
        End t[3] = {c, b, e};
        record(ordinal++, t, 3);
    }
    void addS(const std::string& tag, const End& a, const End& b, const End& ca, const End& cb,
              const char* modelSuffix) {
        os << "S" << pre << tag << " " << a.name << " " << b.name << " " << ca.name << " "
           << cb.name << " " << pre << modelSuffix << "\n";
        End t[2] = {a, b};
        record(ordinal++, t, 2);
    }

    // ---- ideal gates: switches with Ron/Roff and logic threshold Vth ----
    void idealInv(const std::string& tag, const End& in, const End& out) {
        // pull-up closed when in < Vth (0 - in > -Vth), pull-down when in > Vth
        addS(tag + "p", out, Sup(), Z(), in, "sn");
        addS(tag + "n", out, Z(), in, Z(), "sp");
    }
    void idealNand(const std::string& tag, const End& a, const End& b, const End& out) {
        addS(tag + "pa", out, Sup(), Z(), a, "sn");
        addS(tag + "pb", out, Sup(), Z(), b, "sn");
        addS(tag + "na", out, I(tag + "m"), a, Z(), "sp");
        addS(tag + "nb", I(tag + "m"), Z(), b, Z(), "sp");
    }
    void idealNor(const std::string& tag, const End& a, const End& b, const End& out) {
        addS(tag + "pa", I(tag + "m"), Sup(), Z(), a, "sn");
        addS(tag + "pb", out, I(tag + "m"), Z(), b, "sn");
        addS(tag + "na", out, Z(), a, Z(), "sp");
        addS(tag + "nb", out, Z(), b, Z(), "sp");
    }
    void idealXorCore(const std::string& p, const End& a, const End& b, const End& out) {
        const End t1 = I(p + "1");
        const End t2 = I(p + "2");
        const End t3 = I(p + "3");
        idealNand(p + "n1", a, b, t1);
        idealNand(p + "n2", a, t1, t2);
        idealNand(p + "n3", b, t1, t3);
        idealNand(p + "n4", t2, t3, out);
    }

    // ---- CMOS gates: level-1 PMOS/NMOS transistor networks ----
    void cmosInv(const std::string& tag, const End& in, const End& out) {
        addM(tag + "p", out, in, Sup(), true);
        addM(tag + "n", out, in, Z(), false);
    }
    void cmosNand(const std::string& tag, const End& a, const End& b, const End& out) {
        addM(tag + "pa", out, a, Sup(), true);
        addM(tag + "pb", out, b, Sup(), true);
        addM(tag + "na", out, a, I(tag + "m"), false);
        addM(tag + "nb", I(tag + "m"), b, Z(), false);
        // bleed keeps the series stack midpoint referenced when both NMOS are off
        addR(tag + "mg", I(tag + "m"), Z(), 1e8);
    }
    void cmosNor(const std::string& tag, const End& a, const End& b, const End& out) {
        addM(tag + "pa", I(tag + "m"), a, Sup(), true);
        addM(tag + "pb", out, b, I(tag + "m"), true);
        addM(tag + "na", out, a, Z(), false);
        addM(tag + "nb", out, b, Z(), false);
        // bleed keeps the series stack midpoint referenced when both PMOS are off
        addR(tag + "mg", I(tag + "m"), Z(), 1e8);
    }
    void cmosXorCore(const std::string& p, const End& a, const End& b, const End& out) {
        const End t1 = I(p + "1");
        const End t2 = I(p + "2");
        const End t3 = I(p + "3");
        cmosNand(p + "n1", a, b, t1);
        cmosNand(p + "n2", a, t1, t2);
        cmosNand(p + "n3", b, t1, t3);
        cmosNand(p + "n4", t2, t3, out);
    }

    // ---- BJT gates: resistor-transistor logic (NPN Ebers-Moll + Rb/Rc) ----
    void bjtInv(const std::string& tag, const End& in, const End& out) {
        const End base = I(tag + "b");
        addR(tag + "rb", in, base, g.rBase);
        addQ(tag + "q", out, base, Z());
        addR(tag + "rc", Sup(), out, g.rPull);
    }
    void bjtNand(const std::string& tag, const End& a, const End& b, const End& out) {
        const End b1 = I(tag + "b1");
        const End b2 = I(tag + "b2");
        const End em = I(tag + "e");
        addR(tag + "rba", a, b1, g.rBase);
        addQ(tag + "qa", out, b1, em);
        addR(tag + "rbb", b, b2, g.rBase);
        addQ(tag + "qb", em, b2, Z());
        addR(tag + "rc", Sup(), out, g.rPull);
    }
    void bjtNor(const std::string& tag, const End& a, const End& b, const End& out) {
        const End b1 = I(tag + "b1");
        const End b2 = I(tag + "b2");
        addR(tag + "rba", a, b1, g.rBase);
        addQ(tag + "qa", out, b1, Z());
        addR(tag + "rbb", b, b2, g.rBase);
        addQ(tag + "qb", out, b2, Z());
        addR(tag + "rc", Sup(), out, g.rPull);
    }
    void bjtXorCore(const std::string& p, const End& a, const End& b, const End& out) {
        const End t1 = I(p + "1");
        const End t2 = I(p + "2");
        const End t3 = I(p + "3");
        bjtNand(p + "n1", a, b, t1);
        bjtNand(p + "n2", a, t1, t2);
        bjtNand(p + "n3", b, t1, t3);
        bjtNand(p + "n4", t2, t3, out);
    }

    // ---- model-dispatched single gates used to compose sequential ICs ----
    void emitInv(const char* tag, const End& in, const End& out) {
        if (g.model == GateModel::Ideal) idealInv(tag, in, out);
        else if (g.model == GateModel::Cmos) cmosInv(tag, in, out);
        else bjtInv(tag, in, out);
    }
    void emitNand(const char* tag, const End& a, const End& b, const End& out) {
        if (g.model == GateModel::Ideal) idealNand(tag, a, b, out);
        else if (g.model == GateModel::Cmos) cmosNand(tag, a, b, out);
        else bjtNand(tag, a, b, out);
    }
    void emitNor(const char* tag, const End& a, const End& b, const End& out) {
        if (g.model == GateModel::Ideal) idealNor(tag, a, b, out);
        else if (g.model == GateModel::Cmos) cmosNor(tag, a, b, out);
        else bjtNor(tag, a, b, out);
    }
    void emitXor(const char* p, const End& a, const End& b, const End& out) {
        if (g.model == GateModel::Ideal) idealXorCore(p, a, b, out);
        else if (g.model == GateModel::Cmos) cmosXorCore(p, a, b, out);
        else bjtXorCore(p, a, b, out);
    }

    // ---- sequential ICs: latches and flip-flops built from the gate nets ----
    // SR latch: cross-coupled NOR gates.  S = P0, R = P1, Q = P2, Qbar = P3.
    // A weak pull-down on Qbar breaks the symmetric power-up metastable state
    // (both outputs at mid-rail) so the latch starts at Q = 1 deterministically.
    void emitSrLatch() {
        emitNor("sa", P(1), P(3), P(2));  // Q  = NOR(R, Qbar)
        emitNor("sb", P(0), P(2), P(3));  // Qb = NOR(S, Q)
        addR("bias", P(3), Z(), 1e6);
    }
    // D latch (transparent while EN is high): inverter + 4 NAND cells.
    void emitDlatch(const char* pfx, const End& d, const End& en, const End& q, const End& qn) {
        const std::string p(pfx);
        const End db = I(p + "db");
        const End sb = I(p + "sb");
        const End rb = I(p + "rb");
        emitInv((p + "i").c_str(), d, db);
        emitNand((p + "na").c_str(), d, en, sb);
        emitNand((p + "nb").c_str(), db, en, rb);
        emitNand((p + "nc").c_str(), sb, qn, q);
        emitNand((p + "nd").c_str(), rb, q, qn);
        addR((p + "bias").c_str(), qn, Z(), 1e6);  // bias power-up to q = 1
    }
    // Master-slave D flip-flop, rising clock edge: two D latches on CLK/CLKbar.
    void emitDff(const char* pfx, const End& d, const End& clk, const End& q, const End& qn) {
        const std::string p(pfx);
        const End ckb = I(p + "ckb");
        const End mq = I(p + "mq");
        const End mqn = I(p + "mqn");
        emitInv((p + "ci").c_str(), clk, ckb);
        emitDlatch((p + "m_").c_str(), d, ckb, mq, mqn);  // master: CLK low
        emitDlatch((p + "s_").c_str(), mq, clk, q, qn);   // slave: CLK high
        // dynamic storage on the master nodes: anchors the held state through
        // clock edges (prevents master/slave ones-catching races) and gives
        // the latch a well-defined power-up trajectory
        addC((p + "cm").c_str(), mq, Z(), 4.7e-11);
        addC((p + "cmn").c_str(), mqn, Z(), 4.7e-11);
    }
    // JK flip-flop core: D = NAND(NAND(J,Qbar), NAND(Kbar,Q)) feeding a
    // master-slave D flip-flop (rising clock edge).
    void emitJkCore(const End& j, const End& clk, const End& k, const End& q, const End& qn) {
        const End kb = I("kkb");
        const End d1 = I("kd1");
        const End d2 = I("kd2");
        const End dd = I("kd");
        emitInv("ki", k, kb);
        emitNand("kn1", j, qn, d1);
        emitNand("kn2", kb, q, d2);
        emitNand("kn3", d1, d2, dd);
        emitDff("kf", dd, clk, q, qn);
    }
    void emitJkff() {
        emitJkCore(P(0), P(1), P(2), P(3), P(4));
    }
    // T flip-flop: a JK flip-flop with J = K = T (T=1 toggles on each edge).
    void emitTff() {
        emitJkCore(P(0), P(1), P(0), P(2), P(3));
    }

    void emit() {
        addV("dd", Sup(), Z(), g.vdd);  // hidden supply: <pre>_vdd = vdd
        if (g.model == GateModel::Ideal) {
            // hysteresis breaks the bistable switch-state oscillation that
            // cross-coupled latch loops (sequential ICs) otherwise trigger
            // during the power-up DC solve: mid-rail control voltages sit in
            // the hys band and keep their first-assigned state, so Newton
            // converges to a consistent switch configuration instead of
            // freezing in a contradictory one
            os << ".model " << pre << "sp sw(ron=" << g.ron << " roff=" << g.roff
               << " vth=" << g.vth << " hys=0.2)\n";
            os << ".model " << pre << "sn sw(ron=" << g.ron << " roff=" << g.roff
               << " vth=" << -g.vth << " hys=0.2)\n";
        } else if (g.model == GateModel::Cmos) {
            os << ".model " << pre << "n nmos(vto=" << g.vto << " kp=" << g.kp
               << " lambda=0.05)\n";
            os << ".model " << pre << "p pmos(vto=" << -g.vto << " kp=" << g.kp
               << " lambda=0.05)\n";
        } else {
            os << ".model " << pre << "q npn(is=1e-14 bf=" << g.beta << " br=1)\n";
        }

        if (g.kind == GateKind::Not) {
            const End a = P(0), y = P(1);
            if (g.model == GateModel::Ideal) idealInv("a", a, y);
            else if (g.model == GateModel::Cmos) cmosInv("a", a, y);
            else bjtInv("a", a, y);
            return;
        }
        if (g.sequential()) {
            switch (g.kind) {
            case GateKind::SrLatch:
                emitSrLatch();
                break;
            case GateKind::DLatch:
                emitDlatch("la", P(0), P(1), P(2), P(3));
                break;
            case GateKind::DFlop:
                emitDff("fa", P(0), P(1), P(2), P(3));
                break;
            case GateKind::JKFlop:
                emitJkff();
                break;
            case GateKind::TFlop:
                emitTff();
                break;
            default:
                break;
            }
            return;
        }
        const End a = P(0), b = P(1), y = P(2);
        switch (g.kind) {
        case GateKind::Nand:
            if (g.model == GateModel::Ideal) idealNand("a", a, b, y);
            else if (g.model == GateModel::Cmos) cmosNand("a", a, b, y);
            else bjtNand("a", a, b, y);
            break;
        case GateKind::Nor:
            if (g.model == GateModel::Ideal) idealNor("a", a, b, y);
            else if (g.model == GateModel::Cmos) cmosNor("a", a, b, y);
            else bjtNor("a", a, b, y);
            break;
        case GateKind::And:
            if (g.model == GateModel::Ideal) {
                idealNand("a", a, b, I("nd"));
                idealInv("b", I("nd"), y);
            } else if (g.model == GateModel::Cmos) {
                cmosNand("a", a, b, I("nd"));
                cmosInv("b", I("nd"), y);
            } else {
                bjtNand("a", a, b, I("nd"));
                bjtInv("b", I("nd"), y);
            }
            break;
        case GateKind::Or:
            if (g.model == GateModel::Ideal) {
                idealNor("a", a, b, I("nr"));
                idealInv("b", I("nr"), y);
            } else if (g.model == GateModel::Cmos) {
                cmosNor("a", a, b, I("nr"));
                cmosInv("b", I("nr"), y);
            } else {
                bjtNor("a", a, b, I("nr"));
                bjtInv("b", I("nr"), y);
            }
            break;
        case GateKind::Xor:
            if (g.model == GateModel::Ideal) idealXorCore("x", a, b, y);
            else if (g.model == GateModel::Cmos) cmosXorCore("x", a, b, y);
            else bjtXorCore("x", a, b, y);
            break;
        case GateKind::Xnor:
            if (g.model == GateModel::Ideal) {
                idealXorCore("x", a, b, I("xo"));
                idealInv("b", I("xo"), y);
            } else if (g.model == GateModel::Cmos) {
                cmosXorCore("x", a, b, I("xo"));
                cmosInv("b", I("xo"), y);
            } else {
                bjtXorCore("x", a, b, I("xo"));
                bjtInv("b", I("xo"), y);
            }
            break;
        case GateKind::Not:
            break;
        default:
            break;
        }
    }
};

} // namespace

const char* Schematic::kindName(Kind kind) {
    switch (kind) {
    case Kind::Resistor: return "电阻";
    case Kind::Capacitor: return "电容";
    case Kind::Inductor: return "电感";
    case Kind::VoltageSource: return "电压源";
    case Kind::CurrentSource: return "电流源";
    case Kind::Diode: return "二极管";
    case Kind::Ground: return "接地";
    }
    return "元件";
}

const char* Schematic::kindUnit(Kind kind) {
    switch (kind) {
    case Kind::Resistor: return "Ω";
    case Kind::Capacitor: return "F";
    case Kind::Inductor: return "H";
    case Kind::VoltageSource: return "V";
    case Kind::CurrentSource: return "A";
    case Kind::Diode:
    case Kind::Ground: return "";
    }
    return "";
}

const char* Schematic::gateKindName(GateKind kind) {
    switch (kind) {
    case GateKind::Not: return "非门";
    case GateKind::And: return "与门";
    case GateKind::Or: return "或门";
    case GateKind::Nand: return "与非门";
    case GateKind::Nor: return "或非门";
    case GateKind::Xor: return "异或门";
    case GateKind::Xnor: return "同或门";
    case GateKind::SrLatch: return "SR锁存器";
    case GateKind::DLatch: return "D锁存器";
    case GateKind::DFlop: return "D触发器";
    case GateKind::JKFlop: return "JK触发器";
    case GateKind::TFlop: return "T触发器";
    }
    return "门";
}

const char* Schematic::gateModelName(GateModel model) {
    switch (model) {
    case GateModel::Ideal: return "理想门";
    case GateModel::Cmos: return "CMOS 级";
    case GateModel::Bjt: return "BJT 级";
    }
    return "门模型";
}

const char* Schematic::gateModelTag(GateModel model) {
    switch (model) {
    case GateModel::Ideal: return "理想";
    case GateModel::Cmos: return "CMOS";
    case GateModel::Bjt: return "BJT";
    }
    return "";
}

bool Schematic::gateValid(const SchematicGate& g) {
    if (!std::isfinite(g.vdd) || !(g.vdd > 0.0)) return false;
    switch (g.model) {
    case GateModel::Ideal:
        return std::isfinite(g.vth) && g.vth > 0.0 && g.vth < g.vdd && std::isfinite(g.ron) &&
               g.ron > 0.0 && std::isfinite(g.roff) && g.roff > g.ron;
    case GateModel::Cmos:
        return std::isfinite(g.vto) && g.vto > 0.0 && g.vto < g.vdd && std::isfinite(g.kp) &&
               g.kp > 0.0;
    case GateModel::Bjt:
        return std::isfinite(g.rBase) && g.rBase > 0.0 && std::isfinite(g.rPull) &&
               g.rPull > 0.0 && std::isfinite(g.beta) && g.beta > 0.0;
    }
    return false;
}

std::string Schematic::formatValue(Kind kind, double value) {
    const char* unit = kindUnit(kind);
    if (!unit || !*unit) return "";
    if (!std::isfinite(value)) return "?";
    const double a = std::fabs(value);
    const char* prefix = "";
    double scaled = value;
    if (a >= 1e9) {
        prefix = "G";
        scaled = value / 1e9;
    } else if (a >= 1e6) {
        prefix = "M";
        scaled = value / 1e6;
    } else if (a >= 1e3) {
        prefix = "k";
        scaled = value / 1e3;
    } else if (a >= 1.0 || a == 0.0) {
        prefix = "";
        scaled = value;
    } else if (a >= 1e-3) {
        prefix = "m";
        scaled = value / 1e-3;
    } else if (a >= 1e-6) {
        prefix = "µ";
        scaled = value / 1e-6;
    } else if (a >= 1e-9) {
        prefix = "n";
        scaled = value / 1e-9;
    } else {
        prefix = "p";
        scaled = value / 1e-12;
    }
    char buf[40];
    std::snprintf(buf, sizeof(buf), "%.4g", scaled);
    return std::string(buf) + prefix + unit;
}

void Schematic::clear() {
    components_.clear();
    gates_.clear();
    wires_.clear();
    nextId_ = 1;
    for (int& c : counters_) c = 0;
    gateCounter_ = 0;
}

bool Schematic::placementValid(Kind kind, int x, int y, bool horizontal) const {
    if (kind == Kind::Ground) return x >= 0 && x <= kCols && y >= 0 && y <= kRows;
    if (horizontal) return x >= 0 && x < kCols && y >= 0 && y <= kRows;
    return x >= 0 && x <= kCols && y >= 0 && y < kRows;
}

bool Schematic::gatePlacementValid(int x, int y) const {
    return x >= 0 && x + 2 <= kCols && y >= 0 && y + 2 <= kRows;
}

bool Schematic::vertexInGateInterior(int x, int y) const {
    for (const SchematicGate& g : gates_)
        if (x > g.x && x < g.x + 2 && y > g.y && y < g.y + 2) return true;
    return false;
}

bool Schematic::gateMidpointOnWire(int cx, int cy) const {
    for (const SchematicWire& w : wires_) {
        if (w.x1 == w.x2) {
            if (cx == w.x1 && cy >= w.y1 && cy <= w.y2) return true;
        } else {
            if (cy == w.y1 && cx >= w.x1 && cx <= w.x2) return true;
        }
    }
    return false;
}

bool Schematic::componentOverlapsGate(Kind kind, int x, int y, bool horizontal) const {
    if (kind == Kind::Ground) return vertexInGateInterior(x, y);
    const int bx = horizontal ? x + 1 : x;
    const int by = horizontal ? y : y + 1;
    for (const SchematicGate& g : gates_) {
        const bool aIn = x >= g.x && x <= g.x + 2 && y >= g.y && y <= g.y + 2;
        const bool bIn = bx >= g.x && bx <= g.x + 2 && by >= g.y && by <= g.y + 2;
        if (aIn && bIn) return true;
    }
    return false;
}

bool Schematic::gateBlockFree(int x, int y, int ignoreGateId) const {
    for (const SchematicGate& g : gates_) {
        if (g.id == ignoreGateId) continue;
        if (x < g.x + 2 && g.x < x + 2 && y < g.y + 2 && g.y < y + 2) return false;
    }
    for (const SchematicComponent& c : components_) {
        if (c.kind == Kind::Ground) {
            if (c.x > x && c.x < x + 2 && c.y > y && c.y < y + 2) return false;
            continue;
        }
        const bool aIn = c.x >= x && c.x <= x + 2 && c.y >= y && c.y <= y + 2;
        const bool bIn = c.pinBx() >= x && c.pinBx() <= x + 2 && c.pinBy() >= y &&
                         c.pinBy() <= y + 2;
        if (aIn && bIn) return false;
    }
    if (gateMidpointOnWire(x + 1, y + 1)) return false;
    return true;
}

bool Schematic::edgeOccupied(Kind kind, int x, int y, bool horizontal, int ignoreId) const {
    if (kind == Kind::Ground) {
        for (const SchematicComponent& c : components_) {
            if (c.id == ignoreId) continue;
            if (c.kind == Kind::Ground && c.x == x && c.y == y) return true;
        }
        return false;
    }
    const int ax = x, ay = y;
    const int bx = horizontal ? x + 1 : x;
    const int by = horizontal ? y : y + 1;
    for (const SchematicComponent& c : components_) {
        if (c.id == ignoreId || c.kind == Kind::Ground) continue;
        const int cax = c.x, cay = c.y;
        const int cbx = c.pinBx(), cby = c.pinBy();
        const bool same = (cax == ax && cay == ay && cbx == bx && cby == by) ||
                          (cax == bx && cay == by && cbx == ax && cby == ay);
        if (same) return true;
    }
    return false;
}

int Schematic::addComponent(Kind kind, int x, int y, bool horizontal, double value) {
    if (!placementValid(kind, x, y, horizontal)) return -1;
    if (kind == Kind::Diode || kind == Kind::Ground) {
        value = 0.0;
    } else if (!valueValid(kind, value)) {
        return -1;
    }
    if (edgeOccupied(kind, x, y, horizontal, -1)) return -1;
    if (componentOverlapsGate(kind, x, y, horizontal)) return -1;

    SchematicComponent c;
    c.id = nextId_++;
    c.kind = kind;
    c.x = x;
    c.y = y;
    c.horizontal = (kind == Kind::Ground) ? true : horizontal;
    c.value = value;
    if (kind != Kind::Ground) {
        static const char* kPrefix[6] = {"R", "C", "L", "V", "I", "D"};
        const int idx = kindIndex(kind);
        c.name = std::string(kPrefix[idx]) + std::to_string(++counters_[idx]);
    }
    components_.push_back(c);
    return c.id;
}

int Schematic::addGate(GateKind kind, int x, int y, GateModel model) {
    if (!gatePlacementValid(x, y)) return -1;
    if (!gateBlockFree(x, y, -1)) return -1;
    SchematicGate g;
    g.id = nextId_++;
    g.kind = kind;
    g.model = model;
    g.x = x;
    g.y = y;
    g.name = "U" + std::to_string(++gateCounter_);
    if (!gateValid(g)) return -1;
    gates_.push_back(g);
    return g.id;
}

bool Schematic::addWire(int x1, int y1, int x2, int y2) {
    if (x1 == x2 && y1 == y2) return false;
    if (x1 != x2 && y1 != y2) return false;
    if (x1 < 0 || x1 > kCols || x2 < 0 || x2 > kCols || y1 < 0 || y1 > kRows || y2 < 0 ||
        y2 > kRows)
        return false;
    const int loX = std::min(x1, x2), hiX = std::max(x1, x2);
    const int loY = std::min(y1, y2), hiY = std::max(y1, y2);
    for (const SchematicGate& g : gates_) {
        const int cx = g.x + 1, cy = g.y + 1;
        if (x1 == x2) {
            if (x1 == cx && cy >= loY && cy <= hiY) return false;
        } else {
            if (y1 == cy && cx >= loX && cx <= hiX) return false;
        }
    }
    SchematicWire w;
    w.x1 = loX;
    w.x2 = hiX;
    w.y1 = loY;
    w.y2 = hiY;
    for (const SchematicWire& e : wires_) {
        if (e.x1 == w.x1 && e.y1 == w.y1 && e.x2 == w.x2 && e.y2 == w.y2) return false;
    }
    wires_.push_back(w);
    return true;
}

int Schematic::findComponent(int id) const {
    for (std::size_t i = 0; i < components_.size(); ++i)
        if (components_[i].id == id) return static_cast<int>(i);
    return -1;
}

const SchematicComponent* Schematic::component(int id) const {
    const int idx = findComponent(id);
    return idx < 0 ? nullptr : &components_[static_cast<std::size_t>(idx)];
}

SchematicComponent* Schematic::component(int id) {
    const int idx = findComponent(id);
    return idx < 0 ? nullptr : &components_[static_cast<std::size_t>(idx)];
}

int Schematic::findGate(int id) const {
    for (std::size_t i = 0; i < gates_.size(); ++i)
        if (gates_[i].id == id) return static_cast<int>(i);
    return -1;
}

const SchematicGate* Schematic::gate(int id) const {
    const int idx = findGate(id);
    return idx < 0 ? nullptr : &gates_[static_cast<std::size_t>(idx)];
}

SchematicGate* Schematic::gate(int id) {
    const int idx = findGate(id);
    return idx < 0 ? nullptr : &gates_[static_cast<std::size_t>(idx)];
}

bool Schematic::removeComponent(int id) {
    const int idx = findComponent(id);
    if (idx < 0) return false;
    components_.erase(components_.begin() + idx);
    return true;
}

bool Schematic::removeGate(int id) {
    const int idx = findGate(id);
    if (idx < 0) return false;
    gates_.erase(gates_.begin() + idx);
    return true;
}

bool Schematic::removeWire(int index) {
    if (index < 0 || index >= static_cast<int>(wires_.size())) return false;
    wires_.erase(wires_.begin() + index);
    return true;
}

bool Schematic::moveComponent(int id, int x, int y) {
    SchematicComponent* c = component(id);
    if (!c) return false;
    if (!placementValid(c->kind, x, y, c->horizontal)) return false;
    if (edgeOccupied(c->kind, x, y, c->horizontal, id)) return false;
    if (componentOverlapsGate(c->kind, x, y, c->horizontal)) return false;
    c->x = x;
    c->y = y;
    return true;
}

bool Schematic::moveGate(int id, int x, int y) {
    SchematicGate* g = gate(id);
    if (!g) return false;
    if (!gatePlacementValid(x, y)) return false;
    if (!gateBlockFree(x, y, id)) return false;
    g->x = x;
    g->y = y;
    return true;
}

bool Schematic::setComponentOrientation(int id, bool horizontal) {
    SchematicComponent* c = component(id);
    if (!c || c->kind == Kind::Ground) return false;
    if (c->horizontal == horizontal) return true;
    if (!placementValid(c->kind, c->x, c->y, horizontal)) return false;
    if (edgeOccupied(c->kind, c->x, c->y, horizontal, id)) return false;
    if (componentOverlapsGate(c->kind, c->x, c->y, horizontal)) return false;
    c->horizontal = horizontal;
    return true;
}

bool Schematic::setComponentValue(int id, double value) {
    SchematicComponent* c = component(id);
    if (!c) return false;
    if (c->kind == Kind::Diode || c->kind == Kind::Ground) return false;
    if (!valueValid(c->kind, value)) return false;
    c->value = value;
    return true;
}

bool Schematic::updateGate(const SchematicGate& updated) {
    SchematicGate* g = gate(updated.id);
    if (!g) return false;
    SchematicGate t = updated;
    t.id = g->id;
    t.name = g->name;
    t.x = g->x;
    t.y = g->y;
    if (!gatePlacementValid(t.x, t.y)) return false;
    if (!gateValid(t)) return false;
    *g = t;
    return true;
}

bool Schematic::setGateKind(int id, GateKind kind) {
    SchematicGate* g = gate(id);
    if (!g) return false;
    SchematicGate t = *g;
    t.kind = kind;
    return updateGate(t);
}

bool Schematic::setGateModel(int id, GateModel model) {
    SchematicGate* g = gate(id);
    if (!g) return false;
    SchematicGate t = *g;
    t.model = model;
    return updateGate(t);
}

#define CAO2_GATE_SETTER(name, field)                              \
    bool Schematic::name(int id, double value) {                   \
        SchematicGate* g = gate(id);                               \
        if (!g) return false;                                      \
        SchematicGate t = *g;                                      \
        t.field = value;                                           \
        return updateGate(t);                                      \
    }
CAO2_GATE_SETTER(setGateVdd, vdd)
CAO2_GATE_SETTER(setGateVth, vth)
CAO2_GATE_SETTER(setGateRon, ron)
CAO2_GATE_SETTER(setGateRoff, roff)
CAO2_GATE_SETTER(setGateVto, vto)
CAO2_GATE_SETTER(setGateKp, kp)
CAO2_GATE_SETTER(setGateRBase, rBase)
CAO2_GATE_SETTER(setGateRPull, rPull)
CAO2_GATE_SETTER(setGateBeta, beta)
#undef CAO2_GATE_SETTER

SchematicNetlist Schematic::toNetlist(double dt, double stop) const {
    SchematicNetlist out;
    if (!std::isfinite(dt) || !std::isfinite(stop) || !(dt > 0.0) || !(stop > 0.0)) {
        out.error = "步长和时长必须为正数";
        return out;
    }
    if (dt > stop * (1.0 + 1e-12)) {
        out.error = "步长不能大于时长";
        return out;
    }

    bool hasGround = false;
    int elementCount = 0;
    for (const SchematicComponent& c : components_) {
        if (!placementValid(c.kind, c.x, c.y, c.horizontal)) {
            out.error = "元件位置越界";
            return out;
        }
        if (c.kind == Kind::Ground) {
            hasGround = true;
            continue;
        }
        if (!valueValid(c.kind, c.value) && c.kind != Kind::Diode) {
            out.error = c.name + " 的值无效";
            return out;
        }
        if (componentOverlapsGate(c.kind, c.x, c.y, c.horizontal)) {
            out.error = c.name + " 与门芯片重叠";
            return out;
        }
        ++elementCount;
    }
    for (const SchematicGate& g : gates_) {
        if (!gatePlacementValid(g.x, g.y)) {
            out.error = g.name + " 位置越界";
            return out;
        }
        if (!gateValid(g)) {
            out.error = g.name + " 的模型参数无效";
            return out;
        }
    }
    if (!hasGround) {
        out.error = "缺少接地（GND）";
        return out;
    }
    if (elementCount == 0 && gates_.empty()) {
        out.error = "电路为空（至少需要一个元件）";
        return out;
    }

    // --- connectivity: vertices joined by wires (components do not merge nets) ---
    std::map<long long, int> vertexIndex;
    Dsu dsu;
    auto vertex = [&](int x, int y) -> int {
        const long long key = vertexKey(x, y);
        auto it = vertexIndex.find(key);
        if (it != vertexIndex.end()) return it->second;
        const int idx = dsu.add();
        vertexIndex.emplace(key, idx);
        return idx;
    };

    for (const SchematicWire& w : wires_) {
        if (w.x1 == w.x2) {
            int prev = vertex(w.x1, w.y1);
            for (int y = w.y1 + 1; y <= w.y2; ++y) {
                const int cur = vertex(w.x1, y);
                dsu.unite(prev, cur);
                prev = cur;
            }
        } else {
            int prev = vertex(w.x1, w.y1);
            for (int x = w.x1 + 1; x <= w.x2; ++x) {
                const int cur = vertex(x, w.y1);
                dsu.unite(prev, cur);
                prev = cur;
            }
        }
    }
    std::vector<int> groundRoots;
    for (const SchematicComponent& c : components_) {
        if (c.kind == Kind::Ground) {
            groundRoots.push_back(dsu.find(vertex(c.x, c.y)));
        } else {
            vertex(c.x, c.y);
            vertex(c.pinBx(), c.pinBy());
        }
    }
    for (const SchematicGate& g : gates_) {
        for (int p = 0; p < g.pinCount(); ++p) vertex(g.pinX(p), g.pinY(p));
    }

    // --- assign node numbers in deterministic vertex order ---
    std::map<int, int> rootNode;
    for (int r : groundRoots) rootNode[dsu.find(r)] = 0;
    int nextNode = 0;
    std::map<long long, int> vertexNode;
    for (const auto& entry : vertexIndex) {
        const int root = dsu.find(entry.second);
        auto it = rootNode.find(root);
        if (it == rootNode.end()) {
            const int node = ++nextNode;
            rootNode.emplace(root, node);
            vertexNode.emplace(entry.first, node);
        } else {
            vertexNode.emplace(entry.first, it->second);
        }
    }
    out.nodeCount = nextNode;
    out.nodeNames.push_back("0");
    for (int n = 1; n <= nextNode; ++n) out.nodeNames.push_back("n" + std::to_string(n));

    // --- per-component nodes and netlist element ordinals ---
    const int nComp = static_cast<int>(components_.size());
    out.componentNodeA.assign(static_cast<std::size_t>(nComp), 0);
    out.componentNodeB.assign(static_cast<std::size_t>(nComp), 0);
    out.componentElement.assign(static_cast<std::size_t>(nComp), -1);
    int ordinal = 0;
    for (int i = 0; i < nComp; ++i) {
        const SchematicComponent& c = components_[static_cast<std::size_t>(i)];
        const int nodeA = vertexNode[vertexKey(c.x, c.y)];
        if (c.kind == Kind::Ground) {
            out.componentNodeA[static_cast<std::size_t>(i)] = nodeA;
            out.componentNodeB[static_cast<std::size_t>(i)] = nodeA;
            continue;
        }
        const int nodeB = vertexNode[vertexKey(c.pinBx(), c.pinBy())];
        out.componentNodeA[static_cast<std::size_t>(i)] = nodeA;
        out.componentNodeB[static_cast<std::size_t>(i)] = nodeB;
        const int ord = ordinal++;
        out.componentElement[static_cast<std::size_t>(i)] = ord;
        out.pins.push_back(SchematicPinRef{ord, 0, c.x, c.y, nodeA});
        out.pins.push_back(SchematicPinRef{ord, 1, c.pinBx(), c.pinBy(), nodeB});
    }
    out.wireNode.assign(wires_.size(), 0);
    for (std::size_t i = 0; i < wires_.size(); ++i) {
        out.wireNode[i] = vertexNode[vertexKey(wires_[i].x1, wires_[i].y1)];
    }
    out.gateNet.resize(gates_.size());
    for (std::size_t gi = 0; gi < gates_.size(); ++gi) {
        const SchematicGate& g = gates_[gi];
        std::vector<int> nodes;
        for (int p = 0; p < g.pinCount(); ++p)
            nodes.push_back(vertexNode[vertexKey(g.pinX(p), g.pinY(p))]);
        out.gateNet[gi].pinNodes = std::move(nodes);
    }

    // --- SPICE deck ---
    std::ostringstream os;
    os << std::setprecision(12);
    os << "* schematic\n";
    for (int i = 0; i < nComp; ++i) {
        const SchematicComponent& c = components_[static_cast<std::size_t>(i)];
        if (c.kind == Kind::Ground) continue;
        const int a = out.componentNodeA[static_cast<std::size_t>(i)];
        const int b = out.componentNodeB[static_cast<std::size_t>(i)];
        os << c.name << " " << out.nodeNames[static_cast<std::size_t>(a)] << " "
           << out.nodeNames[static_cast<std::size_t>(b)];
        if (c.kind != Kind::Diode) os << " " << c.value;
        os << "\n";
    }
    for (std::size_t gi = 0; gi < gates_.size(); ++gi) {
        const SchematicGate& g = gates_[gi];
        std::vector<std::string> pinNames;
        for (int p = 0; p < g.pinCount(); ++p)
            pinNames.push_back(out.nodeNames[static_cast<std::size_t>(out.gateNet[gi].pinNodes[static_cast<std::size_t>(p)])]);
        const int begin = ordinal;
        GateEmitter em(g, std::move(pinNames), ordinal, os);
        em.emit();
        out.gateNet[gi].elementBegin = begin;
        out.gateNet[gi].elementCount = static_cast<int>(em.elems.size());
        for (int p = 0; p < g.pinCount(); ++p) {
            for (const GateEmitter::Elem& e : em.elems) {
                for (int t = 0; t < e.n; ++t) {
                    if (e.t[t].pin != p) continue;
                    out.pins.push_back(SchematicPinRef{e.ordinal, t, g.pinX(p), g.pinY(p),
                                                       out.gateNet[gi].pinNodes[static_cast<std::size_t>(p)]});
                }
            }
        }
    }
    out.elementCount = ordinal;
    os << ".tran " << dt << " " << stop << "\n.end\n";

    out.text = os.str();
    out.ok = true;
    return out;
}

std::vector<SchematicWireCurrent> schematicWireCurrents(
    const Schematic& s, const SchematicNetlist& nl,
    const std::vector<std::array<double, 3>>& elementTerminalCurrents) {
    std::vector<SchematicWireCurrent> out;
    if (!nl.ok) return out;

    struct Edge {
        int u = 0, v = 0;  ///< vertex ids (u is the lower vertex in +x/+y order)
        int x1 = 0, y1 = 0, x2 = 0, y2 = 0;
        double current = 0.0;
        bool valid = true;
    };
    std::map<long long, int> vids;
    std::vector<long long> vkeys;
    auto vertex = [&](int x, int y) -> int {
        const long long key = vertexKey(x, y);
        auto it = vids.find(key);
        if (it != vids.end()) return it->second;
        const int idx = static_cast<int>(vkeys.size());
        vids.emplace(key, idx);
        vkeys.push_back(key);
        return idx;
    };

    std::vector<Edge> edges;
    std::map<long long, int> edgeIndex;  // key = u * 65536 + v (distinct unit segments)
    for (const SchematicWire& w : s.wires()) {
        if (w.x1 == w.x2) {
            for (int y = w.y1; y < w.y2; ++y) {
                const int u = vertex(w.x1, y), v = vertex(w.x1, y + 1);
                const long long key = (static_cast<long long>(u) << 32) | static_cast<unsigned>(v);
                if (edgeIndex.count(key)) continue;
                edgeIndex[key] = static_cast<int>(edges.size());
                Edge e;
                e.u = u;
                e.v = v;
                e.x1 = w.x1;
                e.y1 = y;
                e.x2 = w.x1;
                e.y2 = y + 1;
                edges.push_back(e);
            }
        } else {
            for (int x = w.x1; x < w.x2; ++x) {
                const int u = vertex(x, w.y1), v = vertex(x + 1, w.y1);
                const long long key = (static_cast<long long>(u) << 32) | static_cast<unsigned>(v);
                if (edgeIndex.count(key)) continue;
                edgeIndex[key] = static_cast<int>(edges.size());
                Edge e;
                e.u = u;
                e.v = v;
                e.x1 = x;
                e.y1 = w.y1;
                e.x2 = x + 1;
                e.y2 = w.y1;
                edges.push_back(e);
            }
        }
    }
    if (edges.empty()) return out;

    // KCL injections at vertices that sit on wires: sum of terminal currents
    // of every element terminal attached to that schematic pin vertex.
    const std::size_t nV = vkeys.size();
    std::vector<double> injection(nV, 0.0);
    for (const SchematicPinRef& p : nl.pins) {
        if (p.element < 0 || p.element >= static_cast<int>(elementTerminalCurrents.size())) continue;
        if (p.terminal < 0 || p.terminal > 2) continue;
        auto it = vids.find(vertexKey(p.x, p.y));
        if (it == vids.end()) continue;
        const double cur = elementTerminalCurrents[static_cast<std::size_t>(p.element)]
                                                   [static_cast<std::size_t>(p.terminal)];
        if (!std::isfinite(cur)) continue;
        injection[static_cast<std::size_t>(it->second)] += cur;
    }

    // adjacency: vertex -> list of (neighbor, edge index)
    std::vector<std::vector<std::pair<int, int>>> adj(nV);
    for (std::size_t ei = 0; ei < edges.size(); ++ei) {
        adj[static_cast<std::size_t>(edges[ei].u)].push_back(
            {edges[ei].v, static_cast<int>(ei)});
        adj[static_cast<std::size_t>(edges[ei].v)].push_back(
            {edges[ei].u, static_cast<int>(ei)});
    }

    std::vector<char> visited(nV, 0);
    std::vector<int> parentEdge(nV, -1);
    std::vector<int> parentVertex(nV, -1);
    std::vector<int> order;
    std::vector<double> subtree(nV, 0.0);
    for (std::size_t start = 0; start < nV; ++start) {
        if (visited[start]) continue;
        // BFS spanning tree of one connected wire component
        order.clear();
        visited[start] = 1;
        parentVertex[start] = -1;
        parentEdge[start] = -1;
        order.push_back(static_cast<int>(start));
        for (std::size_t qi = 0; qi < order.size(); ++qi) {
            const int u = order[qi];
            for (const auto& nb : adj[static_cast<std::size_t>(u)]) {
                if (visited[static_cast<std::size_t>(nb.first)]) continue;
                visited[static_cast<std::size_t>(nb.first)] = 1;
                parentVertex[static_cast<std::size_t>(nb.first)] = u;
                parentEdge[static_cast<std::size_t>(nb.first)] = nb.second;
                order.push_back(nb.first);
            }
        }
        // bottom-up subtree sums
        for (int u : order) subtree[static_cast<std::size_t>(u)] = injection[static_cast<std::size_t>(u)];
        for (std::size_t k = order.size(); k-- > 1;) {
            const int u = order[k];
            const int pe = parentEdge[static_cast<std::size_t>(u)];
            const int p = parentVertex[static_cast<std::size_t>(u)];
            if (pe < 0 || p < 0) continue;
            const double s = subtree[static_cast<std::size_t>(u)];
            // flow from p to u; storage orientation is edge.u -> edge.v
            Edge& e = edges[static_cast<std::size_t>(pe)];
            e.current = (e.u == p) ? s : -s;
            subtree[static_cast<std::size_t>(p)] += s;
        }
        double maxJ = 0.0;
        for (int u : order)
            maxJ = std::max(maxJ, std::fabs(injection[static_cast<std::size_t>(u)]));
        const double residual = std::fabs(subtree[static_cast<std::size_t>(order[0])]);
        const bool balanced = residual <= 1e-9 + 1e-3 * maxJ;
        for (int u : order) {
            if (u == order[0]) continue;
            const int pe = parentEdge[static_cast<std::size_t>(u)];
            if (pe >= 0) edges[static_cast<std::size_t>(pe)].valid = balanced;
        }
    }

    for (const Edge& e : edges) {
        if (!e.valid) continue;
        SchematicWireCurrent w;
        w.x1 = e.x1;
        w.y1 = e.y1;
        w.x2 = e.x2;
        w.y2 = e.y2;
        w.current = e.current;
        out.push_back(w);
    }
    return out;
}

std::vector<SchematicWireCurrent> schematicWireCurrents(
    const Schematic& s, const SchematicNetlist& nl,
    const std::vector<double>& elementCurrents) {
    std::vector<std::array<double, 3>> termCur(static_cast<std::size_t>(nl.elementCount),
                                               {0.0, 0.0, 0.0});
    const std::size_t n = std::min(elementCurrents.size(), termCur.size());
    for (std::size_t i = 0; i < n; ++i) {
        const double cur = elementCurrents[i];
        termCur[i][0] = cur;
        termCur[i][1] = -cur;
    }
    return schematicWireCurrents(s, nl, termCur);
}

Schematic demoRcSchematic() {
    Schematic s;
    // top rail row 3, bottom rail row 6; V1 / C1 sit on the side branches
    s.addComponent(Kind::VoltageSource, 6, 4, false, 5.0);  // V1: +5 V on top, ground below
    s.addComponent(Kind::Resistor, 10, 3, true, 1000.0);    // R1: 1 kΩ in the top rail
    s.addComponent(Kind::Capacitor, 15, 4, false, 1e-6);    // C1: 1 µF on the right branch
    s.addComponent(Kind::Ground, 10, 6, true, 0.0);
    s.addWire(6, 3, 10, 3);    // top rail, left of R1   (node n1)
    s.addWire(11, 3, 15, 3);   // top rail, right of R1  (node n2)
    s.addWire(6, 6, 15, 6);    // bottom rail            (ground)
    s.addWire(6, 3, 6, 4);     // V1 top stub
    s.addWire(6, 5, 6, 6);     // V1 bottom stub
    s.addWire(15, 3, 15, 4);   // C1 top stub
    s.addWire(15, 5, 15, 6);   // C1 bottom stub
    return s;
}

int demoMixCount() { return 2; }

// Shared layout for the two mixed-signal demos:
//   V1 (0 V input A) --+--> U1 NAND(A,B), B = V2 5 V --> RC load (R1,C1)
//                      |                          `--> U2 NOT (selected model) --> R2
// Tuning V1 from 0 V to 5 V toggles both gate outputs.
Schematic demoMixSchematic(int index) {
    Schematic s;
    const bool bjt = (index == 1);
    // V1: input A source (0 V = logic low; tune to 5 V in the live page)
    s.addComponent(Kind::VoltageSource, 2, 2, false, 0.0);   // pins (2,2)->(2,3)
    s.addComponent(Kind::Ground, 2, 3, true, 0.0);
    // V2: input B tied high (5 V)
    s.addComponent(Kind::VoltageSource, 4, 4, false, 5.0);   // pins (4,4)->(4,5)
    s.addComponent(Kind::Ground, 4, 5, true, 0.0);
    // U1: NAND chip, block x=7..9 y=2..4, A=(7,2) B=(7,4) Y=(9,3)
    const int u1 = s.addGate(GateKind::Nand, 7, 2, bjt ? GateModel::Bjt : GateModel::Cmos);
    // U2: ideal inverter, block x=12..14 y=2..4, A=(12,3) Y=(14,3)
    const int u2 = s.addGate(GateKind::Not, 12, 2, GateModel::Ideal);
    // loads: R1 (+ C1 for CMOS) from U1 output to ground, R2 from U2 output
    s.addComponent(Kind::Resistor, 10, 5, false, bjt ? 10e3 : 1e3);   // R1
    s.addComponent(Kind::Capacitor, 11, 5, false, bjt ? 47e-9 : 1e-6);  // C1
    s.addComponent(Kind::Resistor, 16, 3, false, 1e3);                // R2
    s.addComponent(Kind::Ground, 10, 8, true, 0.0);
    s.addComponent(Kind::Ground, 16, 6, true, 0.0);
    // wires
    s.addWire(2, 2, 7, 2);    // V1 -> U1.A
    s.addWire(4, 4, 7, 4);    // V2 -> U1.B
    s.addWire(9, 3, 12, 3);   // U1.Y -> U2.A (tap at (10,3),(11,3) for loads)
    s.addWire(10, 3, 10, 5);  // tap -> R1 top
    s.addWire(10, 6, 10, 8);  // R1 bottom -> ground
    s.addWire(11, 3, 11, 5);  // tap -> C1 top
    s.addWire(11, 6, 11, 8);  // C1 bottom -> ground rail
    s.addWire(10, 8, 11, 8);  // ground tie
    s.addWire(14, 3, 16, 3);  // U2.Y -> R2 top
    s.addWire(16, 4, 16, 6);  // R2 bottom -> ground
    (void)u1;
    (void)u2;
    return s;
}

// D flip-flop mixed demo:
//   V1 (D input)  --+--> U1 D-FF, CLK = V2 --> R1 on Q, R2 on Qbar
//                   |                       `--> R3 + C1 RC low-pass on Q
// Tune V1 to 5 V, then pulse V2 0 -> 5 V to clock Q high.
Schematic demoSeqSchematic() {
    Schematic s;
    // V1: D input (0 V = logic low; tune to 5 V in the live page)
    s.addComponent(Kind::VoltageSource, 2, 2, false, 0.0);   // pins (2,2)->(2,3)
    s.addComponent(Kind::Ground, 2, 3, true, 0.0);
    // V2: clock input (pulse it 0 -> 5 V to latch D into Q)
    s.addComponent(Kind::VoltageSource, 4, 3, false, 0.0);   // pins (4,3)->(4,4)
    s.addComponent(Kind::Ground, 4, 4, true, 0.0);
    // U1: D flip-flop chip, block x=7..9 y=2..4, D=(7,2) CLK=(7,3) Q=(9,2) Qbar=(9,4)
    const int u1 = s.addGate(GateKind::DFlop, 7, 2, GateModel::Ideal);
    // loads: R1 on Q, R2 on Qbar, and an analog RC low-pass tapped from Q
    s.addComponent(Kind::Resistor, 10, 2, false, 1e3);   // R1: Q -> gnd
    s.addComponent(Kind::Resistor, 11, 4, false, 1e3);   // R2: Qbar -> gnd
    s.addComponent(Kind::Resistor, 12, 2, true, 1e3);    // R3: Q -> RC
    s.addComponent(Kind::Capacitor, 13, 2, false, 1e-6);  // C1: RC -> gnd
    s.addComponent(Kind::Ground, 10, 3, true, 0.0);
    s.addComponent(Kind::Ground, 11, 5, true, 0.0);
    s.addComponent(Kind::Ground, 13, 3, true, 0.0);
    // wires
    s.addWire(2, 2, 7, 2);    // V1 -> U1.D
    s.addWire(4, 3, 7, 3);    // V2 -> U1.CLK
    s.addWire(9, 2, 12, 2);   // U1.Q -> R1 / R3 (tap at (10,2))
    s.addWire(9, 4, 11, 4);   // U1.Qbar -> R2
    (void)u1;
    return s;
}

} // namespace gui
} // namespace cao2
