/** @file tests/test_gui_schematic.cpp
 *  @brief Tests for the editable schematic model and netlist generation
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
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "backend.hpp"
#include "cao2/circuit/spice.hpp"
#include "schematic.hpp"

using namespace cao2::gui;
using Kind = SchematicComponent::Kind;

static int g_fail = 0;

#define CHECK(cond)                                                      \
    do {                                                                 \
        if (!(cond)) {                                                   \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n"; \
            ++g_fail;                                                    \
        }                                                                \
    } while (0)

static bool has(const std::string& text, const std::string& needle) {
    return text.find(needle) != std::string::npos;
}


using cao2::gui::GateKind;
using cao2::gui::GateModel;

// Simulate one gate chip with DC inputs a/b and a 10 kΩ load to ground;
// returns the output pin voltage (NaN on failure).
static double simulateGate(GateKind kind, GateModel model, bool a, bool b,
                           double load = 10e3) {
    Schematic s;
    const int inCount = (kind == GateKind::Not) ? 1 : 2;
    if (inCount == 1) {
        s.addComponent(Kind::VoltageSource, 2, 3, false, a ? 5.0 : 0.0);
        s.addComponent(Kind::Ground, 2, 4, true, 0.0);
    } else {
        s.addComponent(Kind::VoltageSource, 2, 2, false, a ? 5.0 : 0.0);
        s.addComponent(Kind::Ground, 2, 3, true, 0.0);
        s.addComponent(Kind::VoltageSource, 4, 4, false, b ? 5.0 : 0.0);
        s.addComponent(Kind::Ground, 4, 5, true, 0.0);
    }
    if (s.addGate(kind, 7, 2, model) < 0) return std::nan("");
    s.addComponent(Kind::Resistor, 10, 3, false, load);
    s.addComponent(Kind::Ground, 10, 4, true, 0.0);
    if (inCount == 1) {
        s.addWire(2, 3, 7, 3);
    } else {
        s.addWire(2, 2, 7, 2);
        s.addWire(4, 4, 7, 4);
    }
    s.addWire(9, 3, 10, 3);
    const SchematicNetlist nl = s.toNetlist(1e-6, 1e-3);
    if (!nl.ok || nl.gateNet.size() != 1) return std::nan("");
    CircuitLive live;
    if (!live.load(nl.text)) return std::nan("");
    if (live.advance(3) != 3) return std::nan("");
    double v = std::nan("");
    live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[0].pinNodes.back())], v);
    return v;
}

static bool expectedGate(GateKind kind, bool a, bool b) {
    switch (kind) {
    case GateKind::Not: return !a;
    case GateKind::And: return a && b;
    case GateKind::Or: return a || b;
    case GateKind::Nand: return !(a && b);
    case GateKind::Nor: return !(a || b);
    case GateKind::Xor: return a != b;
    case GateKind::Xnor: return a == b;
    default: break;  // sequential ICs are not combinational
    }
    return false;
}

int main() {
    // SPICE value parsing shared with the schematic value entries
    {
        double v = 0.0;
        CHECK(cao2::circuit::spice::parseSpiceNumber("1k", v) && v == 1000.0);
        CHECK(cao2::circuit::spice::parseSpiceNumber("4.7u", v) && std::fabs(v - 4.7e-6) < 1e-15);
        CHECK(cao2::circuit::spice::parseSpiceNumber("2.2meg", v) &&
              std::fabs(v - 2.2e6) < 1e-6);
        CHECK(cao2::circuit::spice::parseSpiceNumber("5", v) && v == 5.0);
        CHECK(cao2::circuit::spice::parseSpiceNumber(" 10m ", v) && std::fabs(v - 0.01) < 1e-15);
        CHECK(!cao2::circuit::spice::parseSpiceNumber("abc", v));
        CHECK(!cao2::circuit::spice::parseSpiceNumber("", v));
        CHECK(!cao2::circuit::spice::parseSpiceNumber("1e999", v));
        CHECK(!cao2::circuit::spice::parseSpiceNumber("nan", v));
        CHECK(v == 0.01 || v == 5.0);  // failed parses leave `out` untouched
    }

    // placement, naming and bounds
    {
        Schematic s;
        const int r1 = s.addComponent(Kind::Resistor, 2, 2, true, 1000.0);
        CHECK(r1 == 1);
        CHECK(s.components().size() == 1);
        CHECK(s.components()[0].name == "R1");
        CHECK(s.components()[0].pinBx() == 3 && s.components()[0].pinBy() == 2);
        // same edge rejected (both orientations / reversed start)
        CHECK(s.addComponent(Kind::Resistor, 2, 2, true, 100.0) == -1);
        CHECK(s.addComponent(Kind::Capacitor, 2, 2, true, 1e-6) == -1);
        // a different kind on the same edge is also an overlapping symbol
        CHECK(s.addComponent(Kind::VoltageSource, 2, 2, true, 5.0) == -1);
        // invalid values
        CHECK(s.addComponent(Kind::Resistor, 5, 5, true, 0.0) == -1);
        CHECK(s.addComponent(Kind::Capacitor, 5, 5, true, -1.0) == -1);
        CHECK(s.addComponent(Kind::Inductor, 5, 5, true, std::nan("")) == -1);
        CHECK(s.addComponent(Kind::VoltageSource, 5, 5, true, std::nan("")) == -1);
        // out of bounds edges
        CHECK(s.addComponent(Kind::Resistor, Schematic::kCols, 1, true, 10.0) == -1);
        CHECK(s.addComponent(Kind::Resistor, 1, Schematic::kRows, false, 10.0) == -1);
        CHECK(s.addComponent(Kind::Resistor, -1, 1, true, 10.0) == -1);
        // vertical component spans (x, y) -> (x, y+1)
        const int c1 = s.addComponent(Kind::Capacitor, 5, 5, false, 1e-6);
        CHECK(c1 > 0);
        const SchematicComponent* cap = s.component(c1);
        CHECK(cap && cap->name == "C1" && cap->pinBx() == 5 && cap->pinBy() == 6);
        // source naming, diode and ground
        const int v1 = s.addComponent(Kind::VoltageSource, 8, 2, false, 5.0);
        const int i1 = s.addComponent(Kind::CurrentSource, 10, 2, false, 1e-3);
        const int d1 = s.addComponent(Kind::Diode, 12, 2, true, 0.0);
        const int g1 = s.addComponent(Kind::Ground, 2, 4, false, 0.0);
        CHECK(s.component(v1)->name == "V1");
        CHECK(s.component(i1)->name == "I1");
        CHECK(s.component(d1)->name == "D1" && s.component(d1)->value == 0.0);
        CHECK(s.component(g1)->name.empty());
        CHECK(s.component(g1)->kind == Kind::Ground);
        // duplicate ground at the same vertex rejected, another vertex allowed
        CHECK(s.addComponent(Kind::Ground, 2, 4, true, 0.0) == -1);
        CHECK(s.addComponent(Kind::Ground, 3, 4, true, 0.0) > 0);
        // a component may share a pin vertex with a ground (that pin is on node 0)
        CHECK(s.findComponent(999) == -1);
        CHECK(s.removeComponent(c1));
        CHECK(!s.removeComponent(c1));
        CHECK(s.removeComponent(v1));
        CHECK(s.removeComponent(i1));
        CHECK(s.removeComponent(d1));
        // names keep counting up after deletion (V2, not V1)
        const int v2 = s.addComponent(Kind::VoltageSource, 9, 2, false, 5.0);
        CHECK(s.component(v2)->name == "V2");
        s.clear();
        CHECK(s.components().empty() && s.wires().empty());
        CHECK(s.components().empty());
        CHECK(s.addComponent(Kind::Resistor, 2, 2, true, 1000.0) == 1);
        CHECK(s.components()[0].name == "R1");
    }

    // wires and editing operations
    {
        Schematic s;
        CHECK(!s.addWire(1, 1, 1, 1));        // zero length
        CHECK(!s.addWire(1, 1, 3, 2));        // diagonal
        CHECK(!s.addWire(-1, 0, 2, 0));       // out of bounds
        CHECK(s.addWire(5, 3, 1, 3));         // normalised to (1,3)-(5,3)
        CHECK(s.wires().size() == 1);
        CHECK(s.wires()[0].x1 == 1 && s.wires()[0].x2 == 5 && s.wires()[0].y1 == 3 &&
              s.wires()[0].y2 == 3);
        CHECK(!s.addWire(1, 3, 5, 3));        // duplicate
        CHECK(!s.addWire(5, 3, 1, 3));        // duplicate reversed
        CHECK(s.addWire(2, 1, 2, 4));         // crossing at (2,3) is allowed
        CHECK(s.wires().size() == 2);
        CHECK(s.removeWire(0));
        CHECK(s.wires().size() == 1 && s.wires()[0].y1 == 1);
        CHECK(!s.removeWire(5));
        CHECK(s.removeWire(0) && s.wires().empty());

        const int r = s.addComponent(Kind::Resistor, 2, 2, true, 1000.0);
        const int c = s.addComponent(Kind::Capacitor, 4, 2, true, 1e-6);
        CHECK(s.moveComponent(r, 2, 3));
        CHECK(s.component(r)->y == 3);
        CHECK(!s.moveComponent(r, 4, 2));      // collides with capacitor edge
        CHECK(!s.moveComponent(r, -1, 3));     // out of bounds
        CHECK(s.moveComponent(r, 2, 2));       // back
        CHECK(s.setComponentOrientation(r, false));
        CHECK(!s.component(r)->horizontal);
        CHECK(s.component(r)->pinBx() == 2 && s.component(r)->pinBy() == 3);
        CHECK(s.setComponentOrientation(r, false));  // no-op is accepted
        CHECK(s.setComponentOrientation(c, false));
        CHECK(s.component(c)->horizontal == false);
        // rotate back to horizontal
        const int c2 = s.addComponent(Kind::Capacitor, 4, 3, true, 1e-6);
        CHECK(c2 > 0);
        CHECK(s.setComponentOrientation(c, true));
        CHECK(s.component(c)->horizontal == true);
        // orientation near the bottom border cannot go vertical
        const int r2 = s.addComponent(Kind::Resistor, 8, Schematic::kRows, true, 100.0);
        CHECK(r2 > 0);
        CHECK(!s.setComponentOrientation(r2, false));
        // value editing
        CHECK(s.setComponentValue(r, 2200.0));
        CHECK(s.component(r)->value == 2200.0);
        CHECK(!s.setComponentValue(r, 0.0));
        CHECK(!s.setComponentValue(r, -5.0));
        CHECK(!s.setComponentValue(9999, 1.0));
        const int d = s.addComponent(Kind::Diode, 10, 2, true, 0.0);
        CHECK(!s.setComponentValue(d, 1.0));   // diode model is fixed
        const int g = s.addComponent(Kind::Ground, 1, 5, true, 0.0);
        CHECK(!s.setComponentValue(g, 1.0));
        CHECK(!s.setComponentOrientation(g, false));
        // ground can move like other symbols
        CHECK(s.moveComponent(g, 2, 5));
        CHECK(s.component(g)->x == 2 && s.component(g)->y == 5);
    }

    // netlist errors
    {
        Schematic empty;
        SchematicNetlist nl = empty.toNetlist(1e-4, 1e-2);
        CHECK(!nl.ok);
        CHECK(has(nl.error, "接地"));

        Schematic s;
        s.addComponent(Kind::Resistor, 2, 2, true, 1000.0);
        nl = s.toNetlist(1e-4, 1e-2);
        CHECK(!nl.ok && has(nl.error, "接地"));
        s.addComponent(Kind::Ground, 2, 3, true, 0.0);
        nl = s.toNetlist(0.0, 1e-2);
        CHECK(!nl.ok && has(nl.error, "正数"));
        nl = s.toNetlist(1e-4, -1.0);
        CHECK(!nl.ok && has(nl.error, "正数"));
        nl = s.toNetlist(2e-2, 1e-2);
        CHECK(!nl.ok && has(nl.error, "步长"));
        nl = s.toNetlist(1e-4, 1e-2);
        CHECK(nl.ok);
        CHECK(has(nl.text, ".tran"));
        CHECK(has(nl.text, ".end"));

        Schematic onlyGround;
        onlyGround.addComponent(Kind::Ground, 2, 2, true, 0.0);
        nl = onlyGround.toNetlist(1e-4, 1e-2);
        CHECK(!nl.ok);
        CHECK(has(nl.error, "为空"));
    }

    // demo RC low-pass: netlist mapping, deck text and live simulation
    {
        Schematic s = demoRcSchematic();
        CHECK(s.components().size() == 4);
        CHECK(s.wires().size() == 7);
        const SchematicNetlist nl = s.toNetlist(1e-4, 1e-2);
        CHECK(nl.ok);
        CHECK(nl.nodeCount == 2);
        CHECK(nl.nodeNames.size() == 3);
        CHECK(nl.nodeNames[0] == "0" && nl.nodeNames[1] == "n1" && nl.nodeNames[2] == "n2");
        // components: V1, R1, C1, GND
        CHECK(nl.componentNodeA[0] == 1 && nl.componentNodeB[0] == 0);
        CHECK(nl.componentNodeA[1] == 1 && nl.componentNodeB[1] == 2);
        CHECK(nl.componentNodeA[2] == 2 && nl.componentNodeB[2] == 0);
        CHECK(nl.componentElement[0] == 0 && nl.componentElement[1] == 1 &&
              nl.componentElement[2] == 2 && nl.componentElement[3] == -1);
        CHECK(nl.componentNodeA[3] == 0 && nl.componentNodeB[3] == 0);
        CHECK(nl.wireNode == (std::vector<int>{1, 2, 0, 1, 0, 2, 0}));
        CHECK(has(nl.text, "* schematic"));
        CHECK(has(nl.text, "V1 n1 0 5\n"));
        CHECK(has(nl.text, "R1 n1 n2 1000\n"));
        CHECK(has(nl.text, "C1 n2 0 1e-06\n"));
        CHECK(has(nl.text, ".tran 0.0001 0.01\n"));
        CHECK(has(nl.text, ".end"));

        CircuitLive live;
        CHECK(live.load(nl.text));
        CHECK(live.channelName(0) == "V(n1)");
        CHECK(live.channelName(1) == "V(n2)");
        CHECK(live.channelName(2) == "I(v1)");
        CHECK(live.channelName(3) == "I(r1)");
        CHECK(live.channelName(4) == "I(c1)");
        CHECK(live.advance(100) == 100);
        CHECK(live.finished());
        const double vTop = live.channelTrace(0).back();
        const double vMid = live.channelTrace(1).back();
        CHECK(std::fabs(vTop - 5.0) < 1e-6);
        CHECK(std::fabs(vMid - 5.0) < 0.05);
        const double iR = live.channelTrace(3).back();
        CHECK(std::fabs(iR) < 5e-4);

        // elementState readout (element index = netlist ordinal)
        double v = 0.0, i = 0.0, p = 0.0;
        CHECK(live.elementState(1, v, i, p));
        CHECK(std::fabs(v - (vTop - vMid)) < 1e-9);
        CHECK(std::fabs(i - iR) < 1e-12);
        CHECK(std::fabs(p - v * i) < 1e-9);
        CHECK(!live.elementState(3, v, i, p));
        CHECK(!live.elementState(-1, v, i, p));

        // wire current estimation (KCL spanning tree on the wire graph) at t = 1 ms
        {
            CircuitLive wl;
            CHECK(wl.load(nl.text));
            CHECK(wl.advance(10) == 10);
            std::vector<double> ecur(3, 0.0);
            for (int e = 0; e < 3; ++e) {
                double vv = 0.0, ii = 0.0, pp = 0.0;
                CHECK(wl.elementState(e, vv, ii, pp));
                ecur[static_cast<std::size_t>(e)] = ii;
            }
            const std::vector<SchematicWireCurrent> flows = schematicWireCurrents(s, nl, ecur);
            CHECK(!flows.empty());
            auto flowAt = [&](int x1, int y1, int x2, int y2) -> double {
                for (const auto& f : flows)
                    if (f.x1 == x1 && f.y1 == y1 && f.x2 == x2 && f.y2 == y2) return f.current;
                return 0.0;
            };
            const double iR = ecur[1];
            const double iC = ecur[2];
            CHECK(iR > 1e-4);
            CHECK(std::fabs(iR - iC) < 1e-6);       // series loop
            CHECK(std::fabs(ecur[0] + iR) < 1e-6);  // source current enters pin A
            // top-left rail carries iR from the source to R1 (left to right)
            for (int x = 6; x < 10; ++x)
                CHECK(std::fabs(flowAt(x, 3, x + 1, 3) - iR) < 1e-6);
            // V1 top stub is stored +y but current flows up into the rail
            CHECK(std::fabs(flowAt(6, 3, 6, 4) + iR) < 1e-6);
            // top-right rail carries iC from R1 to C1
            for (int x = 11; x < 15; ++x)
                CHECK(std::fabs(flowAt(x, 3, x + 1, 3) - iC) < 1e-6);
            // C1 top stub carries iC down into the capacitor
            CHECK(std::fabs(flowAt(15, 3, 15, 4) - iC) < 1e-6);
            // C1 bottom stub carries iC down out of the capacitor into the rail
            CHECK(std::fabs(flowAt(15, 5, 15, 6) - iC) < 1e-6);
            // bottom rail returns the current right to left
            for (int x = 6; x < 15; ++x)
                CHECK(std::fabs(flowAt(x, 6, x + 1, 6) + iR) < 1e-6);
            // V1 bottom stub: current flows up into the source (negative +y)
            CHECK(std::fabs(flowAt(6, 5, 6, 6) + iR) < 1e-6);
            // empty current vector -> zero flows (still listed), bad netlist -> empty
            const std::vector<SchematicWireCurrent> zero =
                schematicWireCurrents(s, nl, std::vector<double>(3, 0.0));
            CHECK(zero.size() == flows.size());
            for (const auto& f : zero) CHECK(f.current == 0.0);
            SchematicNetlist bad;
            CHECK(schematicWireCurrents(s, bad, ecur).empty());
        }

        // runtime value change by element ordinal (R1 1k -> 500)
        CircuitLive live2;
        CHECK(live2.load(nl.text));
        CHECK(live2.advance(5) == 5);
        CHECK(live2.setElementValue(1, 500.0));
        CHECK(live2.markers().size() == 1);
        CHECK(live2.advance(5) == 5);
        // a smaller R charges the capacitor faster at the same simulated time
        CircuitLive ref;
        CHECK(ref.load(nl.text));
        CHECK(ref.advance(10) == 10);
        CHECK(live2.channelTrace(1).back() > ref.channelTrace(1).back() + 0.5);
        CHECK(!live2.setElementValue(9, 1.0));
        CHECK(!live2.setElementValue(1, 0.0));
        CHECK(live2.advance(100) == 90 && live2.finished());
        CHECK(!live2.setElementValue(1, 1000.0));  // finished run is read-only
    }

    // connectivity: pin sharing, T-junction ground, diode / current source lines
    {
        Schematic s;
        CHECK(s.addComponent(Kind::Resistor, 2, 2, true, 1000.0) > 0);    // (2,2)-(3,2)
        CHECK(s.addComponent(Kind::Resistor, 3, 2, true, 1000.0) > 0);    // (3,2)-(4,2)
        CHECK(s.addComponent(Kind::Ground, 2, 2, true, 0.0) > 0);         // ground at pin (2,2)
        CHECK(s.addWire(4, 2, 4, 3));
        CHECK(s.addComponent(Kind::Ground, 4, 3, true, 0.0) > 0);         // ground at wire end
        const SchematicNetlist nl = s.toNetlist(1e-4, 1e-2);
        CHECK(nl.ok);
        CHECK(nl.nodeCount == 1);                          // only the shared middle pin is a node
        CHECK(nl.nodeNames[1] == "n1");
        CHECK(nl.componentNodeA[0] == 0 && nl.componentNodeB[0] == 1);
        CHECK(nl.componentNodeA[1] == 1 && nl.componentNodeB[1] == 0);
        CHECK(nl.wireNode[0] == 0);

        // ground on the interior vertex of a longer wire ties that whole net to 0
        Schematic t;
        // order: R1(0), I1(1), GND(2), D1(3), GND(4), GND(5)
        CHECK(t.addComponent(Kind::Resistor, 1, 2, true, 1000.0) > 0);         // (1,2)-(2,2)
        CHECK(t.addComponent(Kind::CurrentSource, 1, 4, false, 1e-3) > 0);     // (1,4)-(1,5)
        CHECK(t.addComponent(Kind::Ground, 4, 2, true, 0.0) > 0);
        CHECK(t.addComponent(Kind::Diode, 1, 4, true, 0.0) > 0);               // (1,4)-(2,4)
        CHECK(t.addComponent(Kind::Ground, 4, 4, true, 0.0) > 0);
        CHECK(t.addComponent(Kind::Ground, 4, 5, true, 0.0) > 0);
        CHECK(t.addWire(2, 2, 6, 2));
        CHECK(t.addWire(1, 2, 1, 4));
        CHECK(t.addWire(2, 4, 4, 4));
        CHECK(t.addWire(1, 5, 4, 5));
        const SchematicNetlist tn = t.toNetlist(1e-4, 1e-2);
        CHECK(tn.ok);
        CHECK(tn.nodeCount == 1);
        CHECK(tn.componentNodeA[0] == 1 && tn.componentNodeB[0] == 0);   // R1
        CHECK(tn.componentNodeA[1] == 1 && tn.componentNodeB[1] == 0);   // I1
        CHECK(tn.componentNodeA[2] == 0);                                // GND
        CHECK(tn.componentNodeA[3] == 1 && tn.componentNodeB[3] == 0);   // D1
        CHECK(tn.componentNodeA[4] == 0 && tn.componentNodeA[5] == 0);
        CHECK(has(tn.text, "D1 n1 0\n"));
        CHECK(has(tn.text, "I1 n1 0 0.001\n"));
        CHECK(has(tn.text, "R1 n1 0 1000\n"));
        // the generated deck parses and runs
        CircuitLive live;
        CHECK(live.load(tn.text));
        CHECK(live.advance(10) == 10);
    }


    // gate chips: placement geometry, overlap rules, editing and parameters
    {
        Schematic s;
        const int g1 = s.addGate(GateKind::And, 4, 2, GateModel::Cmos);
        CHECK(g1 > 0);
        CHECK(s.gates().size() == 1);
        CHECK(s.gates()[0].name == "U1");
        CHECK(s.gates()[0].inputCount() == 2 && s.gates()[0].pinCount() == 3);
        CHECK(s.gates()[0].pinX(0) == 4 && s.gates()[0].pinY(0) == 2);  // A top-left
        CHECK(s.gates()[0].pinX(1) == 4 && s.gates()[0].pinY(1) == 4);  // B bottom-left
        CHECK(s.gates()[0].pinX(2) == 6 && s.gates()[0].pinY(2) == 3);  // Y right-middle
        // out of bounds / block overlap rejected; touching block borders allowed
        CHECK(s.addGate(GateKind::Or, 19, 2) == -1);
        CHECK(s.addGate(GateKind::Or, 4, 9) == -1);
        CHECK(s.addGate(GateKind::Or, -1, 2) == -1);
        CHECK(s.addGate(GateKind::Or, 5, 3) == -1);
        s.clear();
        CHECK(s.gates().empty());
        const int ga = s.addGate(GateKind::And, 4, 2, GateModel::Cmos);
        CHECK(ga > 0 && s.gates()[0].name == "U1");
        // adjacent block sharing only the border is allowed
        const int gb = s.addGate(GateKind::Not, 6, 2, GateModel::Ideal);
        CHECK(gb > 0 && s.gates()[1].name == "U2");
        CHECK(s.gates()[1].inputCount() == 1 && s.gates()[1].pinCount() == 2);
        CHECK(s.gates()[1].pinX(0) == 6 && s.gates()[1].pinY(0) == 3);  // NOT A left-middle
        CHECK(s.gates()[1].pinX(1) == 8 && s.gates()[1].pinY(1) == 3);  // NOT Y right-middle
        // shared corner pin of the two blocks (U1.Y == U2.A) is the same vertex
        CHECK(s.gates()[1].pinX(0) == s.gates()[0].pinX(2) &&
              s.gates()[1].pinY(0) == s.gates()[0].pinY(2));
        // component inside a block rejected; a resistor ending at a pin is fine
        CHECK(s.addComponent(Kind::Resistor, 4, 2, true, 1000.0) == -1);
        CHECK(s.addComponent(Kind::Resistor, 3, 2, true, 1000.0) > 0);
        // ground at block center rejected, at a pin vertex allowed
        CHECK(s.addComponent(Kind::Ground, 5, 3, true, 0.0) == -1);
        CHECK(s.addComponent(Kind::Ground, 4, 2, true, 0.0) > 0);
        // wires through a gate body interior (center vertex) are rejected
        CHECK(!s.addWire(5, 1, 5, 4));
        CHECK(!s.addWire(4, 3, 6, 3));
        CHECK(s.addWire(1, 3, 4, 3));  // stops just left of the block
        // a gate whose center lies on an existing wire cannot be placed
        CHECK(s.addGate(GateKind::Or, 0, 2) == -1);

        // gate editing on a clean schematic
        Schematic e;
        const int g = e.addGate(GateKind::And, 4, 2, GateModel::Cmos);
        CHECK(g > 0);
        CHECK(e.setGateModel(g, GateModel::Ideal));
        CHECK(e.gate(g)->model == GateModel::Ideal);
        CHECK(e.setGateVth(g, 1.5) && e.gate(g)->vth == 1.5);
        CHECK(!e.setGateVth(g, 0.0));      // must be > 0
        CHECK(!e.setGateVth(g, 5.0));      // must be < Vdd
        CHECK(e.setGateVdd(g, 3.3) && e.gate(g)->vdd == 3.3);
        CHECK(e.setGateVth(g, 3.3) == false);  // 3.3 must be < 3.3
        CHECK(e.setGateVth(g, 1.6));
        CHECK(!e.setGateRon(g, 0.0));
        CHECK(e.setGateRoff(g, 1e6) && e.setGateRon(g, 100.0));
        CHECK(!e.setGateRoff(g, 50.0));  // Roff must exceed Ron
        CHECK(e.setGateModel(g, GateModel::Cmos));
        CHECK(!e.setGateVto(g, 5.0));    // Vto must be < Vdd
        CHECK(e.setGateVto(g, 0.7) && e.setGateKp(g, 5e-3));
        CHECK(e.setGateModel(g, GateModel::Bjt));
        CHECK(e.setGateRBase(g, 22e3) && e.setGateRPull(g, 4.7e3) && e.setGateBeta(g, 150.0));
        CHECK(!e.setGateBeta(g, -1.0));
        // atomic update rejects invalid combinations without changing the gate
        SchematicGate bad = *e.gate(g);
        bad.beta = -5.0;
        CHECK(!e.updateGate(bad));
        CHECK(e.gate(g)->beta == 150.0);
        CHECK(e.gate(g)->vto == 0.7);
        // kind change updates the pin layout; names keep counting up
        CHECK(e.setGateKind(g, GateKind::Not));
        CHECK(e.gate(g)->pinCount() == 2 && e.gate(g)->pinY(0) == 3);
        CHECK(e.gate(g)->name == "U1");
        CHECK(e.moveGate(g, 8, 4) && e.gate(g)->x == 8 && e.gate(g)->y == 4);
        CHECK(!e.moveGate(g, 19, 4));
        const int g2 = e.addGate(GateKind::Xor, 1, 1, GateModel::Ideal);
        CHECK(g2 > 0 && e.gate(g2)->name == "U2");
        CHECK(e.removeGate(g));
        CHECK(!e.removeGate(g));
        CHECK(e.gates().size() == 1 && e.findGate(g2) == 0);
        CHECK(e.addGate(GateKind::Or, 4, 5, GateModel::Bjt) > 0);
        CHECK(e.gates().back().name == "U3");
        e.clear();
        CHECK(e.addGate(GateKind::Or, 4, 5) > 0 && e.gates().back().name == "U1");
        CHECK(std::string(Schematic::gateKindName(GateKind::Nand)) == "与非门");
        CHECK(std::string(Schematic::gateModelName(GateModel::Cmos)) == "CMOS 级");
        CHECK(std::string(Schematic::gateModelTag(GateModel::Bjt)) == "BJT");
    }

    // gate chips: all 7 kinds x 3 models produce the right logic levels
    {
        const GateKind kinds[] = {GateKind::Not,  GateKind::And, GateKind::Or, GateKind::Nand,
                                  GateKind::Nor,  GateKind::Xor, GateKind::Xnor};
        const GateModel models[] = {GateModel::Ideal, GateModel::Cmos, GateModel::Bjt};
        for (GateModel model : models) {
            for (GateKind kind : kinds) {
                const bool two = kind != GateKind::Not;
                const int combos = two ? 4 : 2;
                for (int bits = 0; bits < combos; ++bits) {
                    const bool a = (bits & 1) != 0;
                    const bool b = two && ((bits & 2) != 0);
                    const double v = simulateGate(kind, model, a, b);
                    const bool want = expectedGate(kind, a, b);
                    const bool ok = want ? (v > 4.3) : (v < 0.3);
                    if (!ok)
                        std::cerr << "gate fail model=" << static_cast<int>(model)
                                  << " kind=" << static_cast<int>(kind) << " bits=" << bits
                                  << " v=" << v << "\n";
                    CHECK(ok);
                    if (model == GateModel::Ideal) {
                        if (want) CHECK(v > 4.8);
                        else CHECK(v < 0.02);
                    }
                }
            }
        }
    }

    // gate non-idealities: output resistance, saturation drop, input current
    {
        // CMOS: a heavier load pulls the high level down (finite PMOS on-resistance)
        const double cmos1k = simulateGate(GateKind::Not, GateModel::Cmos, false, false, 1e3);
        const double cmos100k = simulateGate(GateKind::Not, GateModel::Cmos, false, false, 100e3);
        CHECK(cmos1k > 4.8 && cmos1k < 4.95);
        CHECK(cmos100k > 4.98 && cmos100k <= 5.0001);
        CHECK(cmos1k < cmos100k - 0.05);
        // BJT: finite Vce(sat) keeps the low level above zero; stronger pull-up
        // resistor restores the high level toward Vdd; input draws base current
        const double bjtLow = simulateGate(GateKind::Not, GateModel::Bjt, true, false, 10e3);
        const double bjtHigh10k = simulateGate(GateKind::Not, GateModel::Bjt, false, false, 10e3);
        const double bjtHigh100k = simulateGate(GateKind::Not, GateModel::Bjt, false, false, 100e3);
        CHECK(bjtLow > 0.02 && bjtLow < 0.25);
        CHECK(bjtHigh10k > 4.3 && bjtHigh10k < 4.9);
        CHECK(bjtHigh100k > bjtHigh10k + 0.2);
        CHECK(bjtHigh100k > 4.85);
        // ideal switch gate: low ~ 0, high determined only by Ron vs load
        const double ideal1k = simulateGate(GateKind::Not, GateModel::Ideal, false, false, 1e3);
        CHECK(ideal1k > 4.9 && ideal1k < 5.0);
        // input current: MOS gate is insulating, BJT base resistor loads the source
        {
            Schematic s;
            s.addComponent(Kind::VoltageSource, 2, 3, false, 5.0);  // V1 drives BJT input
            s.addComponent(Kind::Ground, 2, 4, true, 0.0);
            const int gb = s.addGate(GateKind::Not, 7, 2, GateModel::Bjt);
            CHECK(gb > 0);
            s.addComponent(Kind::Resistor, 10, 3, false, 10e3);
            s.addComponent(Kind::Ground, 10, 4, true, 0.0);
            s.addWire(2, 3, 7, 3);
            s.addWire(9, 3, 10, 3);
            CHECK(s.components().size() == 4 && s.wires().size() == 2);
            const SchematicNetlist nl = s.toNetlist(1e-6, 1e-3);
            CHECK(nl.ok);
            CircuitLive live;
            CHECK(live.load(nl.text));
            CHECK(live.advance(3) == 3);
            double v = 0.0, i = 0.0, pw = 0.0;
            CHECK(live.elementState(0, v, i, pw));  // V1 supplies base current
            CHECK(std::fabs(i) > 1e-4);
        }
    }

    // gate netlist mapping: pins, hidden supply, contiguous element ranges, wire currents
    {
        Schematic s = demoMixSchematic(0);
        CHECK(s.gates().size() == 2);
        CHECK(s.gates()[0].model == GateModel::Cmos && s.gates()[1].model == GateModel::Ideal);
        const SchematicNetlist nl = s.toNetlist(5e-6, 3e-3);
        CHECK(nl.ok);
        CHECK(nl.gateNet.size() == 2);
        CHECK(nl.gateNet[0].pinNodes.size() == 3 && nl.gateNet[1].pinNodes.size() == 2);
        // output pin of the NAND and input pin of the NOT share schematic node
        CHECK(nl.gateNet[0].pinNodes[2] == nl.gateNet[1].pinNodes[0]);
        CHECK(nl.gateNet[0].elementCount == 6);  // hidden Vdd + 4 MOSFETs + bleed
        CHECK(nl.gateNet[1].elementCount == 3);  // hidden Vdd + 2 switches
        CHECK(nl.gateNet[1].elementBegin == nl.gateNet[0].elementBegin + nl.gateNet[0].elementCount);
        int expectedElems = 0;
        for (const SchematicComponent& c : s.components())
            if (c.kind != Kind::Ground) ++expectedElems;
        expectedElems += nl.gateNet[0].elementCount + nl.gateNet[1].elementCount;
        CHECK(nl.elementCount == expectedElems);
        CHECK(has(nl.text, ".model u1n nmos("));
        CHECK(has(nl.text, ".model u1p pmos(vto=-0.8"));
        CHECK(has(nl.text, ".model u2sp sw(ron=10"));
        CHECK(has(nl.text, "Vu1dd u1_vdd 0 5"));
        CHECK(has(nl.text, "Mu1apa"));
        CHECK(has(nl.text, "Su2ap n4 u2_vdd 0 n3 u2sn"));
        // every gate pin terminal is listed for wire-current estimation
        int outRefs = 0, v1Refs = 0;
        for (const SchematicPinRef& p : nl.pins) {
            if (p.node == nl.gateNet[0].pinNodes.back() && p.x == 9 && p.y == 3 &&
                p.element >= nl.gateNet[0].elementBegin &&
                p.element < nl.gateNet[0].elementBegin + nl.gateNet[0].elementCount)
                ++outRefs;
            if (p.node == nl.componentNodeA[0] && p.element == 0) ++v1Refs;
        }
        CHECK(outRefs == 3);  // three MOSFET drain terminals at the NAND output
        CHECK(v1Refs == 1);
        // BJT + ideal model netlist text
        Schematic b = demoMixSchematic(1);
        const SchematicNetlist bn = b.toNetlist(5e-6, 3e-3);
        CHECK(bn.ok);
        CHECK(has(bn.text, ".model u1q npn(is=1e-14 bf=100 br=1)"));
        CHECK(has(bn.text, "Qu1aqa n3 u1_ab1 u1_ae u1q"));
        CHECK(bn.gateNet[0].elementCount == 6);  // Vdd + RbA + Qa + RbB + Qb + Rc
        // live simulation: input low -> U1 high, U2 low; input high -> swapped
        CircuitLive live;
        CHECK(live.load(nl.text));
        CHECK(live.advance(120) == 120);
        double u1 = 0.0, u2 = 0.0;
        CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[0].pinNodes[2])], u1));
        CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[1].pinNodes[1])], u2));
        CHECK(u1 > 4.2 && u2 < 0.05);
        CHECK(live.setElementValue(0, 5.0));  // tune V1 (component 0) to logic high
        CHECK(live.advance(300) == 300);
        CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[0].pinNodes[2])], u1));
        CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[1].pinNodes[1])], u2));
        CHECK(u1 < 0.2 && u2 > 4.5);
        // wire currents from full terminal currents: with V1 = 0 V the NAND
        // output is high and its wire feeds R1 (C1 settled after 250 steps)
        {
            CircuitLive flowLive;
            CHECK(flowLive.load(nl.text));
            CHECK(flowLive.advance(250) == 250);
            double u1h = 0.0;
            CHECK(flowLive.nodeVoltage(
                nl.nodeNames[static_cast<std::size_t>(nl.gateNet[0].pinNodes[2])], u1h));
            CHECK(u1h > 4.2);
            std::vector<std::array<double, 3>> tcur(
                static_cast<std::size_t>(nl.elementCount), {0.0, 0.0, 0.0});
            for (int e = 0; e < nl.elementCount; ++e) {
                double c[3] = {0.0, 0.0, 0.0};
                const int n = flowLive.elementTerminalCurrents(e, c);
                CHECK(n == 2 || n == 3);
                CHECK(std::fabs(c[0] + c[1] + (n == 3 ? c[2] : 0.0)) < 1e-9);
                tcur[static_cast<std::size_t>(e)] = {c[0], c[1], c[2]};
            }
            const std::vector<SchematicWireCurrent> flows = schematicWireCurrents(s, nl, tcur);
            CHECK(!flows.empty());
            auto flowAt = [&](int x1, int y1, int x2, int y2) -> double {
                for (const auto& f : flows)
                    if (f.x1 == x1 && f.y1 == y1 && f.x2 == x2 && f.y2 == y2)
                        return f.current;
                return 0.0;
            };
            const double iR1 = u1h / 1e3;
            CHECK(std::fabs(flowAt(9, 3, 10, 3) - iR1) < 0.03 * iR1);
            CHECK(std::fabs(flowAt(10, 3, 11, 3)) < 0.03 * iR1);  // remaining into C1? no: tap
            // vertical tap wire down to R1 carries the resistor current
            CHECK(std::fabs(std::fabs(flowAt(10, 3, 10, 4)) - iR1) < 0.03 * iR1);
            // ideal NOT input is high-impedance: wire (11,3)->(12,3) carries ~0
            CHECK(std::fabs(flowAt(11, 3, 12, 3)) < 1e-6);
        }
    }

    // node voltage lookup by SPICE name is independent of node numbering order
    {
        Schematic s;
        // V1 first touches the right-hand net, so the SPICE parser numbers it
        // before the left-hand net although the schematic numbers vertices by x.
        s.addComponent(Kind::VoltageSource, 10, 2, false, 5.0);  // V1: (10,2)+ -> (10,3)-
        s.addComponent(Kind::Ground, 10, 3, true, 0.0);
        s.addComponent(Kind::Resistor, 2, 2, true, 1000.0);      // R1: (2,2) -> (3,2)
        s.addComponent(Kind::Resistor, 2, 3, false, 1000.0);     // R2: (2,3) -> (2,4)
        s.addComponent(Kind::Ground, 2, 4, true, 0.0);
        s.addWire(3, 2, 10, 2);  // right net
        s.addWire(2, 2, 2, 3);   // left net
        const SchematicNetlist nl = s.toNetlist(1e-4, 1e-2);
        CHECK(nl.ok);
        CHECK(nl.nodeNames.size() == 3 && nl.nodeNames[1] == "n1" && nl.nodeNames[2] == "n2");
        CHECK(nl.componentNodeA[0] == 2);  // V1+ is schematic n2
        CHECK(nl.componentNodeA[2] == 1);  // R1 left pin is n1
        CHECK(nl.componentNodeB[2] == 2);  // R1 right pin is n2
        CircuitLive live;
        CHECK(live.load(nl.text));
        CHECK(live.advance(2) == 2);
        double v1 = 0.0, v2 = 0.0, vg = -1.0;
        CHECK(live.nodeVoltage("n1", v1) && live.nodeVoltage("n2", v2));
        CHECK(live.nodeVoltage("0", vg) && vg == 0.0);
        CHECK(std::fabs(v2 - 5.0) < 1e-9);  // source net
        CHECK(std::fabs(v1 - 2.5) < 1e-6);  // divider midpoint
        CHECK(!live.nodeVoltage("nope", v1));
        // channel traces follow SPICE node order, not schematic node order
        CHECK(live.channelName(0) == "V(n2)" && live.channelName(1) == "V(n1)");
        int tcCount = 0;
        double tc[3];
        CHECK((tcCount = live.elementTerminalCurrents(1, tc)) == 2);
        CHECK(std::fabs(tc[0] + tc[1]) < 1e-12);
        CHECK(live.elementTerminalCurrents(99, tc) == 0);
    }

    // built-in mixed demos: structure and static logic levels
    {
        CHECK(demoMixCount() == 2);
        for (int i = 0; i < 2; ++i) {
            Schematic s = demoMixSchematic(i);
            CHECK(s.gates().size() == 2);
            CHECK(s.components().size() == 9);
            const SchematicNetlist nl = s.toNetlist(5e-6, 3e-3);
            CHECK(nl.ok);
            CircuitLive live;
            CHECK(live.load(nl.text));
            CHECK(live.advance(150) == 150);  // C1 charges through the gate output resistance
            double u1 = 0.0, u2 = 0.0;
            CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[0].pinNodes[2])], u1));
            CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(nl.gateNet[1].pinNodes[1])], u2));
            CHECK(u1 > 4.2 && u2 < 0.05);  // V1 = 0 V: NAND high, inverter low
        }
    }

    // sequential ICs: geometry, naming, demo and ideal-model behaviour
    {
        struct SeqInfo {
            GateKind kind;
            const char* name;
            int inputs;
            int pins;
            int outs;
        };
        const SeqInfo seq[] = {
            {GateKind::SrLatch, "SR锁存器", 2, 4, 2},
            {GateKind::DLatch, "D锁存器", 2, 4, 2},
            {GateKind::DFlop, "D触发器", 2, 4, 2},
            {GateKind::JKFlop, "JK触发器", 3, 5, 2},
            {GateKind::TFlop, "T触发器", 2, 4, 2},
        };
        for (const SeqInfo& si : seq) {
            SchematicGate g;
            g.kind = si.kind;
            CHECK(g.sequential());
            CHECK(g.inputCount() == si.inputs);
            CHECK(g.pinCount() == si.pins);
            CHECK(g.outputCount() == si.outs);
            CHECK(g.mainOutPin() == si.pins - si.outs);
            CHECK(std::string(Schematic::gateKindName(si.kind)) == si.name);
        }
        SchematicGate comb;
        comb.kind = GateKind::Nand;
        CHECK(!comb.sequential() && comb.outputCount() == 1);

        // demoSeqSchematic: structure + one full D-FF clock sequence
        Schematic s = demoSeqSchematic();
        CHECK(s.gates().size() == 1);
        CHECK(s.components().size() == 11);
        CHECK(s.gates()[0].kind == GateKind::DFlop);
        const SchematicNetlist nl = s.toNetlist(5e-6, 3e-2);
        CHECK(nl.ok);
        CircuitLive live;
        CHECK(live.load(nl.text));
        CHECK(live.advance(150) == 150);
        const int qNode = nl.gateNet[0].pinNodes[static_cast<std::size_t>(s.gates()[0].mainOutPin())];
        double q = -1.0;
        // clock D = 0 through: power-up Q=1 (biased) -> Q=0
        CHECK(live.setElementValue(nl.componentElement[0], 0.0));
        CHECK(live.setElementValue(nl.componentElement[2], 5.0));
        CHECK(live.advance(300) == 300);
        CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(qNode)], q));
        CHECK(q < 0.3);
        // D = 1, next rising edge -> Q = 1
        CHECK(live.setElementValue(nl.componentElement[2], 0.0));
        CHECK(live.advance(150) == 150);
        CHECK(live.setElementValue(nl.componentElement[0], 5.0));
        CHECK(live.advance(100) == 100);
        CHECK(live.setElementValue(nl.componentElement[2], 5.0));
        CHECK(live.advance(300) == 300);
        CHECK(live.nodeVoltage(nl.nodeNames[static_cast<std::size_t>(qNode)], q));
        CHECK(q > 4.6);
    }

    // value formatting
    {
        CHECK(Schematic::formatValue(Kind::Resistor, 1000.0) == "1kΩ");
        CHECK(Schematic::formatValue(Kind::Resistor, 2200.0) == "2.2kΩ");
        CHECK(Schematic::formatValue(Kind::Capacitor, 1e-6) == "1µF");
        CHECK(Schematic::formatValue(Kind::Inductor, 1e-3) == "1mH");
        CHECK(Schematic::formatValue(Kind::VoltageSource, 5.0) == "5V");
        CHECK(Schematic::formatValue(Kind::CurrentSource, 1e-3) == "1mA");
        CHECK(Schematic::formatValue(Kind::Resistor, 1e6) == "1MΩ");
        CHECK(Schematic::formatValue(Kind::Diode, 0.0).empty());
        CHECK(Schematic::formatValue(Kind::Ground, 0.0).empty());
        CHECK(std::string(Schematic::kindName(Kind::Capacitor)) == "电容");
        CHECK(std::string(Schematic::kindUnit(Kind::Capacitor)) == "F");
    }

    if (g_fail == 0) {
        std::cout << "test_gui_schematic: all checks passed\n";
        return 0;
    }
    std::cerr << "test_gui_schematic: " << g_fail << " failure(s)\n";
    return 1;
}
