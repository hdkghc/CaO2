/** @file tests/test_gui_digital.cpp
 *  @brief Tests for the digital schematic model: symbols/pins, wires,
 *         KiCad-style connectivity, simulator build and demo circuits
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
#include <iostream>
#include <string>

#include "digital_schematic.hpp"

using cao2::gui::DigitalBuild;
using cao2::gui::DigitalComponent;
using cao2::gui::DigitalNetlist;
using cao2::gui::DigitalSchematic;
using Kind = cao2::gui::DigitalComponent::Kind;

static int g_fail = 0;

#define CHECK(cond)                                                      \
    do {                                                                 \
        if (!(cond)) {                                                   \
            std::cerr << "FAIL line " << __LINE__ << ": " #cond << "\n"; \
            ++g_fail;                                                    \
        }                                                                \
    } while (0)

int main() {
    // ---- symbols, pin geometry, naming, validation ----
    {
        DigitalComponent c;
        c.kind = Kind::DFlipFlop;
        c.x = 10;
        c.y = 4;
        c.rot = 0;
        CHECK(c.pinCount() == 4);
        CHECK(c.pin(0).x == 9 && c.pin(0).y == 3 && c.pin(0).name == "D");
        CHECK(c.pin(1).x == 9 && c.pin(1).y == 5 && c.pin(1).name == "CLK");
        CHECK(c.pin(2).x == 11 && c.pin(2).y == 3 && c.pin(2).name == "Q");
        CHECK(c.pin(3).x == 11 && c.pin(3).y == 5 && c.pin(3).name == "~Q");
        c.rot = 1;  // 90 degrees clockwise: left pins move to the top
        CHECK(c.pin(0).x == 11 && c.pin(0).y == 3);
        CHECK(c.pin(1).x == 9 && c.pin(1).y == 3);
        CHECK(c.pin(2).x == 11 && c.pin(2).y == 5);
        CHECK(c.pin(3).x == 9 && c.pin(3).y == 5);
        c.rot = 2;
        CHECK(c.pin(0).x == 11 && c.pin(0).y == 5);
        CHECK(c.pin(3).x == 9 && c.pin(3).y == 3);
        c.kind = Kind::Xor;
        c.x = 11;
        c.y = 3;
        c.rot = 0;
        CHECK(c.pinCount() == 3);
        CHECK(c.pin(0).x == 10 && c.pin(0).y == 2 && c.pin(0).name == "A");
        CHECK(c.pin(1).x == 10 && c.pin(1).y == 4 && c.pin(1).name == "B");
        CHECK(c.pin(2).x == 12 && c.pin(2).y == 3 && c.pin(2).name == "Y");
        c.rot = 1;
        CHECK(c.pin(0).x == 12 && c.pin(0).y == 2);
        CHECK(c.pin(1).x == 10 && c.pin(1).y == 2);
        CHECK(c.pin(2).x == 11 && c.pin(2).y == 4);
        CHECK(std::string(DigitalSchematic::kindPrefix(Kind::Nand)) == "NAND");
        CHECK(std::string(DigitalSchematic::kindGroup(Kind::DFlipFlop)) == "时序");
        CHECK(std::string(DigitalSchematic::kindName(Kind::Led)).find("LED") !=
              std::string::npos);

        DigitalSchematic s;
        // anchors must stay at least one cell away from the border
        CHECK(s.addComponent(Kind::Switch, 0, 2, 0) == -1);
        CHECK(s.addComponent(Kind::And, 10, 0, 0) == -1);
        CHECK(s.addComponent(Kind::And, 20, 5, 0) == -1);
        CHECK(s.addComponent(Kind::And, 10, 10, 0) == -1);
        const int sw1 = s.addComponent(Kind::Switch, 3, 2, 0);
        CHECK(sw1 > 0);
        CHECK(s.addComponent(Kind::Led, 3, 2, 0) == -1);  // anchor already used
        CHECK(s.addComponent(Kind::Clock, 4, 5, 0) > 0);
        const int gateId = s.addComponent(Kind::And, 11, 3, 0);
        const int dffId = s.addComponent(Kind::DFlipFlop, 10, 4, 0);
        CHECK(gateId > 0 && dffId > 0);
        CHECK(s.components().size() == 4);
        CHECK(s.component(sw1) && s.component(sw1)->name == "SW1");
        CHECK(s.findComponent(sw1) == 0);
        CHECK(s.component(sw1)->pin(0).x == 3 && s.component(sw1)->pin(0).y == 2);
        // names keep counting after deletion
        CHECK(s.removeComponent(sw1));
        CHECK(!s.removeComponent(sw1));
        const int swNext = s.addComponent(Kind::Switch, 3, 2, 0);
        CHECK(swNext > 0 && s.component(swNext)->name == "SW2");
        CHECK(s.components().size() == 4);
        // rotation helpers
        CHECK(s.setComponentRotation(gateId, 5));  // normalised to 1
        CHECK(s.component(gateId)->rot == 1);
        CHECK(s.setComponentRotation(gateId, 0));
        CHECK(s.component(dffId)->kind == Kind::DFlipFlop);
        // switch state helpers
        CHECK(s.toggleSwitch(swNext) && s.component(swNext)->state == 1);
        CHECK(s.toggleSwitch(swNext) && s.component(swNext)->state == 0);
        CHECK(s.setSwitchState(swNext, 1) && s.component(swNext)->state == 1);
        CHECK(!s.setSwitchState(swNext, 2));
        CHECK(!s.toggleSwitch(gateId));
        // move: rejects occupied anchor and out-of-bounds
        CHECK(!s.moveComponent(swNext, 4, 5));  // clock sits on (4,5)
        CHECK(!s.moveComponent(swNext, 0, 2));
        CHECK(s.moveComponent(swNext, 2, 2));
        CHECK(!s.moveComponent(swNext, 0, 0));
        CHECK(s.component(swNext) && s.component(swNext)->x == 2 && s.component(swNext)->y == 2);
    }

    // ---- wires ----
    {
        DigitalSchematic s;
        CHECK(s.addWire(2, 2, 6, 2));
        CHECK(s.wires().size() == 1);
        CHECK(s.wires()[0].x1 == 2 && s.wires()[0].x2 == 6 && s.wires()[0].y1 == 2 &&
              s.wires()[0].y2 == 2);
        CHECK(s.addWire(9, 5, 9, 5) == false);   // zero length
        CHECK(s.addWire(1, 1, 4, 4) == false);   // diagonal
        CHECK(s.addWire(-1, 2, 4, 2) == false);  // out of bounds
        CHECK(s.addWire(2, 2, 6, 2) == false);   // exact duplicate
        CHECK(s.addWire(3, 2, 5, 2) == false);   // fully covered
        CHECK(s.addWire(5, 2, 4, 2) == false);   // covered even when reversed
        CHECK(s.addWire(9, 4, 9, 1));            // normalised to y1<=y2
        CHECK(s.wires().size() == 2);
        CHECK(s.wires()[1].y1 == 1 && s.wires()[1].y2 == 4 && s.wires()[1].x1 == 9);
        CHECK(s.addWire(6, 2, 9, 2));            // extending is allowed
        CHECK(s.wires().size() == 3);
        CHECK(s.removeWire(1));
        CHECK(s.wires().size() == 2);
        CHECK(!s.removeWire(5));
        CHECK(!s.removeWire(-1));
    }

    // ---- connectivity: crossing vs T junction vs pin on wire ----
    {
        DigitalSchematic s;
        CHECK(s.addComponent(Kind::Switch, 1, 5, 0) > 0);
        CHECK(s.addComponent(Kind::Switch, 5, 1, 0) > 0);
        CHECK(s.addComponent(Kind::Led, 9, 5, 0) > 0);
        // horizontal wire (1,5)-(9,5) and vertical wire (5,1)-(5,9) cross at (5,5)
        CHECK(s.addWire(1, 5, 9, 5));
        CHECK(s.addWire(5, 1, 5, 9));
        DigitalNetlist nl = s.buildNets();
        CHECK(nl.ok && nl.netCount == 2);
        CHECK(nl.pinNetOf(0, 0) == nl.pinNetOf(2, 0));  // SW1 connects to LED
        CHECK(nl.pinNetOf(1, 0) != nl.pinNetOf(2, 0));  // SW2 does not (crossing)
        CHECK(nl.wireNet[0] != nl.wireNet[1]);
    }
    {
        // T junction: a wire ending on another wire's interior connects
        DigitalSchematic t;
        CHECK(t.addComponent(Kind::Switch, 1, 5, 0) > 0);  // pin (1,5)
        CHECK(t.addComponent(Kind::Switch, 5, 8, 0) > 0);  // pin (5,8)
        CHECK(t.addComponent(Kind::Led, 9, 5, 0) > 0);     // pin (9,5)
        CHECK(t.addWire(1, 5, 9, 5));
        CHECK(t.addWire(5, 5, 5, 8));
        DigitalNetlist nl = t.buildNets();
        CHECK(nl.ok && nl.netCount == 1);
        CHECK(nl.pinNetOf(0, 0) == nl.pinNetOf(1, 0));
        CHECK(nl.pinNetOf(0, 0) == nl.pinNetOf(2, 0));
        CHECK(nl.wireNet[0] == nl.wireNet[1]);
        // dangling wire without pins forms its own net
        CHECK(t.addWire(15, 1, 18, 1));
        nl = t.buildNets();
        CHECK(nl.ok && nl.netCount == 2);
        // coincident pins connect directly without a wire
        DigitalSchematic p;
        CHECK(p.addComponent(Kind::Led, 4, 4, 0) > 0);
        CHECK(p.addComponent(Kind::And, 3, 4, 0) > 0);  // output pin at (4,4)
        nl = p.buildNets();
        CHECK(nl.ok && nl.netCount == 3);  // AND Y + LED share one; two inputs alone
        CHECK(nl.pinNetOf(0, 0) == nl.pinNetOf(1, 2));
        CHECK(nl.pinNetOf(1, 0) != nl.pinNetOf(1, 2));
        CHECK(nl.pinNetOf(1, 0) != nl.pinNetOf(1, 1));
    }

    // ---- empty schematic ----
    {
        DigitalSchematic s;
        DigitalNetlist nl = s.buildNets();
        CHECK(!nl.ok && !nl.error.empty() && nl.netCount == 0);
        DigitalBuild b = s.build();
        CHECK(!b.ok && !b.error.empty());
    }

    // ---- half adder demo: connectivity, build, truth table ----
    {
        DigitalSchematic s = cao2::gui::digitalDemo(0);
        CHECK(cao2::gui::digitalDemoCount() == 2);
        CHECK(std::string(cao2::gui::digitalDemoName(0)).find("半加器") != std::string::npos);
        CHECK(s.components().size() == 6);
        CHECK(s.wires().size() == 8);
        DigitalNetlist nl = s.buildNets();
        CHECK(nl.ok && nl.netCount == 4);
        // component order: SW1, SW2, XOR1, AND1, LED1, LED2
        const int sw1Net = nl.pinNetOf(0, 0);
        const int sw2Net = nl.pinNetOf(1, 0);
        const int xorOut = nl.pinNetOf(2, 2);
        const int andOut = nl.pinNetOf(3, 2);
        const int led1Net = nl.pinNetOf(4, 0);
        const int led2Net = nl.pinNetOf(5, 0);
        CHECK(nl.pinNetOf(2, 0) == sw1Net && nl.pinNetOf(3, 0) == sw1Net);
        CHECK(nl.pinNetOf(2, 1) == sw2Net && nl.pinNetOf(3, 1) == sw2Net);
        CHECK(xorOut == led1Net && andOut == led2Net);
        CHECK(sw1Net != sw2Net && sw1Net != xorOut && sw1Net != andOut);
        CHECK(xorOut != andOut);

        DigitalBuild b = s.build();
        CHECK(b.ok && b.nets.netCount == 4);
        CHECK(b.sim.netCount() == 4 && b.sim.elementCount() == 6);
        CHECK(b.componentSim.size() == 6 && b.componentSim[0] == 0 && b.componentSim[5] == 5);
        // inputs 00 -> sum 0, carry 0
        CHECK(b.sim.netValue(sw1Net) == 0 && b.sim.netValue(sw2Net) == 0);
        CHECK(b.sim.netValue(led1Net) == 0 && b.sim.netValue(led2Net) == 0);
        // 10 -> sum 1, carry 0 (toggle through the same path the UI uses)
        CHECK(s.setSwitchState(s.components()[0].id, 1));
        CHECK(b.sim.setSource(b.componentSim[0], 1) && b.sim.settle());
        CHECK(b.sim.netValue(led1Net) == 1 && b.sim.netValue(led2Net) == 0);
        // 01 -> sum 1, carry 0
        CHECK(s.setSwitchState(s.components()[0].id, 0));
        CHECK(b.sim.setSource(b.componentSim[0], 0) && b.sim.settle());
        CHECK(s.setSwitchState(s.components()[1].id, 1));
        CHECK(b.sim.setSource(b.componentSim[1], 1) && b.sim.settle());
        CHECK(b.sim.netValue(led1Net) == 1 && b.sim.netValue(led2Net) == 0);
        // 11 -> sum 0, carry 1
        CHECK(s.setSwitchState(s.components()[0].id, 1));
        CHECK(b.sim.setSource(b.componentSim[0], 1) && b.sim.settle());
        CHECK(b.sim.netValue(led1Net) == 0 && b.sim.netValue(led2Net) == 1);
        // rebuilding from the model reflects the stored switch states (11)
        DigitalBuild b2 = s.build();
        CHECK(b2.ok);
        CHECK(b2.sim.netValue(led1Net) == 0 && b2.sim.netValue(led2Net) == 1);
        // reset keeps switch state (11)
        b2.sim.reset();
        CHECK(b2.sim.netValue(led1Net) == 0 && b2.sim.netValue(led2Net) == 1);
    }

    // ---- D flip-flop divide-by-2 demo ----
    {
        DigitalSchematic s = cao2::gui::digitalDemo(1);
        CHECK(s.components().size() == 3);
        CHECK(s.wires().size() == 7);
        DigitalNetlist nl = s.buildNets();
        CHECK(nl.ok && nl.netCount == 3);
        // order: CLK1, DFF1, LED1
        const int clkNet = nl.pinNetOf(0, 0);
        const int dNet = nl.pinNetOf(1, 0);
        const int qNet = nl.pinNetOf(1, 2);
        const int ledNet = nl.pinNetOf(2, 0);
        CHECK(nl.pinNetOf(1, 1) == clkNet);  // DFF CLK pin
        CHECK(nl.pinNetOf(1, 3) == dNet);    // ~Q feeds back to D
        CHECK(qNet == ledNet);
        CHECK(clkNet != dNet && clkNet != qNet && dNet != qNet);

        DigitalBuild b = s.build();
        CHECK(b.ok);
        // powers up Q=0, ~Q=1 (so D=1), clock low
        CHECK(b.sim.netValue(clkNet) == 0);
        CHECK(b.sim.netValue(qNet) == 0 && b.sim.netValue(ledNet) == 0);
        CHECK(b.sim.netValue(dNet) == 1);
        b.sim.tick();  // t=1 clock low
        CHECK(b.sim.time() == 1 && b.sim.netValue(qNet) == 0);
        b.sim.tick();  // t=2 rising edge, Q updates one tick later
        CHECK(b.sim.netValue(clkNet) == 1 && b.sim.netValue(qNet) == 0);
        b.sim.tick();  // t=3 Q=1, ~Q=0 -> D=0
        CHECK(b.sim.netValue(qNet) == 1 && b.sim.netValue(ledNet) == 1);
        CHECK(b.sim.netValue(dNet) == 0);
        b.sim.tick();  // t=4 falling edge
        CHECK(b.sim.netValue(clkNet) == 0 && b.sim.netValue(qNet) == 1);
        b.sim.tick();  // t=5
        b.sim.tick();  // t=6 rising edge with D=0
        CHECK(b.sim.netValue(clkNet) == 1 && b.sim.netValue(qNet) == 1);
        b.sim.tick();  // t=7
        CHECK(b.sim.netValue(qNet) == 0 && b.sim.netValue(ledNet) == 0);
        CHECK(b.sim.netValue(dNet) == 1);
        // reset returns to Q=0, t=0
        b.sim.reset();
        CHECK(b.sim.time() == 0 && b.sim.netValue(qNet) == 0 && b.sim.netValue(clkNet) == 0);
    }

    // ---- unknown / floating nets ----
    {
        DigitalSchematic s;
        CHECK(s.addComponent(Kind::Switch, 2, 5, 0) > 0);  // pin (2,5)
        CHECK(s.addComponent(Kind::Not, 6, 5, 0) > 0);     // in (5,5), out (7,5)
        CHECK(s.addWire(2, 5, 5, 5));
        DigitalNetlist nl = s.buildNets();
        CHECK(nl.ok && nl.netCount == 2);  // net of switch+NOT input, NOT output alone
        DigitalBuild b = s.build();
        CHECK(b.ok);
        const int inNet = nl.pinNetOf(0, 0);
        const int outNet = nl.pinNetOf(1, 1);
        CHECK(inNet == nl.pinNetOf(1, 0));
        CHECK(b.sim.netValue(inNet) == 0 && b.sim.netValue(outNet) == 1);
        // unwired gate inputs read unknown until driven
        DigitalSchematic u;
        const int gate = u.addComponent(Kind::Or, 8, 5, 0);
        CHECK(gate > 0);
        DigitalBuild ub = u.build();
        CHECK(ub.ok);
        DigitalNetlist un = u.buildNets();
        CHECK(un.netCount == 3);
        for (int p = 0; p < 3; ++p) CHECK(ub.sim.netValue(un.pinNetOf(0, p)) == -1);
        // a switch driving one input to 0 still leaves the OR output unknown
        CHECK(u.addComponent(Kind::Switch, 6, 4, 0) > 0);  // pin (6,4) -> wire to (7,4)
        CHECK(u.addComponent(Kind::Switch, 6, 6, 0) > 0);  // pin (6,6)
        CHECK(u.addWire(6, 4, 7, 4));
        DigitalBuild ub2 = u.build();
        CHECK(ub2.ok);
        DigitalNetlist un2 = u.buildNets();
        // switch 1 is wired to OR input A; switch 2 at (6,6) is NOT on input B (7,6)
        CHECK(un2.pinNetOf(1, 0) == un2.pinNetOf(0, 0));
        CHECK(un2.pinNetOf(2, 0) != un2.pinNetOf(0, 1));
        CHECK(ub2.sim.netValue(un2.pinNetOf(0, 2)) == -1);  // OR(0, unknown) = unknown
    }

    if (g_fail == 0) {
        std::cout << "test_gui_digital: all checks passed\n";
        return 0;
    }
    std::cerr << "test_gui_digital: " << g_fail << " failure(s)\n";
    return 1;
}
