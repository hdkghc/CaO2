/** @file src/schematic.hpp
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
#ifndef CAO2_GUI_SCHEMATIC_HPP_
#define CAO2_GUI_SCHEMATIC_HPP_

#include <array>
#include <string>
#include <vector>

namespace cao2 {
namespace gui {

/// One schematic symbol. Two-terminal parts occupy the grid edge from pin A
/// (x, y) to pin B (x+1, y) when horizontal, or (x, y+1) when vertical.
/// Ground occupies a single grid vertex (x, y).
struct SchematicComponent {
    enum class Kind { Resistor, Capacitor, Inductor, VoltageSource, CurrentSource, Diode, Ground };
    int id = 0;
    Kind kind = Kind::Resistor;
    int x = 0;
    int y = 0;
    bool horizontal = true;
    double value = 0.0;  ///< R(Ω) C(F) L(H) V(V) I(A); unused for Diode/Ground
    std::string name;    ///< "R1", "C1", "V1", "D1"... ("" for Ground)

    int pinBx() const { return horizontal ? x + 1 : x; }
    int pinBy() const { return horizontal ? y : y + 1; }
};

/// Logic gate and sequential-logic IC chips that live on the same schematic
/// grid as the analog parts.  Every chip occupies a 2x2 cell block
/// [x, x+2] x [y, y+2] with pins on the block edge vertices.
/// Combinational gates: inputs A = (x, y), B = (x, y+2), output Y =
/// (x+2, y+1); NOT has A = (x, y+1) and Y = (x+2, y+1).
/// Sequential ICs: SR latch (S/R on the left, Q/Qbar on the right), D latch
/// (D/EN), D flip-flop (D top-left, CLK middle-left), JK flip-flop
/// (J/CLK/K), T flip-flop (T/CLK); outputs Q = (x+2, y) and Qbar = (x+2, y+2).
/// The supply is implicit (internal VDD node driven by a hidden voltage
/// source of `vdd` volts, ground = circuit ground).
enum class GateKind { Not,  And,  Or,    Nand,   Nor,    Xor,  Xnor,
                      SrLatch, DLatch, DFlop, JKFlop, TFlop };

/// How a gate chip is modelled when generating the SPICE deck:
///  Ideal - voltage-controlled switches (Ron/Roff/Vth),
///  Cmos  - transistor-level CMOS (level-1 PMOS/NMOS, threshold Vto, Kp),
///  Bjt   - resistor-transistor logic (NPN Ebers-Moll + Rb/Rc, beta).
enum class GateModel { Ideal, Cmos, Bjt };

struct SchematicGate {
    int id = 0;
    GateKind kind = GateKind::And;
    GateModel model = GateModel::Cmos;
    int x = 0;  ///< upper-left corner of the 2x2-cell block
    int y = 0;
    double vdd = 5.0;    ///< supply voltage (V)
    double vth = 2.5;    ///< ideal model logic threshold (V)
    double ron = 10.0;   ///< ideal switch on resistance (Ω)
    double roff = 1e9;   ///< ideal switch off resistance (Ω)
    double vto = 0.8;    ///< CMOS threshold magnitude (V)
    double kp = 1e-2;    ///< CMOS transconductance parameter (A/V^2)
    double rBase = 10e3; ///< BJT base resistor (Ω)
    double rPull = 1e3;  ///< BJT collector pull-up resistor (Ω)
    double beta = 100.0; ///< BJT forward current gain
    std::string name;    ///< "U1", "U2"...

    bool sequential() const { return kind >= GateKind::SrLatch; }
    int inputCount() const {
        if (sequential()) return kind == GateKind::JKFlop ? 3 : 2;
        return kind == GateKind::Not ? 1 : 2;
    }
    int outputCount() const { return sequential() ? 2 : 1; }  ///< Y, or Q + Qbar
    int pinCount() const { return inputCount() + outputCount(); }
    /// Pin of the primary output (Y, or Q for sequential ICs).
    int mainOutPin() const { return pinCount() - outputCount(); }
    int pinX(int pin) const { return pin >= mainOutPin() ? x + 2 : x; }
    int pinY(int pin) const {
        if (pin >= mainOutPin()) {
            if (!sequential()) return y + 1;  // Y right-middle
            return pin == mainOutPin() ? y : y + 2;  // Q top-right, Qbar bottom-right
        }
        if (kind == GateKind::Not) return y + 1;
        switch (kind) {
        case GateKind::DFlop:
        case GateKind::JKFlop:
        case GateKind::TFlop:
            return pin == 0 ? y : (pin == 1 ? y + 1 : y + 2);  // clock middle-left
        default:
            return pin == 0 ? y : y + 2;
        }
    }
};

/// Axis-aligned wire between two grid vertices (normalised: x1<=x2, y1<=y2).
struct SchematicWire {
    int x1 = 0, y1 = 0, x2 = 0, y2 = 0;
};

/// A netlist element terminal attached to a schematic pin vertex (used to
/// estimate wire currents from terminal currents, including multi-terminal
/// devices and expanded gate subcircuits).  `terminal` follows the element's
/// terminal order A/B/C, same convention as ElementState::terminalCurrents.
struct SchematicPinRef {
    int element = -1;  ///< netlist element ordinal
    int terminal = 0;  ///< 0 = A, 1 = B, 2 = C
    int x = 0, y = 0;  ///< schematic vertex of the pin
    int node = 0;      ///< schematic node number
};

/// Netlist mapping of one gate chip: schematic node of every pin (inputs in
/// order, output last) and the range of generated netlist elements.
struct SchematicGateNet {
    std::vector<int> pinNodes;
    int elementBegin = 0;
    int elementCount = 0;
};

/// Generated SPICE deck plus maps from schematic items back to the netlist.
struct SchematicNetlist {
    bool ok = false;
    std::string error;
    std::string text;  ///< "* schematic" + element lines + ".tran dt stop" + ".end"
    int nodeCount = 0;
    int elementCount = 0;                 ///< total netlist elements (incl. gate internals)
    std::vector<std::string> nodeNames;   ///< [0] = "0", [1..N] = "n1"..
    std::vector<int> componentNodeA;      ///< node number per component (0 = ground)
    std::vector<int> componentNodeB;      ///< same as A for Ground
    std::vector<int> componentElement;    ///< netlist element ordinal per component, -1 for Ground
    std::vector<int> wireNode;            ///< node number per wire
    std::vector<SchematicPinRef> pins;    ///< every element terminal at a schematic pin
    std::vector<SchematicGateNet> gateNet;  ///< one per gate, in Schematic::gates() order
};

/// Editable schematic on a grid of kCols x kRows cells. Wires connect the grid
/// vertices they pass through; coincident pins are connected; components sit
/// between two nodes (they do not merge nodes). Every net that contains a
/// Ground symbol is node 0; other nets are numbered n1..nN deterministically.
class Schematic {
public:
    static constexpr int kCols = 20;  ///< grid x in 0..kCols
    static constexpr int kRows = 10;  ///< grid y in 0..kRows

    void clear();

    /// Add a component; returns its id, or -1 when out of bounds, the value
    /// is invalid (R/C/L must be > 0, V/I finite), or the edge/vertex is
    /// already occupied by an identical component or another ground.
    int addComponent(SchematicComponent::Kind kind, int x, int y, bool horizontal,
                     double value = 0.0);
    /// Add a gate chip whose 2x2 cell block has upper-left corner (x, y);
    /// returns its id, or -1 on bad position / overlap / wire through body.
    int addGate(GateKind kind, int x, int y, GateModel model = GateModel::Cmos);
    /// Add a wire between two distinct grid vertices on the same row or
    /// column; duplicate segments are rejected. Returns false on bad input.
    bool addWire(int x1, int y1, int x2, int y2);
    bool removeComponent(int id);
    bool removeGate(int id);
    bool removeWire(int index);

    bool moveComponent(int id, int x, int y);
    bool moveGate(int id, int x, int y);
    bool setComponentOrientation(int id, bool horizontal);
    bool setComponentValue(int id, double value);

    /// Gate editing: kind/model and individual parameters.  Every setter
    /// validates against the gate's model and returns false on bad values.
    bool setGateKind(int id, GateKind kind);
    bool setGateModel(int id, GateModel model);
    bool updateGate(const SchematicGate& updated);  ///< validate + assign atomically
    bool setGateVdd(int id, double value);
    bool setGateVth(int id, double value);
    bool setGateRon(int id, double value);
    bool setGateRoff(int id, double value);
    bool setGateVto(int id, double value);
    bool setGateKp(int id, double value);
    bool setGateRBase(int id, double value);
    bool setGateRPull(int id, double value);
    bool setGateBeta(int id, double value);

    const std::vector<SchematicComponent>& components() const { return components_; }
    const std::vector<SchematicGate>& gates() const { return gates_; }
    const std::vector<SchematicWire>& wires() const { return wires_; }
    int findComponent(int id) const;
    const SchematicComponent* component(int id) const;
    SchematicComponent* component(int id);
    int findGate(int id) const;
    const SchematicGate* gate(int id) const;
    SchematicGate* gate(int id);

    /// Build the transient deck for `.tran dt stop`. Fails (ok=false, error
    /// set) on missing ground, no elements, invalid dt/stop or bad values.
    SchematicNetlist toNetlist(double dt, double stop) const;

    static const char* kindName(SchematicComponent::Kind kind);
    static const char* kindUnit(SchematicComponent::Kind kind);
    /// Human-readable value with engineering prefix, e.g. "1kΩ", "1µF", "5V".
    static std::string formatValue(SchematicComponent::Kind kind, double value);
    static const char* gateKindName(GateKind kind);    ///< "与门" ...
    static const char* gateModelName(GateModel model); ///< "理想门" / "CMOS 级" / "BJT 级"
    static const char* gateModelTag(GateModel model);  ///< "理想" / "CMOS" / "BJT"
    static bool gateValid(const SchematicGate& gate);

private:
    bool placementValid(SchematicComponent::Kind kind, int x, int y, bool horizontal) const;
    bool edgeOccupied(SchematicComponent::Kind kind, int x, int y, bool horizontal,
                      int ignoreId) const;
    bool gatePlacementValid(int x, int y) const;
    bool gateBlockFree(int x, int y, int ignoreGateId) const;
    bool vertexInGateInterior(int x, int y) const;  ///< strictly inside a gate block
    bool gateMidpointOnWire(int cx, int cy) const;
    bool componentOverlapsGate(SchematicComponent::Kind kind, int x, int y,
                               bool horizontal) const;

    std::vector<SchematicComponent> components_;
    std::vector<SchematicGate> gates_;
    std::vector<SchematicWire> wires_;
    int nextId_ = 1;
    int counters_[6] = {0, 0, 0, 0, 0, 0};
    int gateCounter_ = 0;
};

/// Built-in RC low-pass demo: V1 5 V step -> R1 1 kΩ -> C1 1 µF to ground.
Schematic demoRcSchematic();

/// Built-in mixed-signal demos: pulse source -> NAND gate chip (model chosen
/// by the demo) -> RC load and an ideal NOT gate -> resistor load.
/// demoMixCount() == 2: 0 = CMOS NAND + ideal NOT, 1 = BJT (RTL) NAND + ideal NOT.
int demoMixCount();
Schematic demoMixSchematic(int index);

/// Built-in mixed-signal demo with a sequential IC: D and CLK sources ->
/// D flip-flop chip -> resistor loads on Q/Qbar plus an RC low-pass fed by Q.
/// Tune V1 (D) and V2 (CLK) between 0/5 V in the live page to clock the FF.
Schematic demoSeqSchematic();

/// One unit wire segment with an estimated current for flow animation.
struct SchematicWireCurrent {
    int x1 = 0, y1 = 0, x2 = 0, y2 = 0;  ///< unit segment, direction +x or +y
    double current = 0.0;                ///< A, positive from (x1,y1) to (x2,y2)
};

/// Estimate currents on unit wire segments from solved element currents
/// (elementCurrents in netlist element order, matching componentElement).
/// For each net's wire graph a spanning tree is used and KCL subtree sums
/// give the flow; cycle edges and components with non-zero residual (e.g.
/// separate ground islands) are omitted. Pins must belong to the schematic
/// passed with the matching netlist. Two-terminal elements only.
std::vector<SchematicWireCurrent> schematicWireCurrents(
    const Schematic& s, const SchematicNetlist& nl,
    const std::vector<double>& elementCurrents);

/// Same wire-flow estimate from full per-element terminal currents in netlist
/// order (out[k] = current entering terminal k = A/B/C).  Required for gate
/// chips (expanded subcircuits) and other multi-terminal devices.
std::vector<SchematicWireCurrent> schematicWireCurrents(
    const Schematic& s, const SchematicNetlist& nl,
    const std::vector<std::array<double, 3>>& elementTerminalCurrents);

} // namespace gui
} // namespace cao2
#endif
