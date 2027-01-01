/** @file src/digital_schematic.hpp
 *  @brief Editable digital logic schematic model (KiCad-style symbols on a
 *         grid) with connectivity extraction and simulator build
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
#ifndef CAO2_GUI_DIGITAL_SCHEMATIC_HPP_
#define CAO2_GUI_DIGITAL_SCHEMATIC_HPP_

#include <string>
#include <vector>

#include "cao2/digital/simulator.hpp"

namespace cao2 {
namespace gui {

/// One symbol pin on a grid vertex (absolute grid coordinates).
struct DigitalPin {
    int x = 0;
    int y = 0;
    std::string name;
};

/// A digital symbol placed on the grid. `x,y` is the anchor vertex: the pin
/// itself for Switch/Clock/Led, the body centre for gates and the D flip-flop.
/// `rot` turns the symbol clockwise in 90-degree steps.
struct DigitalComponent {
    enum class Kind { Switch, Clock, And, Or, Not, Nand, Nor, Xor, Xnor, DFlipFlop, Led };
    int id = 0;
    Kind kind = Kind::Switch;
    int x = 0;
    int y = 0;
    int rot = 0;
    int state = 0;       ///< Switch level (0/1)
    int halfPeriod = 2;  ///< Clock ticks per half period
    std::string name;    ///< reference such as "SW1", "AND1", "DFF1"

    int pinCount() const;
    DigitalPin pin(int index) const;
    /// Unrotated pin offsets on the grid (pin A at index 0 for gates).
    static int basePinCount(Kind kind);
    static void basePinOffset(Kind kind, int index, int& dx, int& dy);
    static const char* basePinName(Kind kind, int index);
};

/// Axis-aligned wire between two grid vertices (normalised: x1<=x2, y1<=y2).
struct DigitalWire {
    int x1 = 0, y1 = 0, x2 = 0, y2 = 0;
};

/// Connectivity result: every pin and wire belongs to a net. Following
/// KiCad semantics, two wires crossing in the interior of both do NOT connect;
/// a wire endpoint touching another wire (T junction) or a pin does.
struct DigitalNetlist {
    bool ok = false;
    std::string error;
    int netCount = 0;
    std::vector<std::vector<int>> pinNet;  ///< [component index][pin] -> net
    std::vector<int> wireNet;              ///< [wire index] -> net (-1 when bad)

    int pinNetOf(int componentIndex, int pin) const;
};

/// Simulator built from a schematic: netlist plus a ready (reset + settled)
/// DigitalSim and the component -> simulator element mapping.
struct DigitalBuild {
    bool ok = false;
    std::string error;
    DigitalNetlist nets;
    cao2::digital::DigitalSim sim;
    std::vector<int> componentSim;  ///< [component index] -> sim element index, -1 none
};

/// Editable digital schematic on a (kCols x kRows) grid of cells.
class DigitalSchematic {
public:
    static constexpr int kCols = 20;
    static constexpr int kRows = 10;

    void clear();

    /// Place a symbol with its anchor on vertex (x,y). Rejects pins outside
    /// the grid or another component on the same anchor vertex. Returns the
    /// new component id, or -1.
    int addComponent(DigitalComponent::Kind kind, int x, int y, int rot = 0);
    /// Add a horizontal or vertical wire; duplicates and segments already
    /// covered by an existing collinear wire are rejected.
    bool addWire(int x1, int y1, int x2, int y2);
    bool removeComponent(int id);
    bool removeWire(int index);

    bool moveComponent(int id, int x, int y);
    bool setComponentRotation(int id, int rot);
    bool toggleSwitch(int id);
    bool setSwitchState(int id, int state);
    bool setClockHalfPeriod(int id, int ticks);

    const std::vector<DigitalComponent>& components() const { return components_; }
    const std::vector<DigitalWire>& wires() const { return wires_; }
    int findComponent(int id) const;
    const DigitalComponent* component(int id) const;
    DigitalComponent* component(int id);

    /// True when a symbol of `kind` can be placed at (x,y) with rotation rot
    /// (pins inside the grid and no other component on the same anchor).
    bool canPlace(DigitalComponent::Kind kind, int x, int y, int rot = 0) const;
    /// Extract nets (connectivity rules described at DigitalNetlist). Fails
    /// when the schematic has no components.
    DigitalNetlist buildNets() const;
    /// Extract nets, build the DigitalSim, reset and settle it.
    DigitalBuild build() const;

    /// Palette label ("与门 AND", "D 触发器 DFF", ...).
    static const char* kindName(DigitalComponent::Kind kind);
    /// Palette group ("输入", "逻辑门", "时序", "输出").
    static const char* kindGroup(DigitalComponent::Kind kind);
    /// Reference prefix ("SW", "CLK", "AND", ...).
    static const char* kindPrefix(DigitalComponent::Kind kind);

private:
    bool pinsInBounds(DigitalComponent::Kind kind, int x, int y, int rot) const;
    bool anchorFree(int x, int y, int ignoreId) const;

    std::vector<DigitalComponent> components_;
    std::vector<DigitalWire> wires_;
    int nextId_ = 1;
    int counters_[11] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
};

/// Built-in demo circuits (index 0 = half adder, 1 = D flip-flop divider).
int digitalDemoCount();
const char* digitalDemoName(int index);
DigitalSchematic digitalDemo(int index);

} // namespace gui
} // namespace cao2
#endif
