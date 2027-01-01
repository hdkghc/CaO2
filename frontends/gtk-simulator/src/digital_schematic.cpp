/** @file src/digital_schematic.cpp
 *  @brief Editable digital logic schematic model (grid symbols, wires,
 *         KiCad-style connectivity extraction, simulator build)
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
#include "digital_schematic.hpp"

#include <algorithm>
#include <map>
#include <utility>

namespace cao2 {
namespace gui {

using cao2::digital::DigitalSim;
using cao2::digital::LogicDevice;
using cao2::digital::LogicElementSpec;
using Kind = DigitalComponent::Kind;

namespace {

int normRot(int rot) {
    rot %= 4;
    if (rot < 0) rot += 4;
    return rot;
}

bool pointOnWire(int px, int py, const DigitalWire& w) {
    if (w.y1 == w.y2) return py == w.y1 && px >= w.x1 && px <= w.x2;
    return px == w.x1 && py >= w.y1 && py <= w.y2;
}

bool endpointOnWire(const DigitalWire& a, const DigitalWire& b) {
    return pointOnWire(a.x1, a.y1, b) || pointOnWire(a.x2, a.y2, b);
}

struct Dsu {
    std::vector<int> parent;
    explicit Dsu(int n) : parent(static_cast<std::size_t>(n > 0 ? n : 0)) {
        for (int i = 0; i < n; ++i) parent[static_cast<std::size_t>(i)] = i;
    }
    int find(int x) {
        while (parent[static_cast<std::size_t>(x)] != x) {
            parent[static_cast<std::size_t>(x)] =
                parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
            x = parent[static_cast<std::size_t>(x)];
        }
        return x;
    }
    void unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a != b) parent[static_cast<std::size_t>(a)] = b;
    }
};

const char* kKindName[] = {"开关 SW",    "时钟 CLK",  "与门 AND",   "或门 OR",
                           "非门 NOT",   "与非门 NAND", "或非门 NOR", "异或门 XOR",
                           "同或门 XNOR", "D 触发器 DFF", "LED 指示灯"};
const char* kKindPrefix[] = {"SW",  "CLK", "AND", "OR",   "NOT", "NAND",
                             "NOR", "XOR", "XNOR", "DFF", "LED"};
const char* kKindGroup[] = {"输入", "输入", "逻辑门", "逻辑门", "逻辑门", "逻辑门",
                            "逻辑门", "逻辑门", "逻辑门", "时序", "输出"};

} // namespace

// ============================================================================
// DigitalComponent pin geometry
// ============================================================================

int DigitalComponent::basePinCount(Kind kind) {
    switch (kind) {
    case Kind::Switch:
    case Kind::Clock:
    case Kind::Led:
        return 1;
    case Kind::Not:
        return 2;
    case Kind::And:
    case Kind::Or:
    case Kind::Nand:
    case Kind::Nor:
    case Kind::Xor:
    case Kind::Xnor:
        return 3;
    case Kind::DFlipFlop:
        return 4;
    }
    return 0;
}

void DigitalComponent::basePinOffset(Kind kind, int index, int& dx, int& dy) {
    dx = 0;
    dy = 0;
    switch (kind) {
    case Kind::Switch:
    case Kind::Clock:
    case Kind::Led:
        dx = 0;
        dy = 0;
        return;
    case Kind::Not:
        if (index == 0) {
            dx = -1;
            dy = 0;
        } else {
            dx = 1;
            dy = 0;
        }
        return;
    case Kind::And:
    case Kind::Or:
    case Kind::Nand:
    case Kind::Nor:
    case Kind::Xor:
    case Kind::Xnor:
        if (index == 0) {
            dx = -1;
            dy = -1;
        } else if (index == 1) {
            dx = -1;
            dy = 1;
        } else {
            dx = 1;
            dy = 0;
        }
        return;
    case Kind::DFlipFlop:
        if (index == 0) {
            dx = -1;
            dy = -1;
        } else if (index == 1) {
            dx = -1;
            dy = 1;
        } else if (index == 2) {
            dx = 1;
            dy = -1;
        } else {
            dx = 1;
            dy = 1;
        }
        return;
    }
}

const char* DigitalComponent::basePinName(Kind kind, int index) {
    switch (kind) {
    case Kind::Switch:
    case Kind::Clock:
        return "Y";
    case Kind::Led:
        return "IN";
    case Kind::Not:
        return index == 0 ? "A" : "Y";
    case Kind::And:
    case Kind::Or:
    case Kind::Nand:
    case Kind::Nor:
    case Kind::Xor:
    case Kind::Xnor:
        if (index == 0) return "A";
        if (index == 1) return "B";
        return "Y";
    case Kind::DFlipFlop:
        if (index == 0) return "D";
        if (index == 1) return "CLK";
        if (index == 2) return "Q";
        return "~Q";
    }
    return "";
}

int DigitalComponent::pinCount() const { return basePinCount(kind); }

DigitalPin DigitalComponent::pin(int index) const {
    DigitalPin p;
    int dx = 0, dy = 0;
    basePinOffset(kind, index, dx, dy);
    const int r = normRot(rot);
    for (int k = 0; k < r; ++k) {
        const int nx = -dy;
        const int ny = dx;
        dx = nx;
        dy = ny;
    }
    p.x = x + dx;
    p.y = y + dy;
    p.name = basePinName(kind, index);
    return p;
}

// ============================================================================
// Netlist helpers
// ============================================================================

int DigitalNetlist::pinNetOf(int componentIndex, int pin) const {
    if (componentIndex < 0 || componentIndex >= static_cast<int>(pinNet.size())) return -1;
    const std::vector<int>& p = pinNet[static_cast<std::size_t>(componentIndex)];
    if (pin < 0 || pin >= static_cast<int>(p.size())) return -1;
    return p[static_cast<std::size_t>(pin)];
}

// ============================================================================
// DigitalSchematic
// ============================================================================

void DigitalSchematic::clear() {
    components_.clear();
    wires_.clear();
    nextId_ = 1;
    for (int& c : counters_) c = 0;
}

bool DigitalSchematic::pinsInBounds(Kind kind, int x, int y, int rot) const {
    if (x < 1 || x > kCols - 1 || y < 1 || y > kRows - 1) return false;
    DigitalComponent c;
    c.kind = kind;
    c.x = x;
    c.y = y;
    c.rot = normRot(rot);
    for (int i = 0; i < c.pinCount(); ++i) {
        const DigitalPin p = c.pin(i);
        if (p.x < 0 || p.x > kCols || p.y < 0 || p.y > kRows) return false;
    }
    return true;
}

bool DigitalSchematic::anchorFree(int x, int y, int ignoreId) const {
    for (const DigitalComponent& c : components_) {
        if (c.id != ignoreId && c.x == x && c.y == y) return false;
    }
    return true;
}

bool DigitalSchematic::canPlace(Kind kind, int x, int y, int rot) const {
    rot = normRot(rot);
    return pinsInBounds(kind, x, y, rot) && anchorFree(x, y, -1);
}

int DigitalSchematic::addComponent(Kind kind, int x, int y, int rot) {
    rot = normRot(rot);
    if (!pinsInBounds(kind, x, y, rot)) return -1;
    if (!anchorFree(x, y, -1)) return -1;
    DigitalComponent c;
    c.id = nextId_++;
    c.kind = kind;
    c.x = x;
    c.y = y;
    c.rot = rot;
    c.state = 0;
    c.halfPeriod = 2;
    const int ki = static_cast<int>(kind);
    c.name = std::string(kindPrefix(kind)) + std::to_string(++counters_[ki]);
    components_.push_back(c);
    return c.id;
}

bool DigitalSchematic::addWire(int x1, int y1, int x2, int y2) {
    if (x1 < 0 || x1 > kCols || x2 < 0 || x2 > kCols) return false;
    if (y1 < 0 || y1 > kRows || y2 < 0 || y2 > kRows) return false;
    if (x1 == x2 && y1 == y2) return false;
    const bool horizontal = (y1 == y2);
    if (!horizontal && x1 != x2) return false;
    if (horizontal) {
        if (x1 > x2) std::swap(x1, x2);
    } else {
        if (y1 > y2) std::swap(y1, y2);
    }
    for (const DigitalWire& w : wires_) {
        if (horizontal) {
            if (w.y1 == w.y2 && w.y1 == y1 && x1 >= w.x1 && x2 <= w.x2) return false;
        } else {
            if (w.x1 == w.x2 && w.x1 == x1 && y1 >= w.y1 && y2 <= w.y2) return false;
        }
    }
    DigitalWire w;
    w.x1 = x1;
    w.y1 = y1;
    w.x2 = x2;
    w.y2 = y2;
    wires_.push_back(w);
    return true;
}

bool DigitalSchematic::removeComponent(int id) {
    const int idx = findComponent(id);
    if (idx < 0) return false;
    components_.erase(components_.begin() + idx);
    return true;
}

bool DigitalSchematic::removeWire(int index) {
    if (index < 0 || index >= static_cast<int>(wires_.size())) return false;
    wires_.erase(wires_.begin() + index);
    return true;
}

bool DigitalSchematic::moveComponent(int id, int x, int y) {
    const int idx = findComponent(id);
    if (idx < 0) return false;
    DigitalComponent& c = components_[static_cast<std::size_t>(idx)];
    if (!pinsInBounds(c.kind, x, y, c.rot)) return false;
    if (!anchorFree(x, y, id)) return false;
    c.x = x;
    c.y = y;
    return true;
}

bool DigitalSchematic::setComponentRotation(int id, int rot) {
    const int idx = findComponent(id);
    if (idx < 0) return false;
    DigitalComponent& c = components_[static_cast<std::size_t>(idx)];
    rot = normRot(rot);
    if (!pinsInBounds(c.kind, c.x, c.y, rot)) return false;
    c.rot = rot;
    return true;
}

bool DigitalSchematic::toggleSwitch(int id) {
    const int idx = findComponent(id);
    if (idx < 0) return false;
    DigitalComponent& c = components_[static_cast<std::size_t>(idx)];
    if (c.kind != Kind::Switch) return false;
    c.state = c.state ? 0 : 1;
    return true;
}

bool DigitalSchematic::setSwitchState(int id, int state) {
    if (state != 0 && state != 1) return false;
    const int idx = findComponent(id);
    if (idx < 0) return false;
    DigitalComponent& c = components_[static_cast<std::size_t>(idx)];
    if (c.kind != Kind::Switch) return false;
    c.state = state;
    return true;
}

bool DigitalSchematic::setClockHalfPeriod(int id, int ticks) {
    if (ticks < 1) return false;
    const int idx = findComponent(id);
    if (idx < 0) return false;
    DigitalComponent& c = components_[static_cast<std::size_t>(idx)];
    if (c.kind != Kind::Clock) return false;
    c.halfPeriod = ticks;
    return true;
}

int DigitalSchematic::findComponent(int id) const {
    for (int i = 0; i < static_cast<int>(components_.size()); ++i) {
        if (components_[static_cast<std::size_t>(i)].id == id) return i;
    }
    return -1;
}

const DigitalComponent* DigitalSchematic::component(int id) const {
    const int idx = findComponent(id);
    if (idx < 0) return nullptr;
    return &components_[static_cast<std::size_t>(idx)];
}

DigitalComponent* DigitalSchematic::component(int id) {
    const int idx = findComponent(id);
    if (idx < 0) return nullptr;
    return &components_[static_cast<std::size_t>(idx)];
}

DigitalNetlist DigitalSchematic::buildNets() const {
    DigitalNetlist out;
    const int W = static_cast<int>(wires_.size());

    struct PinRef {
        int comp;
        int pin;
        int x;
        int y;
    };
    std::vector<PinRef> pins;
    std::vector<int> pinBase(components_.size() + 1, 0);
    for (int ci = 0; ci < static_cast<int>(components_.size()); ++ci) {
        pinBase[static_cast<std::size_t>(ci)] = static_cast<int>(pins.size());
        const DigitalComponent& c = components_[static_cast<std::size_t>(ci)];
        for (int pi = 0; pi < c.pinCount(); ++pi) {
            const DigitalPin p = c.pin(pi);
            pins.push_back(PinRef{ci, pi, p.x, p.y});
        }
    }
    pinBase[components_.size()] = static_cast<int>(pins.size());
    const int P = static_cast<int>(pins.size());

    out.netCount = 0;
    out.pinNet.assign(components_.size(), {});
    for (int ci = 0; ci < static_cast<int>(components_.size()); ++ci) {
        const DigitalComponent& c = components_[static_cast<std::size_t>(ci)];
        out.pinNet[static_cast<std::size_t>(ci)].assign(
            static_cast<std::size_t>(c.pinCount()), -1);
    }
    out.wireNet.assign(static_cast<std::size_t>(W), -1);

    if (components_.empty()) {
        out.ok = false;
        out.error = "电路为空：从左侧元件库选择符号，在画布上点击放置";
        return out;
    }

    Dsu dsu(W + P);
    // wire-wire: an endpoint of one wire touching the other wire connects them
    for (int i = 0; i < W; ++i) {
        for (int j = i + 1; j < W; ++j) {
            const DigitalWire& a = wires_[static_cast<std::size_t>(i)];
            const DigitalWire& b = wires_[static_cast<std::size_t>(j)];
            if (endpointOnWire(a, b) || endpointOnWire(b, a)) dsu.unite(i, j);
        }
    }
    // pin-wire: a pin on a wire (endpoint or interior) connects to it
    for (int k = 0; k < P; ++k) {
        const PinRef& pr = pins[static_cast<std::size_t>(k)];
        for (int w = 0; w < W; ++w) {
            if (pointOnWire(pr.x, pr.y, wires_[static_cast<std::size_t>(w)]))
                dsu.unite(W + k, w);
        }
    }
    // pin-pin: coincident pins connect directly
    for (int k = 0; k < P; ++k) {
        for (int l = k + 1; l < P; ++l) {
            const PinRef& a = pins[static_cast<std::size_t>(k)];
            const PinRef& b = pins[static_cast<std::size_t>(l)];
            if (a.x == b.x && a.y == b.y) dsu.unite(W + k, W + l);
        }
    }

    auto vertexKey = [](int x, int y) { return y * (DigitalSchematic::kCols + 1) + x; };
    std::map<int, int> rootMin;
    for (int w = 0; w < W; ++w) {
        const DigitalWire& wr = wires_[static_cast<std::size_t>(w)];
        const int root = dsu.find(w);
        const int key = vertexKey(wr.x1, wr.y1);
        auto it = rootMin.find(root);
        if (it == rootMin.end() || key < it->second) rootMin[root] = key;
    }
    for (int k = 0; k < P; ++k) {
        const PinRef& pr = pins[static_cast<std::size_t>(k)];
        const int root = dsu.find(W + k);
        const int key = vertexKey(pr.x, pr.y);
        auto it = rootMin.find(root);
        if (it == rootMin.end() || key < it->second) rootMin[root] = key;
    }
    std::vector<std::pair<int, int>> ordered;  // (min vertex key, root)
    ordered.reserve(rootMin.size());
    for (const auto& kv : rootMin) ordered.push_back({kv.second, kv.first});
    std::sort(ordered.begin(), ordered.end());
    std::map<int, int> rootNet;
    for (int i = 0; i < static_cast<int>(ordered.size()); ++i)
        rootNet[ordered[static_cast<std::size_t>(i)].second] = i;
    out.netCount = static_cast<int>(ordered.size());
    for (int w = 0; w < W; ++w)
        out.wireNet[static_cast<std::size_t>(w)] = rootNet[dsu.find(w)];
    for (int k = 0; k < P; ++k) {
        const PinRef& pr = pins[static_cast<std::size_t>(k)];
        out.pinNet[static_cast<std::size_t>(pr.comp)][static_cast<std::size_t>(pr.pin)] =
            rootNet[dsu.find(W + k)];
    }
    out.ok = true;
    out.error.clear();
    return out;
}

DigitalBuild DigitalSchematic::build() const {
    DigitalBuild b;
    b.nets = buildNets();
    b.componentSim.assign(components_.size(), -1);
    if (!b.nets.ok) {
        b.error = b.nets.error;
        return b;
    }
    b.sim = DigitalSim(b.nets.netCount);
    for (int ci = 0; ci < static_cast<int>(components_.size()); ++ci) {
        const DigitalComponent& c = components_[static_cast<std::size_t>(ci)];
        const std::vector<int>& pn = b.nets.pinNet[static_cast<std::size_t>(ci)];
        LogicElementSpec spec;
        switch (c.kind) {
        case DigitalComponent::Kind::Switch:
            spec.device = LogicDevice::Switch;
            spec.outputs = {pn[0]};
            spec.initial = c.state;
            break;
        case DigitalComponent::Kind::Clock:
            spec.device = LogicDevice::Clock;
            spec.outputs = {pn[0]};
            spec.halfPeriod = c.halfPeriod;
            break;
        case DigitalComponent::Kind::Not:
            spec.device = LogicDevice::Not;
            spec.inputs = {pn[0]};
            spec.outputs = {pn[1]};
            break;
        case DigitalComponent::Kind::And:
        case DigitalComponent::Kind::Or:
        case DigitalComponent::Kind::Nand:
        case DigitalComponent::Kind::Nor:
        case DigitalComponent::Kind::Xor:
        case DigitalComponent::Kind::Xnor: {
            LogicDevice dev = LogicDevice::And;
            if (c.kind == DigitalComponent::Kind::Or) dev = LogicDevice::Or;
            if (c.kind == DigitalComponent::Kind::Nand) dev = LogicDevice::Nand;
            if (c.kind == DigitalComponent::Kind::Nor) dev = LogicDevice::Nor;
            if (c.kind == DigitalComponent::Kind::Xor) dev = LogicDevice::Xor;
            if (c.kind == DigitalComponent::Kind::Xnor) dev = LogicDevice::Xnor;
            spec.device = dev;
            spec.inputs = {pn[0], pn[1]};
            spec.outputs = {pn[2]};
            break;
        }
        case DigitalComponent::Kind::DFlipFlop:
            spec.device = LogicDevice::DFlipFlop;
            spec.inputs = {pn[0], pn[1]};
            spec.outputs = {pn[2], pn[3]};
            break;
        case DigitalComponent::Kind::Led:
            spec.device = LogicDevice::Led;
            spec.inputs = {pn[0]};
            break;
        }
        const int idx = b.sim.addElement(spec);
        if (idx < 0) {
            b.ok = false;
            b.error = "元件 " + c.name + " 无法加入仿真";
            return b;
        }
        b.componentSim[static_cast<std::size_t>(ci)] = idx;
    }
    b.sim.reset();
    b.ok = true;
    b.error.clear();
    return b;
}

const char* DigitalSchematic::kindName(Kind kind) {
    return kKindName[static_cast<int>(kind)];
}

const char* DigitalSchematic::kindGroup(Kind kind) {
    return kKindGroup[static_cast<int>(kind)];
}

const char* DigitalSchematic::kindPrefix(Kind kind) {
    return kKindPrefix[static_cast<int>(kind)];
}

// ============================================================================
// Demos
// ============================================================================

namespace {

DigitalSchematic demoHalfAdder() {
    DigitalSchematic s;
    using K = DigitalComponent::Kind;
    s.addComponent(K::Switch, 3, 2, 0);   // SW1 -> XOR A, AND A
    s.addComponent(K::Switch, 3, 8, 0);   // SW2 -> XOR B, AND B
    s.addComponent(K::Xor, 11, 3, 0);     // inputs (10,2)/(10,4), out (12,3)
    s.addComponent(K::And, 11, 7, 0);     // inputs (10,6)/(10,8), out (12,7)
    s.addComponent(K::Led, 17, 3, 0);     // sum
    s.addComponent(K::Led, 17, 7, 0);     // carry
    s.addWire(3, 2, 10, 2);
    s.addWire(5, 2, 5, 6);
    s.addWire(5, 6, 10, 6);
    s.addWire(3, 8, 10, 8);
    s.addWire(7, 4, 7, 8);
    s.addWire(7, 4, 10, 4);
    s.addWire(12, 3, 17, 3);
    s.addWire(12, 7, 17, 7);
    return s;
}

DigitalSchematic demoDffDivider() {
    DigitalSchematic s;
    using K = DigitalComponent::Kind;
    s.addComponent(K::Clock, 4, 5, 0);     // CLK1 -> CLK
    s.addComponent(K::DFlipFlop, 10, 4, 0); // D(9,3) CLK(9,5) Q(11,3) ~Q(11,5)
    s.addComponent(K::Led, 16, 3, 0);      // Q -> LED1
    s.addWire(4, 5, 9, 5);
    s.addWire(11, 5, 13, 5);
    s.addWire(13, 5, 13, 8);
    s.addWire(13, 8, 7, 8);
    s.addWire(7, 8, 7, 3);
    s.addWire(7, 3, 9, 3);
    s.addWire(11, 3, 16, 3);
    return s;
}

} // namespace

int digitalDemoCount() { return 2; }

const char* digitalDemoName(int index) {
    if (index == 0) return "半加器（XOR + AND）";
    if (index == 1) return "D 触发器二分频";
    return "";
}

DigitalSchematic digitalDemo(int index) {
    if (index == 1) return demoDffDivider();
    return demoHalfAdder();
}

} // namespace gui
} // namespace cao2
