/** @file src/simulator.cpp
 *  @brief Component-level digital circuit simulator (three-valued logic,
 *         event-driven gates, flip-flops and a tick-driven clock)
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
#include "cao2/digital/simulator.hpp"

#include <algorithm>
#include <climits>

namespace cao2 {
namespace digital {

namespace {

int norm3(int v) { return v > 0 ? 1 : (v < 0 ? -1 : 0); }

int invert3(int v) { return v < 0 ? -1 : 1 - v; }

int and3(const std::vector<int>& inputs) {
    if (inputs.empty()) return -1;
    int r = 1;
    for (int raw : inputs) {
        const int v = norm3(raw);
        if (v == 0) return 0;  // 0-dominance, even with unknown inputs
        if (v < 0) r = -1;
    }
    return r;
}

int or3(const std::vector<int>& inputs) {
    if (inputs.empty()) return -1;
    int r = 0;
    for (int raw : inputs) {
        const int v = norm3(raw);
        if (v == 1) return 1;  // 1-dominance, even with unknown inputs
        if (v < 0) r = -1;
    }
    return r;
}

int xor3(const std::vector<int>& inputs) {
    if (inputs.empty()) return -1;
    int r = 0;
    for (int raw : inputs) {
        const int v = norm3(raw);
        if (v < 0) return -1;
        r ^= v;
    }
    return r;
}

} // namespace

bool isLogicGate(LogicDevice device) {
    switch (device) {
    case LogicDevice::Not:
    case LogicDevice::And:
    case LogicDevice::Or:
    case LogicDevice::Nand:
    case LogicDevice::Nor:
    case LogicDevice::Xor:
    case LogicDevice::Xnor:
        return true;
    default:
        return false;
    }
}

int evalLogicDevice(LogicDevice device, const std::vector<int>& inputs) {
    switch (device) {
    case LogicDevice::Not:
        return inputs.empty() ? -1 : invert3(norm3(inputs[0]));
    case LogicDevice::And:
        return and3(inputs);
    case LogicDevice::Nand:
        return invert3(and3(inputs));
    case LogicDevice::Or:
        return or3(inputs);
    case LogicDevice::Nor:
        return invert3(or3(inputs));
    case LogicDevice::Xor:
        return xor3(inputs);
    case LogicDevice::Xnor:
        return invert3(xor3(inputs));
    default:
        return -1;
    }
}

DigitalSim::DigitalSim(int netCount)
    : netValues_(netCount > 0 ? static_cast<std::size_t>(netCount) : 0, -1) {}

int DigitalSim::addNet() {
    netValues_.push_back(-1);
    return static_cast<int>(netValues_.size()) - 1;
}

int DigitalSim::addElement(const LogicElementSpec& spec) {
    const int n = netCount();
    for (int in : spec.inputs)
        if (in < 0 || in >= n) return -1;
    for (int out : spec.outputs)
        if (out < 0 || out >= n) return -1;
    switch (spec.device) {
    case LogicDevice::Switch:
        if (spec.inputs.size() != 0 || spec.outputs.size() != 1) return -1;
        if (spec.initial != 0 && spec.initial != 1) return -1;
        break;
    case LogicDevice::Clock:
        if (spec.inputs.size() != 0 || spec.outputs.size() != 1) return -1;
        if (spec.halfPeriod < 1) return -1;
        break;
    case LogicDevice::Not:
        if (spec.inputs.size() != 1 || spec.outputs.size() != 1) return -1;
        if (spec.delay < 1) return -1;
        break;
    case LogicDevice::And:
    case LogicDevice::Or:
    case LogicDevice::Nand:
    case LogicDevice::Nor:
    case LogicDevice::Xor:
    case LogicDevice::Xnor:
        if (spec.inputs.size() < 2 || spec.outputs.size() != 1) return -1;
        if (spec.delay < 1) return -1;
        break;
    case LogicDevice::DFlipFlop:
        if (spec.inputs.size() != 2 || spec.outputs.size() != 2) return -1;
        if (spec.delay < 1) return -1;
        break;
    case LogicDevice::Led:
        if (spec.inputs.size() != 1 || spec.outputs.size() != 0) return -1;
        break;
    }
    Element el;
    el.spec = spec;
    elements_.push_back(el);
    return static_cast<int>(elements_.size()) - 1;
}

const LogicElementSpec& DigitalSim::element(int index) const {
    static const LogicElementSpec kEmpty;
    if (index < 0 || index >= static_cast<int>(elements_.size())) return kEmpty;
    return elements_[static_cast<std::size_t>(index)].spec;
}

bool DigitalSim::setSource(int elementIndex, int value) {
    if (elementIndex < 0 || elementIndex >= static_cast<int>(elements_.size())) return false;
    Element& el = elements_[static_cast<std::size_t>(elementIndex)];
    if (el.spec.device != LogicDevice::Switch) return false;
    if (value != 0 && value != 1) return false;
    if (el.level == value) return true;
    el.level = value;
    schedule(el.spec.outputs[0], value, time_);
    return true;
}

bool DigitalSim::setClockHalfPeriod(int elementIndex, int ticks) {
    if (elementIndex < 0 || elementIndex >= static_cast<int>(elements_.size())) return false;
    Element& el = elements_[static_cast<std::size_t>(elementIndex)];
    if (el.spec.device != LogicDevice::Clock || ticks < 1) return false;
    el.spec.halfPeriod = ticks;
    return true;
}

void DigitalSim::reset() {
    time_ = 0;
    seq_ = 0;
    events_.clear();
    std::fill(netValues_.begin(), netValues_.end(), -1);
    for (Element& el : elements_) {
        el.outValue = -1;
        switch (el.spec.device) {
        case LogicDevice::Switch:
            el.level = el.spec.initial ? 1 : 0;
            schedule(el.spec.outputs[0], el.level, 0);
            break;
        case LogicDevice::Clock:
            el.level = 0;
            schedule(el.spec.outputs[0], 0, 0);
            break;
        case LogicDevice::DFlipFlop:
            el.q = 0;
            schedule(el.spec.outputs[0], 0, 0);
            schedule(el.spec.outputs[1], 1, 0);
            break;
        default:
            break;  // gates start unknown; LEDs are passive
        }
    }
    settle();
}

void DigitalSim::tick() {
    ++time_;
    for (Element& el : elements_) {
        if (el.spec.device != LogicDevice::Clock) continue;
        const int hp = el.spec.halfPeriod > 0 ? el.spec.halfPeriod : 1;
        const int newLevel = ((time_ / hp) & 1) ? 1 : 0;
        if (newLevel != el.level) {
            el.level = newLevel;
            schedule(el.spec.outputs[0], newLevel, time_);
        }
    }
    Event ev;
    while (popDue(time_, ev)) applyEvent(ev);
}

bool DigitalSim::settle(int maxEvents) {
    int processed = 0;
    Event ev;
    while (processed < maxEvents && popDue(INT_MAX, ev)) {
        applyEvent(ev);
        ++processed;
    }
    return !hasPendingEvents();
}

int DigitalSim::netValue(int net) const {
    if (net < 0 || net >= netCount()) return -1;
    return netValues_[static_cast<std::size_t>(net)];
}

void DigitalSim::schedule(int net, int value, int time) {
    if (net < 0 || net >= netCount()) return;
    Event e;
    e.time = time;
    e.net = net;
    e.value = value;
    e.seq = seq_++;
    events_.push_back(e);
}

bool DigitalSim::popDue(int maxTime, Event& out) {
    int best = -1;
    for (int i = 0; i < static_cast<int>(events_.size()); ++i) {
        const Event& e = events_[static_cast<std::size_t>(i)];
        if (e.time > maxTime) continue;
        if (best < 0) {
            best = i;
            continue;
        }
        const Event& b = events_[static_cast<std::size_t>(best)];
        if (e.time < b.time || (e.time == b.time && e.seq < b.seq)) best = i;
    }
    if (best < 0) return false;
    out = events_[static_cast<std::size_t>(best)];
    events_.erase(events_.begin() + best);
    return true;
}

void DigitalSim::applyEvent(const Event& e) {
    if (e.net < 0 || e.net >= netCount()) return;
    const int old = netValues_[static_cast<std::size_t>(e.net)];
    if (old == e.value) return;
    netValues_[static_cast<std::size_t>(e.net)] = e.value;
    notifyNet(e.net, e.time, old, e.value);
}

int DigitalSim::computeGate(const Element& e) const {
    std::vector<int> vals;
    vals.reserve(e.spec.inputs.size());
    for (int in : e.spec.inputs) vals.push_back(netValue(in));
    return evalLogicDevice(e.spec.device, vals);
}

void DigitalSim::notifyNet(int net, int time, int oldValue, int newValue) {
    // Iterate over a copy of the indices; elements_ is not modified here.
    for (std::size_t i = 0; i < elements_.size(); ++i) {
        Element& el = elements_[i];
        if (isLogicGate(el.spec.device)) {
            bool fanin = false;
            for (int in : el.spec.inputs) {
                if (in == net) {
                    fanin = true;
                    break;
                }
            }
            if (!fanin) continue;
            const int out = computeGate(el);
            if (out != el.outValue) {
                el.outValue = out;
                schedule(el.spec.outputs[0], out, time + el.spec.delay);
            }
        } else if (el.spec.device == LogicDevice::DFlipFlop) {
            if (el.spec.inputs[1] != net) continue;
            if (!(oldValue == 0 && newValue == 1)) continue;  // rising edge only
            const int d = netValue(el.spec.inputs[0]);
            if (d != el.q) {
                el.q = d;
                schedule(el.spec.outputs[0], d, time + el.spec.delay);
                schedule(el.spec.outputs[1], invert3(d), time + el.spec.delay);
            }
        }
    }
}

} // namespace digital
} // namespace cao2
