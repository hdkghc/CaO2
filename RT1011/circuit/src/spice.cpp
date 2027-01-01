/** @file src/spice.cpp
 *  @brief SPICE-style netlist parser and analysis runner
 *  @author hdkghc
 *  @version 0.3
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
#include "cao2/circuit/spice.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace cao2 {
namespace circuit {
namespace spice {
namespace {

std::string trim(const std::string& s) {
    std::size_t a = 0;
    std::size_t b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::string toLower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::vector<std::string> tokenize(const std::string& s) {
    std::vector<std::string> out;
    std::string cur;
    for (char c : s) {
        if (std::isspace(static_cast<unsigned char>(c))) {
            if (!cur.empty()) {
                out.push_back(cur);
                cur.clear();
            }
        } else {
            cur.push_back(c);
        }
    }
    if (!cur.empty()) out.push_back(cur);
    return out;
}

// SPICE number with engineering suffix: 1k, 2.2meg, 10u, 100n, 1p, 4.7f ...
bool parseNumber(const std::string& token, double& out) {
    const std::string t = toLower(trim(token));
    if (t.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(t.c_str(), &end);
    if (end == t.c_str()) return false;
    const std::string suf(end);
    double mult = 1.0;
    if (!suf.empty()) {
        if (suf.compare(0, 3, "meg") == 0) mult = 1e6;
        else if (suf.compare(0, 3, "mil") == 0) mult = 25.4e-6;
        else {
            switch (suf[0]) {
            case 't': mult = 1e12; break;
            case 'g': mult = 1e9; break;
            case 'k': mult = 1e3; break;
            case 'm': mult = 1e-3; break;
            case 'u': mult = 1e-6; break;
            case 'n': mult = 1e-9; break;
            case 'p': mult = 1e-12; break;
            case 'f': mult = 1e-15; break;
            default: mult = 1.0; break;  // trailing unit letters (ohm, v, a...) ignored
            }
        }
    }
    out = v * mult;
    return true;
}

} // namespace

bool parseSpiceNumber(const std::string& token, double& out) {
    double v = 0.0;
    if (!parseNumber(token, v) || !std::isfinite(v)) return false;
    out = v;
    return true;
}

int Netlist::findNode(const std::string& name) const {
    const std::string key = toLower(name);
    for (std::size_t i = 0; i < nodes.size(); ++i)
        if (nodes[i] == key) return static_cast<int>(i);
    return -1;
}

int Netlist::findElement(const std::string& name) const {
    const std::string key = toLower(name);
    for (std::size_t i = 0; i < elements.size(); ++i)
        if (elements[i].name == key) return static_cast<int>(i);
    return -1;
}

Netlist parseNetlist(const std::string& text) {
    Netlist net;
    net.nodes.push_back("0");

    // ---- join continuation lines, strip comments ----
    struct LogicalLine {
        int line;
        std::string text;
    };
    std::vector<LogicalLine> lines;
    {
        std::istringstream iss(text);
        std::string raw;
        int lineno = 0;
        while (std::getline(iss, raw)) {
            ++lineno;
            if (!raw.empty() && raw.back() == '\r') raw.pop_back();
            std::string line = toLower(raw);
            const std::size_t semi = line.find(';');
            if (semi != std::string::npos) line = line.substr(0, semi);
            line = trim(line);
            if (line.empty() || line[0] == '*') continue;
            if (line[0] == '+') {
                if (lines.empty()) {
                    net.errorLine = lineno;
                    net.error = "continuation line without a previous card";
                    return net;
                }
                lines.back().text += " ";
                lines.back().text += trim(line.substr(1));
            } else {
                lines.push_back(LogicalLine{lineno, line});
            }
        }
    }

    struct ModelDef {
        std::string type;  // d, npn, pnp, nmos, pmos, njf, pjf, sw
        double is = 1e-14;
        double n = 1.0;
        double bf = 100.0;
        double br = 1.0;
        double vto = 1.0;
        double kp = 2e-5;
        double lambda = 0.0;
        double beta = 1e-4;
        double ron = 1.0;
        double roff = 1e9;
        double vth = 0.5;
        double hys = 0.0;
    };
    std::map<std::string, ModelDef> models;

    struct PendingCtrl {
        std::size_t elemIndex;
        std::string ctrlName;
        int line;
    };
    std::vector<PendingCtrl> pending;

    struct PendingModel {
        std::size_t elemIndex;
        std::string modelName;
        int line;
    };
    std::vector<PendingModel> pendingModels;

    auto fail = [&](int line, const std::string& msg) {
        net.ok = false;
        net.errorLine = line;
        net.error = msg;
        return net;
    };

    auto nodeIndex = [&](const std::string& name) {
        if (name == "0" || name == "gnd") return 0;
        for (std::size_t i = 1; i < net.nodes.size(); ++i)
            if (net.nodes[i] == name) return static_cast<int>(i);
        net.nodes.push_back(name);
        return static_cast<int>(net.nodes.size()) - 1;
    };

    for (const LogicalLine& L : lines) {
        std::string s = L.text;
        for (char& c : s) {
            if (c == '(' || c == ')' || c == ',') c = ' ';
        }
        const std::vector<std::string> tok = tokenize(s);
        if (tok.empty()) continue;
        const std::string& head = tok[0];
        if (head == ".end") break;

        // ---- directives ----
        if (head[0] == '.') {
            if (head == ".op") {
                net.hasOp = true;
            } else if (head == ".dc") {
                if (tok.size() < 5) return fail(L.line, ".dc needs: source start stop step");
                double start = 0.0, stop = 0.0, step = 0.0;
                if (!parseNumber(tok[2], start) || !parseNumber(tok[3], stop) ||
                    !parseNumber(tok[4], step))
                    return fail(L.line, "bad number in .dc");
                if (!(step > 0.0) || stop < start)
                    return fail(L.line, ".dc requires step > 0 and stop >= start");
                net.hasDc = true;
                net.dcSource = tok[1];
                net.dcStart = start;
                net.dcStop = stop;
                net.dcStep = step;
            } else if (head == ".ac") {
                if (tok.size() < 5)
                    return fail(L.line, ".ac needs: lin|dec|oct points fstart fstop");
                if (tok[1] != "lin" && tok[1] != "dec" && tok[1] != "oct")
                    return fail(L.line, ".ac sweep must be lin, dec or oct");
                double pts = 0.0, f1 = 0.0, f2 = 0.0;
                if (!parseNumber(tok[2], pts) || !parseNumber(tok[3], f1) ||
                    !parseNumber(tok[4], f2))
                    return fail(L.line, "bad number in .ac");
                if (!(pts >= 1.0) || !(f1 > 0.0) || f2 < f1)
                    return fail(L.line, ".ac requires points >= 1, fstart > 0, fstop >= fstart");
                net.hasAc = true;
                net.acSweep = tok[1];
                net.acPoints = static_cast<int>(pts + 0.5);
                net.acFStart = f1;
                net.acFStop = f2;
            } else if (head == ".tran") {
                if (tok.size() < 3) return fail(L.line, ".tran needs: step stop");
                double step = 0.0, stop = 0.0;
                if (!parseNumber(tok[1], step) || !parseNumber(tok[2], stop))
                    return fail(L.line, "bad number in .tran");
                if (!(step > 0.0) || !(stop > 0.0))
                    return fail(L.line, ".tran requires step > 0 and stop > 0");
                net.hasTran = true;
                net.tranStep = step;
                net.tranStop = stop;
            } else if (head == ".model") {
                if (tok.size() < 3) return fail(L.line, ".model needs: name type [parameters]");
                const std::string& mtype = tok[2];
                if (mtype != "d" && mtype != "npn" && mtype != "pnp" && mtype != "nmos" &&
                    mtype != "pmos" && mtype != "njf" && mtype != "pjf" && mtype != "sw")
                    return fail(L.line, "unsupported model type '" + mtype + "'");
                ModelDef m;
                m.type = mtype;
                if (mtype == "pmos") m.vto = -1.0;
                else if (mtype == "njf" || mtype == "pjf") m.vto = -2.0;
                for (std::size_t k = 3; k < tok.size(); ++k) {
                    const std::size_t eq = tok[k].find('=');
                    if (eq == std::string::npos)
                        return fail(L.line, "bad model parameter '" + tok[k] + "'");
                    const std::string key = tok[k].substr(0, eq);
                    double val = 0.0;
                    if (!parseNumber(tok[k].substr(eq + 1), val))
                        return fail(L.line, "bad model parameter value '" + tok[k] + "'");
                    bool okKey = false;
                    if (mtype == "d") {
                        if (key == "is") { m.is = val; okKey = true; }
                        else if (key == "n") { m.n = val; okKey = true; }
                    } else if (mtype == "npn" || mtype == "pnp") {
                        if (key == "is") { m.is = val; okKey = true; }
                        else if (key == "bf") { m.bf = val; okKey = true; }
                        else if (key == "br") { m.br = val; okKey = true; }
                    } else if (mtype == "nmos" || mtype == "pmos") {
                        if (key == "vto") { m.vto = val; okKey = true; }
                        else if (key == "kp") { m.kp = val; okKey = true; }
                        else if (key == "lambda") { m.lambda = val; okKey = true; }
                    } else if (mtype == "njf" || mtype == "pjf") {
                        if (key == "vto") { m.vto = val; okKey = true; }
                        else if (key == "beta") { m.beta = val; okKey = true; }
                        else if (key == "lambda") { m.lambda = val; okKey = true; }
                    } else if (mtype == "sw") {
                        if (key == "ron") { m.ron = val; okKey = true; }
                        else if (key == "roff") { m.roff = val; okKey = true; }
                        else if (key == "vth" || key == "vt") { m.vth = val; okKey = true; }
                        else if (key == "hys") { m.hys = val; okKey = true; }
                    }
                    if (!okKey)
                        return fail(L.line, "unsupported model parameter '" + key + "' for " + mtype);
                }
                models[tok[1]] = m;
            } else if (head == ".print" || head == ".plot" || head == ".options" ||
                       head == ".title" || head == ".four" || head == ".save") {
                // accepted and ignored
            } else {
                return fail(L.line, "unsupported directive '" + head + "'");
            }
            continue;
        }

        // ---- element cards ----
        const char kind = head[0];
        switch (kind) {
        case 'r':
        case 'c':
        case 'l': {
            if (tok.size() < 4) return fail(L.line, "incomplete " + head + " card");
            double v = 0.0;
            if (!parseNumber(tok[3], v)) return fail(L.line, "bad value in " + head);
            const int a = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            SpiceElement se;
            se.name = head;
            if (kind == 'r') se.element = resistor(a, b, v);
            else if (kind == 'c') se.element = capacitor(a, b, v);
            else se.element = inductor(a, b, v);
            net.elements.push_back(se);
            break;
        }
        case 'v':
        case 'i': {
            if (tok.size() < 4) return fail(L.line, "missing source value in " + head);
            Element e;
            e.type = (kind == 'v') ? ElementType::VoltageSource : ElementType::CurrentSource;
            e.nodeA = nodeIndex(tok[1]);
            e.nodeB = nodeIndex(tok[2]);
            double dc = 0.0;
            SpiceElement se;
            se.name = head;
            std::size_t i = 3;
            while (i < tok.size()) {
                const std::string& t = tok[i];
                if (t == "dc") {
                    if (i + 1 >= tok.size() || !parseNumber(tok[i + 1], dc))
                        return fail(L.line, "bad DC value in " + head);
                    i += 2;
                } else if (t == "ac") {
                    ++i;
                    if (i < tok.size() && parseNumber(tok[i], se.acMag)) {
                        ++i;
                        if (i < tok.size() && parseNumber(tok[i], se.acPhaseDeg)) ++i;
                    }
                } else if (t == "sin") {
                    ++i;
                    double val = 0.0;
                    if (i < tok.size() && parseNumber(tok[i], val)) {
                        e.sineOffset = val;
                        ++i;
                    }
                    if (i < tok.size() && parseNumber(tok[i], val)) {
                        e.sineAmplitude = val;
                        ++i;
                    }
                    if (i < tok.size() && parseNumber(tok[i], val)) {
                        e.sineFreq = val;
                        ++i;
                    }
                    e.waveform = Waveform::Sine;
                } else if (t == "pulse") {
                    ++i;
                    double* fields[7] = {&e.pulseV1,  &e.pulseV2,   &e.pulseDelay, &e.pulseRise,
                                         &e.pulseFall, &e.pulseWidth, &e.pulsePeriod};
                    for (int k = 0; k < 7 && i < tok.size(); ++k) {
                        double val = 0.0;
                        if (!parseNumber(tok[i], val)) break;
                        *fields[k] = val;
                        ++i;
                    }
                    e.waveform = Waveform::Pulse;
                } else if (t == "pwl") {
                    ++i;
                    while (i < tok.size()) {
                        double tv = 0.0, vv = 0.0;
                        if (!parseNumber(tok[i], tv)) break;
                        if (i + 1 >= tok.size() || !parseNumber(tok[i + 1], vv)) {
                            return fail(L.line, "PWL needs time/value pairs in " + head);
                        }
                        e.pwl.emplace_back(tv, vv);
                        i += 2;
                    }
                    if (e.pwl.size() < 2)
                        return fail(L.line, "PWL needs at least two points in " + head);
                    std::sort(e.pwl.begin(), e.pwl.end(),
                              [](const std::pair<double, double>& a,
                                 const std::pair<double, double>& b) {
                                  return a.first < b.first;
                              });
                    e.waveform = Waveform::Pwl;
                } else if (t == "exp") {
                    ++i;
                    double* fields[6] = {&e.expV1,  &e.expV2,  &e.expTd1,
                                         &e.expTau1, &e.expTd2, &e.expTau2};
                    for (int k = 0; k < 6 && i < tok.size(); ++k) {
                        double val = 0.0;
                        if (!parseNumber(tok[i], val)) break;
                        *fields[k] = val;
                        ++i;
                    }
                    e.waveform = Waveform::Exp;
                } else {
                    double val = 0.0;
                    if (!parseNumber(t, val))
                        return fail(L.line, "unexpected token '" + t + "' in " + head);
                    dc = val;
                    ++i;
                }
            }
            e.value = dc;
            se.element = e;
            net.elements.push_back(se);
            break;
        }
        case 'd': {
            if (tok.size() < 3) return fail(L.line, "incomplete diode card " + head);
            const int a = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            SpiceElement se;
            se.name = head;
            se.element = diode(a, b);
            const std::size_t idx = net.elements.size();
            net.elements.push_back(se);
            if (tok.size() >= 4) pendingModels.push_back(PendingModel{idx, tok[3], L.line});
            break;
        }
        case 'q': {
            if (tok.size() < 4) return fail(L.line, "incomplete BJT card " + head);
            const int c = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            const int en = nodeIndex(tok[3]);
            SpiceElement se;
            se.name = head;
            se.element = bjt(c, b, en);
            const std::size_t idx = net.elements.size();
            net.elements.push_back(se);
            if (tok.size() >= 5) pendingModels.push_back(PendingModel{idx, tok[4], L.line});
            break;
        }
        case 'm': {
            if (tok.size() < 5) return fail(L.line, "incomplete MOSFET card " + head);
            const int d = nodeIndex(tok[1]);
            const int g = nodeIndex(tok[2]);
            const int sn = nodeIndex(tok[3]);
            std::string modelName;
            if (tok.size() == 5) modelName = tok[4];
            else modelName = tok[5];  // Mname d g s bulk model
            SpiceElement se;
            se.name = head;
            se.element = mosfet(d, g, sn);
            const std::size_t idx = net.elements.size();
            net.elements.push_back(se);
            pendingModels.push_back(PendingModel{idx, modelName, L.line});
            break;
        }
        case 'j': {
            if (tok.size() < 5) return fail(L.line, "incomplete JFET card " + head);
            const int d = nodeIndex(tok[1]);
            const int g = nodeIndex(tok[2]);
            const int sn = nodeIndex(tok[3]);
            SpiceElement se;
            se.name = head;
            se.element = jfet(d, g, sn);
            const std::size_t idx = net.elements.size();
            net.elements.push_back(se);
            pendingModels.push_back(PendingModel{idx, tok[4], L.line});
            break;
        }
        case 's': {
            if (tok.size() < 6) return fail(L.line, "incomplete switch card " + head);
            const int a = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            const int ca = nodeIndex(tok[3]);
            const int cb = nodeIndex(tok[4]);
            SpiceElement se;
            se.name = head;
            se.element = vcSwitch(a, b, ca, cb);
            const std::size_t idx = net.elements.size();
            net.elements.push_back(se);
            pendingModels.push_back(PendingModel{idx, tok[5], L.line});
            break;
        }
        case 'o': {
            if (tok.size() < 5) return fail(L.line, "incomplete op-amp card " + head);
            const int a = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            const int ca = nodeIndex(tok[3]);
            const int cb = nodeIndex(tok[4]);
            double gain = 1e6;
            if (tok.size() >= 6 && !parseNumber(tok[5], gain))
                return fail(L.line, "bad gain in op-amp " + head);
            SpiceElement se;
            se.name = head;
            se.element = opamp(a, b, ca, cb, gain);
            net.elements.push_back(se);
            break;
        }
        case 'e':
        case 'g': {
            if (tok.size() < 6) return fail(L.line, "incomplete dependent source " + head);
            double gain = 0.0;
            if (!parseNumber(tok[5], gain)) return fail(L.line, "bad gain in " + head);
            const int a = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            const int ca = nodeIndex(tok[3]);
            const int cb = nodeIndex(tok[4]);
            SpiceElement se;
            se.name = head;
            se.element = (kind == 'e') ? vcvs(a, b, ca, cb, gain) : vccs(a, b, ca, cb, gain);
            net.elements.push_back(se);
            break;
        }
        case 'f':
        case 'h': {
            if (tok.size() < 5) return fail(L.line, "incomplete dependent source " + head);
            double gain = 0.0;
            if (!parseNumber(tok[4], gain)) return fail(L.line, "bad gain in " + head);
            const int a = nodeIndex(tok[1]);
            const int b = nodeIndex(tok[2]);
            SpiceElement se;
            se.name = head;
            se.element = (kind == 'f') ? cccs(a, b, -1, gain) : ccvs(a, b, -1, gain);
            const std::size_t idx = net.elements.size();
            net.elements.push_back(se);
            pending.push_back(PendingCtrl{idx, tok[3], L.line});
            break;
        }
        default:
            return fail(L.line, "unknown element card '" + head + "'");
        }
    }

    // ---- resolve current-controlled source references ----
    for (const PendingCtrl& pc : pending) {
        const int found = net.findElement(pc.ctrlName);
        if (found < 0) return fail(pc.line, "controlling source not found: " + pc.ctrlName);
        if (net.elements[static_cast<std::size_t>(found)].element.type !=
            ElementType::VoltageSource)
            return fail(pc.line, "controlling source must be a voltage source: " + pc.ctrlName);
        net.elements[pc.elemIndex].element.ctrlElem = found;
    }

    // ---- resolve device model references ----
    for (const PendingModel& pm : pendingModels) {
        const std::string& mn = pm.modelName;
        ModelDef m;
        bool found = false;
        const auto it = models.find(mn);
        if (it != models.end()) {
            m = it->second;
            found = true;
        } else if (mn == "npn" || mn == "pnp") {
            m.type = mn;
            m.is = 1e-14;
            m.bf = 100.0;
            m.br = 1.0;
            found = true;
        } else if (mn == "nmos" || mn == "pmos") {
            m.type = mn;
            m.vto = (mn == "pmos") ? -1.0 : 1.0;
            m.kp = 2e-5;
            found = true;
        } else if (mn == "njf" || mn == "pjf") {
            m.type = mn;
            m.vto = -2.0;
            m.beta = 1e-4;
            found = true;
        }
        if (!found) return fail(pm.line, "unknown model: " + mn);
        Element& e = net.elements[pm.elemIndex].element;
        switch (e.type) {
        case ElementType::Diode:
            if (m.type != "d") return fail(pm.line, "model '" + mn + "' is not a diode model");
            e.diodeIs = m.is;
            e.diodeN = m.n;
            break;
        case ElementType::Bjt:
            if (m.type != "npn" && m.type != "pnp")
                return fail(pm.line, "model '" + mn + "' is not a BJT model");
            e.pnp = (m.type == "pnp");
            e.bjtIs = m.is;
            e.bjtBf = m.bf;
            e.bjtBr = m.br;
            break;
        case ElementType::Mosfet:
            if (m.type != "nmos" && m.type != "pmos")
                return fail(pm.line, "model '" + mn + "' is not a MOSFET model");
            e.pnp = (m.type == "pmos");
            e.mosVto = m.vto;
            e.mosKp = m.kp;
            e.mosLambda = m.lambda;
            break;
        case ElementType::Jfet:
            if (m.type != "njf" && m.type != "pjf")
                return fail(pm.line, "model '" + mn + "' is not a JFET model");
            e.pnp = (m.type == "pjf");
            e.jfetVto = m.vto;
            e.jfetBeta = m.beta;
            e.jfetLambda = m.lambda;
            break;
        case ElementType::Switch:
            if (m.type != "sw")
                return fail(pm.line, "model '" + mn + "' is not a switch model");
            e.switchRon = m.ron;
            e.switchRoff = m.roff;
            e.switchVth = m.vth;
            e.switchHys = m.hys;
            break;
        default:
            break;
        }
    }

    net.ok = true;
    return net;
}

bool transientPlan(const Netlist& netlist, int& steps, double& dt, std::string& error) {
    error.clear();
    if (!netlist.hasTran) {
        error = "netlist has no .tran directive";
        return false;
    }
    if (!(netlist.tranStep > 0.0) || !(netlist.tranStop > 0.0) || !std::isfinite(netlist.tranStep) ||
        !std::isfinite(netlist.tranStop)) {
        error = "invalid .tran limits";
        return false;
    }
    long n = static_cast<long>(std::llround(netlist.tranStop / netlist.tranStep));
    if (n < 1) n = 1;
    if (n > 200000) {
        error = "transient analysis would need too many steps";
        return false;
    }
    steps = static_cast<int>(n);
    dt = netlist.tranStop / static_cast<double>(n);
    return true;
}

SpiceResult runNetlist(const Netlist& netlist) {
    SpiceResult res;
    if (!netlist.ok) {
        res.error = "invalid netlist";
        return res;
    }
    const int nodeCount = netlist.nodeCount();
    std::vector<Element> elems;
    elems.reserve(netlist.elements.size());
    for (const SpiceElement& se : netlist.elements) elems.push_back(se.element);

    const bool any = netlist.hasOp || netlist.hasDc || netlist.hasAc || netlist.hasTran;
    const bool runOp = netlist.hasOp || !any;

    if (runOp) {
        const DcAnalysis op = dcAnalyze(elems, nodeCount);
        if (!op.ok) {
            res.error = "operating point failed (singular or invalid circuit)";
            return res;
        }
        res.hasOp = true;
        res.op = op.nodeVoltages;
        res.opElements = op.elements;
    }

    // ---- .dc sweep ----
    if (netlist.hasDc) {
        const int idx = netlist.findElement(netlist.dcSource);
        if (idx < 0) {
            res.error = "dc sweep source not found: " + netlist.dcSource;
            return res;
        }
        const ElementType st = netlist.elements[static_cast<std::size_t>(idx)].element.type;
        if (st != ElementType::VoltageSource && st != ElementType::CurrentSource) {
            res.error = "dc sweep target must be a voltage or current source";
            return res;
        }
        const double span = netlist.dcStop - netlist.dcStart;
        if (!(netlist.dcStep > 0.0) || span < 0.0) {
            res.error = "invalid .dc sweep range";
            return res;
        }
        const long n = static_cast<long>(std::floor(span / netlist.dcStep + 1e-9)) + 1;
        if (n > 100000) {
            res.error = "dc sweep has too many points";
            return res;
        }
        // sweep in place: avoids copying the whole element list per point
        const Element savedSource = elems[static_cast<std::size_t>(idx)];
        for (long k = 0; k < n; ++k) {
            const double val = netlist.dcStart + static_cast<double>(k) * netlist.dcStep;
            elems[static_cast<std::size_t>(idx)].value = val;
            elems[static_cast<std::size_t>(idx)].waveform = Waveform::Dc;
            const DcAnalysis a = dcAnalyze(elems, nodeCount);
            if (!a.ok) {
                elems[static_cast<std::size_t>(idx)] = savedSource;
                res.error = "dc sweep failed at value " + std::to_string(val);
                return res;
            }
            res.dc.push_back(DcPoint{val, a.nodeVoltages, a.elements});
        }
        elems[static_cast<std::size_t>(idx)] = savedSource;
    }

    // ---- .ac sweep ----
    if (netlist.hasAc) {
        std::vector<double> freqs;
        const double f1 = netlist.acFStart;
        const double f2 = netlist.acFStop;
        if (netlist.acSweep == "lin") {
            if (netlist.acPoints < 2) {
                freqs.push_back(f1);
            } else {
                for (int i = 0; i < netlist.acPoints; ++i) {
                    const double frac =
                        static_cast<double>(i) / static_cast<double>(netlist.acPoints - 1);
                    freqs.push_back(f1 + (f2 - f1) * frac);
                }
            }
        } else {
            const double base = (netlist.acSweep == "dec") ? 10.0 : 2.0;
            const int pp = netlist.acPoints > 0 ? netlist.acPoints : 1;
            if (f2 <= f1) {
                freqs.push_back(f1);
            } else {
                const double spans = std::log(f2 / f1) / std::log(base);
                const long n = static_cast<long>(std::floor(spans * pp + 1e-9)) + 1;
                if (n > 100000) {
                    res.error = "ac sweep has too many points";
                    return res;
                }
                for (long i = 0; i < n; ++i) {
                    const double f = f1 * std::pow(base, static_cast<double>(i) / pp);
                    freqs.push_back(f);
                }
            }
        }
        // nonlinear devices are linearised around the DC operating point
        auto isNonlinearOrSwitch = [](ElementType t) {
            return t == ElementType::Diode || t == ElementType::Bjt ||
                   t == ElementType::Mosfet || t == ElementType::Jfet ||
                   t == ElementType::Switch;
        };
        bool hasNl = false;
        for (const Element& e : elems)
            if (isNonlinearOrSwitch(e.type)) hasNl = true;
        std::vector<double> dcOp;
        if (hasNl) {
            const DcAnalysis opa = dcAnalyze(elems, nodeCount);
            if (!opa.ok) {
                res.error = "ac linearisation failed (dc operating point is singular)";
                return res;
            }
            dcOp = opa.nodeVoltages;
        }
        for (double f : freqs) {
            std::vector<Element> e = elems;
            for (std::size_t i = 0; i < e.size(); ++i) {
                const ElementType st = netlist.elements[i].element.type;
                if (st == ElementType::VoltageSource || st == ElementType::CurrentSource) {
                    e[i].value = netlist.elements[i].acMag;
                    e[i].phaseDeg = netlist.elements[i].acPhaseDeg;
                    e[i].waveform = Waveform::Dc;
                }
            }
            AcAnalysis a = hasNl ? acAnalyzeFromOp(e, nodeCount, f, dcOp)
                                 : acAnalyze(e, nodeCount, f);
            if (!a.ok) {
                res.error = "ac analysis failed at " + std::to_string(f) + " Hz";
                return res;
            }
            res.ac.push_back(AcPoint{f, a.nodeVoltages, a.elements});
        }
    }

    // ---- .tran ----
    if (netlist.hasTran) {
        int steps = 0;
        double dt = 0.0;
        if (!transientPlan(netlist, steps, dt, res.error)) return res;
        TransientResult tr = transientSolve(elems, nodeCount, dt, steps,
                                            IntegrationMethod::Trapezoidal);
        if (!tr.ok) {
            res.error = "transient analysis failed";
            return res;
        }
        res.tran = std::move(tr);
    }

    res.ok = true;
    return res;
}

SpiceResult runSpice(const std::string& text) {
    const Netlist net = parseNetlist(text);
    if (!net.ok) {
        SpiceResult res;
        res.error = "line " + std::to_string(net.errorLine) + ": " + net.error;
        return res;
    }
    return runNetlist(net);
}

} // namespace spice
} // namespace circuit
} // namespace cao2
