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

    struct DiodeModel {
        double is = 1e-14;
        double n = 1.0;
    };
    std::map<std::string, DiodeModel> models;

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
                if (tok.size() < 4) return fail(L.line, ".model needs: name type parameters");
                if (tok[2] != "d") return fail(L.line, "only diode models (.model name d(...)) are supported");
                DiodeModel m;
                for (std::size_t k = 3; k < tok.size(); ++k) {
                    const std::size_t eq = tok[k].find('=');
                    if (eq == std::string::npos)
                        return fail(L.line, "bad model parameter '" + tok[k] + "'");
                    const std::string key = tok[k].substr(0, eq);
                    double val = 0.0;
                    if (!parseNumber(tok[k].substr(eq + 1), val))
                        return fail(L.line, "bad model parameter value '" + tok[k] + "'");
                    if (key == "is") m.is = val;
                    else if (key == "n") m.n = val;
                    else return fail(L.line, "unsupported diode model parameter '" + key + "'");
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

    // ---- resolve diode model references ----
    for (const PendingModel& pm : pendingModels) {
        const auto it = models.find(pm.modelName);
        if (it == models.end())
            return fail(pm.line, "unknown diode model: " + pm.modelName);
        net.elements[pm.elemIndex].element.diodeIs = it->second.is;
        net.elements[pm.elemIndex].element.diodeN = it->second.n;
    }

    net.ok = true;
    return net;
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
        const std::vector<double> v = dcSolve(elems, nodeCount);
        if (v.empty()) {
            res.error = "operating point failed (singular or invalid circuit)";
            return res;
        }
        res.hasOp = true;
        res.op = v;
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
        for (long k = 0; k < n; ++k) {
            const double val = netlist.dcStart + static_cast<double>(k) * netlist.dcStep;
            std::vector<Element> e = elems;
            e[static_cast<std::size_t>(idx)].value = val;
            e[static_cast<std::size_t>(idx)].waveform = Waveform::Dc;
            const std::vector<double> v = dcSolve(e, nodeCount);
            if (v.empty()) {
                res.error = "dc sweep failed at value " + std::to_string(val);
                return res;
            }
            res.dc.push_back(DcPoint{val, v});
        }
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
        // small-signal linearisation of diodes around the DC operating point
        std::vector<Element> acBase = elems;
        bool hasDiode = false;
        for (const Element& e : elems)
            if (e.type == ElementType::Diode) hasDiode = true;
        if (hasDiode) {
            const std::vector<double> op = dcSolve(elems, nodeCount);
            if (op.empty()) {
                res.error = "ac linearisation failed (dc operating point is singular)";
                return res;
            }
            for (std::size_t i = 0; i < acBase.size(); ++i) {
                const Element& e = elems[i];
                if (e.type != ElementType::Diode) continue;
                const double vd = op[static_cast<std::size_t>(e.nodeA)] -
                                  op[static_cast<std::size_t>(e.nodeB)];
                const double g = diodeConductance(vd, e.diodeIs, e.diodeN) + 1e-12;
                acBase[i] = resistor(e.nodeA, e.nodeB, 1.0 / g);
            }
        }
        for (double f : freqs) {
            std::vector<Element> e = acBase;
            for (std::size_t i = 0; i < e.size(); ++i) {
                const ElementType st = netlist.elements[i].element.type;
                if (st == ElementType::VoltageSource || st == ElementType::CurrentSource) {
                    e[i].value = netlist.elements[i].acMag;
                    e[i].phaseDeg = netlist.elements[i].acPhaseDeg;
                    e[i].waveform = Waveform::Dc;
                }
            }
            const std::vector<std::complex<double>> v = acSolve(e, nodeCount, f);
            if (v.empty()) {
                res.error = "ac analysis failed at " + std::to_string(f) + " Hz";
                return res;
            }
            res.ac.push_back(AcPoint{f, v});
        }
    }

    // ---- .tran ----
    if (netlist.hasTran) {
        long steps = static_cast<long>(std::llround(netlist.tranStop / netlist.tranStep));
        if (steps < 1) steps = 1;
        if (steps > 200000) {
            res.error = "transient analysis would need too many steps";
            return res;
        }
        const double dt = netlist.tranStop / static_cast<double>(steps);
        TransientResult tr = transientSolve(elems, nodeCount, dt, static_cast<int>(steps),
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
