/** @file include/cao2/circuit/spice.hpp
 *  @brief SPICE-style netlist front end for the analog circuit solver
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
#ifndef CAO2_CIRCUIT_SPICE_HPP_
#define CAO2_CIRCUIT_SPICE_HPP_

#include <complex>
#include <string>
#include <vector>

#include "cao2/circuit/circuit.hpp"

namespace cao2 {
namespace circuit {
namespace spice {

/*
 * Supported SPICE subset (case-insensitive; node "0" or "gnd" is ground):
 *
 *   Rname n1 n2 value
 *   Cname n1 n2 value
 *   Lname n1 n2 value
 *   Vname n+ n- [DC] value [AC mag [phase]] [SIN(vo va freq)] [PULSE(v1 v2 td tr tf pw per)]
 *                                            [PWL(t1 v1 t2 v2 ...)] [EXP(v1 v2 td1 tau1 td2 tau2)]
 *   Iname n+ n- (same spec as V)
 *   Ename n+ n- nc+ nc- gain                  VCVS
 *   Gname n+ n- nc+ nc- gm                    VCCS
 *   Fname n+ n- Vname gain                    CCCS (controlling V source)
 *   Hname n+ n- Vname rm                      CCVS (controlling V source)
 *   Dname n+ n- [model]                       diode (Shockley, defaults Is=1e-14, n=1)
 *   Qname c b e [model]                       BJT (Ebers-Moll; model npn / pnp)
 *   Mname d g s [bulk] model                  MOSFET level 1 (model nmos / pmos)
 *   Jname d g s model                         JFET (Shockley; model njf / pjf)
 *   Sname n+ n- nc+ nc- model                 voltage-controlled switch (model sw)
 *   Oname out+ out- in+ in- [gain]            ideal op-amp (default gain 1e6)
 *   .model name d(is=... n=...)               diode model
 *   .model name npn|pnp(is=... bf=... br=...) BJT model
 *   .model name nmos|pmos(vto=... kp=... lambda=...)  MOSFET model
 *   .model name njf|pjf(vto=... beta=... lambda=...)  JFET model
 *   .model name sw(ron=... roff=... vth=... hys=...)  switch model
 *   .op
 *   .dc src start stop step
 *   .ac lin|dec|oct points fstart fstop
 *   .tran step stop
 *   .end
 *
 * Comments start with '*' (whole line) or ';' (inline); '+' continues a line.
 * Engineering suffixes: t, g, meg, k, m, u, n, p, f (case-insensitive;
 * trailing unit letters such as "ohm", "uF" are ignored). Numbers are scaled
 * before multiplication, so 1k = 1e3, 1meg = 1e6, 1m = 1e-3.
 * Names and node labels are normalised to lowercase.
 *
 * Analyses: .op (default when no directive is given), .dc (sweeps a V/I
 * source's DC value), .ac (lin/dec/oct frequency sweep; diodes are linearised
 * around the DC operating point), .tran (trapezoidal integration with
 * DC/SIN/PULSE sources and Newton-solved diodes).
 */

struct SpiceElement {
    std::string name;   ///< lowercase element name (e.g. "r1", "v1")
    Element element;    ///< solver element (value = DC value, waveform set)
    double acMag = 0.0; ///< AC small-signal amplitude (AC analysis)
    double acPhaseDeg = 0.0;
};

struct Netlist {
    bool ok = false;
    int errorLine = 0;
    std::string error;

    std::vector<std::string> nodes;      ///< index 0 = "0" (ground), 1..N = nodes
    std::vector<SpiceElement> elements;

    bool hasOp = false;
    bool hasDc = false;
    std::string dcSource;                ///< swept source (element name)
    double dcStart = 0.0, dcStop = 0.0, dcStep = 0.0;

    bool hasAc = false;
    std::string acSweep;                 ///< "lin" | "dec" | "oct"
    int acPoints = 0;
    double acFStart = 0.0, acFStop = 0.0;

    bool hasTran = false;
    double tranStep = 0.0, tranStop = 0.0;

    int nodeCount() const { return static_cast<int>(nodes.size()) - 1; }
    int findNode(const std::string& name) const;     ///< -1 when unknown
    int findElement(const std::string& name) const;  ///< -1 when unknown
};

/// Parse a SPICE-style deck. On failure ok=false with errorLine/error set.
Netlist parseNetlist(const std::string& text);

/// Parse one SPICE value with an optional engineering suffix ("4.7k", "1u",
/// "2.2meg"; trailing unit letters ignored). Returns false when malformed or
/// not finite; `out` is untouched on failure.
bool parseSpiceNumber(const std::string& token, double& out);

struct DcPoint {
    double sweepValue = 0.0;
    std::vector<double> nodeVoltages;      ///< size nodeCount()+1, [0] = 0
    std::vector<ElementState> elements;    ///< element V/I/P at this point
};

struct AcPoint {
    double freq = 0.0;
    std::vector<std::complex<double>> nodeVoltages;
    std::vector<AcElementState> elements;  ///< element phasor V/I/P at this frequency
};

struct SpiceResult {
    bool ok = false;
    std::string error;
    bool hasOp = false;
    std::vector<double> op;                ///< .op node voltages (size nodes)
    std::vector<ElementState> opElements;  ///< .op element V/I/P
    std::vector<DcPoint> dc;               ///< .dc sweep points
    std::vector<AcPoint> ac;               ///< .ac sweep points
    TransientResult tran;                  ///< .tran result (tran.ok when run)
};

/// Run every analysis directive present in the netlist (default: .op).
SpiceResult runNetlist(const Netlist& netlist);

/// Step plan for the `.tran` directive: number of equal steps over
/// [0, tranStop] and the adjusted step dt (tranStop / steps). Returns false
/// with `error` set when the netlist has no `.tran` directive, its time
/// limits are invalid, or the step count exceeds the simulator limit.
bool transientPlan(const Netlist& netlist, int& steps, double& dt, std::string& error);

/// Convenience: parse text and run the netlist.
SpiceResult runSpice(const std::string& text);

} // namespace spice
} // namespace circuit
} // namespace cao2
#endif
