/** @file src/backend.hpp
 *  @brief GTK-free backend helpers used by the GTK simulator and its tests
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
#ifndef CAO2_GUI_BACKEND_HPP_
#define CAO2_GUI_BACKEND_HPP_

#include <string>
#include <vector>

namespace cao2 {
namespace gui {

/// evaluate one CAS expression (simplify + print); errors start with "ERR: "
std::string evalCas(const std::string& input);

/// parse and run a SPICE netlist; formatted node voltages and element states
std::string runCircuit(const std::string& netlistText);

/// parse whitespace/comma separated numbers; returns appended error text when
/// a token is not a finite number
std::vector<double> parseNumbers(const std::string& text, std::string* error = nullptr);

/// descriptive statistics + linear regression summary of a sample
std::string describeStats(const std::string& dataText);

/// one-line summary of a distribution: pdf, cdf, mean, variance, quantile
std::string describeDistribution(const std::string& family,
                                 const std::vector<double>& params, double x);

/// Quine-McCluskey minimal SOP: nVars, comma/space separated minterms
std::string minimizeDigital(int nVars, const std::vector<unsigned>& minterms);

/// truth table of a gate as text ("a b | out" rows); gate is one of
/// and/or/not/nand/nor/xor/xnor
std::string describeGate(const std::string& gate, int inputCount);

/// built-in SPICE example names (same set as the circuit CLI)
std::vector<std::string> circuitExampleNames();
/// netlist text of the index-th example (empty for an invalid index)
std::string circuitExample(int index);

} // namespace gui
} // namespace cao2
#endif
