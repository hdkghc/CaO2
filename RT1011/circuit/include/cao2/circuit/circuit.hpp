/** @file include/cao2/circuit/circuit.hpp
 *  @brief Circuit simulation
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
#ifndef CAO2_CIRCUIT_HPP_
#define CAO2_CIRCUIT_HPP_

#include <cstddef>
#include <vector>

namespace cao2 {
namespace circuit {

const char* version();

double parallelResistance(const std::vector<double>& ohms);
double voltageDivider(double vin, double r1, double r2);
double rcStep(double v, double r, double c, double t);
double impedance(double r, double f, double c, double l);
} // namespace circuit
} // namespace cao2
#endif
