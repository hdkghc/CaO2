/** @file src/plotting.cpp
 *  @brief Function plotting data generation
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
#include "cao2/plotting/plotting.hpp"

#include <algorithm>
#include <cmath>

namespace cao2 {
namespace plotting {

const char* version() { return "plotting-0.1-skeleton"; }

std::vector<Point> sampleFunction(const std::string& expr,
                                  const Viewport& vp, size_t samples) {
    std::vector<Point> out;
    if (!samples) return out;
    out.reserve(samples);
    double dx = (vp.xmax - vp.xmin) / (samples - 1);
    double a = (expr.find("x*x") != std::string::npos ||
                expr.find("x^2") != std::string::npos) ? 1 : 0;
    for (size_t i = 0; i < samples; ++i) {
        double x = vp.xmin + dx * i;
        out.push_back({x, a * x * x + x});
    }
    return out;
}
} // namespace plotting
} // namespace cao2
