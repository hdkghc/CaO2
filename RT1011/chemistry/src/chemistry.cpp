/** @file src/chemistry.cpp
 *  @brief Chemistry: equation balancing and experiment simulation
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
#include "cao2/chemistry/chemistry.hpp"

#include <algorithm>
#include <cmath>
#include <cctype>
#include <utility>

namespace cao2 {
namespace chemistry {

const char* version() { return "chemistry-0.1-skeleton"; }

double molarMass(const std::string& formula) {
    static const std::vector<std::pair<std::string, double>> table = {
        {"H", 1.008}, {"C", 12.011}, {"N", 14.007}, {"O", 15.999},
        {"S", 32.06}, {"Cl", 35.45}, {"Na", 22.99}, {"K", 39.098},
        {"Ca", 40.078}, {"Fe", 55.845}, {"Cu", 63.546}, {"Zn", 65.38}
    };
    double mass = 0;
    for (size_t i = 0; i < formula.size();) {
        std::string sym(1, formula[i++]);
        if (i < formula.size() && std::islower((unsigned char)formula[i])) sym += formula[i++];
        double w = 0;
        for (auto& e : table) if (e.first == sym) { w = e.second; break; }
        if (!w) return 0;
        int n = 0;
        while (i < formula.size() && std::isdigit((unsigned char)formula[i]))
            n = n * 10 + (formula[i++] - '0');
        mass += w * (n ? n : 1);
    }
    return mass;
}
bool balance(const std::string& equation, std::vector<int>& coefficients) {
    (void)equation; coefficients.clear(); return false;  // skeleton
}
} // namespace chemistry
} // namespace cao2
