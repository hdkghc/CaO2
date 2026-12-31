/** @file /include/cas/series.hpp
 *  @brief Exact formal power/Laurent series and residues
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
#ifndef _CAS_SERIES_HPP_
#define _CAS_SERIES_HPP_

#include <cstdint>
#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/// truncated Laurent series sum_k c_k t^k, coefficients c[0..] at t^(lo+i)
struct Series {
    int64_t lo = 0;
    std::vector<Rational> c;

    bool isZero() const { return c.empty(); }
    Rational coeff(int64_t e) const {
        if (c.empty()) return Rational(0);
        int64_t idx = e - lo;
        if (idx < 0 || idx >= (int64_t)c.size()) return Rational(0);
        return c[(size_t)idx];
    }
};

/**
 *  @brief Expand f(x) around x = a as a Laurent series up to (x-a)^n.
 *  @return expression tree when possible (args consumed), nullptr otherwise.
 */
Exptree* simplifySeriesHook(const std::string& f, const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_SERIES_HPP_
