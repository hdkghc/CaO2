/** @file /include/cas/ode.hpp
 *  @brief Ordinary differential equation solving for the CAS module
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
#ifndef _CAS_ODE_HPP_
#define _CAS_ODE_HPP_

#include <string>
#include <vector>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @brief Solve an ODE for the unknown function y of independent variable x.
 *  @details Consumes the input tree. Derivatives of y appear as function
 *           nodes: diff(y,x) is dy/dx and diff(y,x,n) is the n-th derivative.
 *           The unknown y itself is the plain variable y (the firmware later
 *           evaluates the returned syntax tree directly, so no explicit
 *           y(x) wrapper is needed).
 *           Strategy ladder:
 *             1. first-order linear    y' = C(x) + L(x)*y
 *                (integrating factor exp(int P), P = -L)
 *             2. first-order separable R(x,y) = X(x)*Y(y)
 *                (implicit solution: int Y^-1 dy - int X dx = const)
 *             3. second-order constant coefficients
 *                a*y'' + b*y' + c*y = f(x) with f = 0 / poly / exp / sin / cos
 *                (characteristic equation + undetermined coefficients)
 *           Each returned expression is owned by the caller:
 *             - an explicit solution: the expression is the value of y, or
 *             - an implicit solution: the expression equals an arbitrary
 *               constant (integration constant is written as c_1, c_2, ...).
 *           An empty list means no closed-form strategy applied.
 */
std::vector<Exptree*> dsolve(Exptree* eq, const std::string& y, const std::string& x);

/// convenience wrapper for equation trees: dsolve lhs = rhs
std::vector<Exptree*> dsolveZero(Exptree* e, const std::string& y, const std::string& x);

} // namespace CAS

#endif // _CAS_ODE_HPP_
