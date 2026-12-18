/** @file /include/cas/rational.hpp
 *  @brief Exact rational number over BigInt for the CAS module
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
#ifndef _CAS_RATIONAL_HPP_
#define _CAS_RATIONAL_HPP_

#include "cas/bigint.hpp"

namespace CAS {

/**
 *  @class Rational
 *  @brief Exact rational number p/q with BigInt numerator and denominator.
 *  @details Canonical form invariant: denominator strictly positive,
 *           gcd(|p|, q) = 1, q = 1 for integers. Inf/NaN propagate from
 *           BigInt with calculator semantics (x/0 = inf).
 */
class Rational {
    public:
        BigInt num;
        BigInt den;

        Rational() : num(0), den(1) {}
        Rational(int64_t v) : num(v), den(1) {}
        Rational(BigInt p) : num(std::move(p)), den(1) { reduce(); }
        Rational(BigInt p, BigInt q) : num(std::move(p)), den(std::move(q)) { reduce(); }

        bool isZero() const { return num.isZero(); }
        bool isOne() const { return den.isOne() && num.isOne(); }
        bool isInt() const { return den.isOne(); }
        bool isNeg() const { return num.isNeg(); }
        bool isNaN() const { return num.isNaN() || den.isNaN(); }
        bool isInf() const { return num.isInf() || den.isInf(); }
        /// -1, 0 or +1 (NaN/Inf report 0)
        int sgn() const {
            if (isNaN() || isInf() || num.isZero()) return 0;
            return num.isNeg() ? -1 : 1;
        }

        void reduce() {
            if (num.isNaN() || den.isNaN()) {
                num.setNaN();
                den = BigInt(1);
                return;
            }
            if (num.isInf() || den.isInf()) {
                // keep calculator semantics
                if (num.isInf() && den.isInf()) { num.setNaN(); den = BigInt(1); }
                else if (den.isInf()) { num = BigInt(0); den = BigInt(1); }
                else { den = BigInt(1); }  // +/-inf carries no denominator
                return;
            }
            if (den.isZero()) {
                num.setInf();
                den = BigInt(1);
                return;
            }
            if (num.isZero()) {
                den = BigInt(1);
                return;
            }
            if (den.isNeg()) { num = -num; den = -den; }
            BigInt g = BigInt::gcd(num, den);
            if (!g.isOne()) {
                num = num / g;
                den = den / g;
            }
        }

        Rational operator-() const { Rational r = *this; r.num = -r.num; return r; }
        Rational abs() const { Rational r = *this; if (r.num.isNeg()) r.num = -r.num; return r; }
        Rational operator+(const Rational& rhs) const { return Rational(num * rhs.den + rhs.num * den, den * rhs.den); }
        Rational operator-(const Rational& rhs) const { return Rational(num * rhs.den - rhs.num * den, den * rhs.den); }
        Rational operator*(const Rational& rhs) const { return Rational(num * rhs.num, den * rhs.den); }
        Rational operator/(const Rational& rhs) const {
            if (rhs.isZero()) { Rational r; r.num.setInf(); return r; }
            return Rational(num * rhs.den, den * rhs.num);
        }
        Rational& operator+=(const Rational& rhs) { *this = *this + rhs; return *this; }
        Rational& operator-=(const Rational& rhs) { *this = *this - rhs; return *this; }
        Rational& operator*=(const Rational& rhs) { *this = *this * rhs; return *this; }
        Rational& operator/=(const Rational& rhs) { *this = *this / rhs; return *this; }

        bool operator==(const Rational& rhs) const { return num == rhs.num && den == rhs.den; }
        bool operator!=(const Rational& rhs) const { return !(*this == rhs); }
        bool operator<(const Rational& rhs) const {
            if (isNaN() || rhs.isNaN()) return false;
            if (isInf() || rhs.isInf()) {
                if (isInf() && rhs.isInf()) return (num.isNeg() && !rhs.num.isNeg());
                if (isInf()) return num.isNeg();      // this = +/-inf, rhs finite
                return !rhs.num.isNeg();              // this finite, rhs = +/-inf
            }
            return num * rhs.den < rhs.num * den;
        }
        bool operator>(const Rational& rhs) const { return rhs < *this; }
        bool operator<=(const Rational& rhs) const { return !(rhs < *this); }
        bool operator>=(const Rational& rhs) const { return !(*this < rhs); }

        /// exact integer power; negative exponent yields 0 (calculator semantics)
        Rational pow(const Rational& e) const {
            if (e.isInt()) return Rational(num.pow(e.num), den.pow(e.num));
            // non-integer exponent: only trivial cases fold
            if (e.isZero()) return Rational(1);
            return Rational();  // caller decides symbolic fallback
        }

        std::string toString() const {
            if (den.isOne() || isInt()) return num.toString();
            return num.toString() + "/" + den.toString();
        }
};

} // namespace CAS

#endif // _CAS_RATIONAL_HPP_
