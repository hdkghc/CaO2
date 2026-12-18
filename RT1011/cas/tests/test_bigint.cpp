/** @file /tests/test_bigint.cpp
 *  @brief BigInt/Rational unit tests for the CAS module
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
#include <cassert>
#include <iostream>

#include "cas/bigint.hpp"
#include "cas/rational.hpp"

using namespace CAS;

static int g_fail = 0;

#define CHECK(cond)                                                  \
    do {                                                             \
        if (!(cond)) {                                               \
            std::cerr << "FAIL @" << __LINE__ << ": " #cond << "\n"; \
            g_fail++;                                                \
        }                                                            \
    } while (0)

int main() {
    // basic arithmetic
    CHECK(BigInt(7) + BigInt(-3) == BigInt(4));
    CHECK(BigInt(-7) + BigInt(3) == BigInt(-4));
    CHECK(BigInt(123456789123456789ll) * BigInt(987654321987654321ll) ==
          BigInt("121932631356500531347203169112635269"));
    CHECK(BigInt("999999999999") - BigInt(1) == BigInt("999999999998"));

    // division with remainder (Knuth D path, multi-limb divisor)
    {
        BigInt a("123456789012345678901234567890");
        BigInt b("98765432109876543210");
        BigInt q = a / b, r = a % b;
        CHECK(q * b + r == a);
        CHECK(r >= BigInt(0) && r < b);
    }
    // negative dividend remainder semantics
    {
        BigInt q, r;
        BigInt::divmod(BigInt(-7), BigInt(3), q, r);
        CHECK(q == BigInt(-2) && r == BigInt(-1));
    }
    // power
    CHECK(BigInt(2).pow(BigInt(100)).toString() ==
          "1267650600228229401496703205376");
    // gcd
    CHECK(BigInt::gcd(BigInt("123456789"), BigInt("987654321")) == BigInt("9"));
    // integer sqrt
    CHECK(BigInt::isqrt(BigInt("99980001")) == BigInt(9999));
    CHECK(BigInt::isqrt(BigInt(2)) == BigInt(1));
    // divisors
    CHECK(BigInt::divisors(BigInt(36)).size() == 9);
    // decimal round trip
    CHECK(BigInt("-123456789012345678901234567890").toString() ==
          "-123456789012345678901234567890");
    // infinity / NaN
    {
        BigInt z;
        z.setInf();
        CHECK((z / BigInt(0)).isInf());   // inf/0 stays inf (calculator semantics)
        CHECK((z - z).isNaN());           // inf - inf = NaN
        CHECK((BigInt(1) / BigInt(0)).isInf());
        CHECK((BigInt(0) / BigInt(0)).isNaN());
    }

    // rational arithmetic
    {
        Rational a(1, 3), b(1, 6);
        CHECK((a + b) == Rational(1, 2));
        CHECK((a * b) == Rational(1, 18));
        CHECK((a / b) == Rational(2));
        Rational c(4, -8);
        CHECK(c.toString() == "-1/2");
        CHECK((Rational(1, 2)).pow(Rational(2)) == Rational(1, 4));
    }

    if (g_fail == 0) std::cout << "test_bigint OK\n";
    return g_fail == 0 ? 0 : 1;
}
