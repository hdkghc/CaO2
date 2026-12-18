/** @file /tests/test_numbertheory.cpp
 *  @brief Number theory unit tests for the CAS module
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
#include <iostream>

#include "cas/parser.hpp"
#include "cas/printer.hpp"
#include "cas/simplify.hpp"

using namespace CAS;

static int g_fail = 0;

#define CHECK_EQ(input, expected)                                     \
    do {                                                              \
        Parser p;                                                     \
        Exptree* e = p.parse(input);                                  \
        if (!e) {                                                     \
            std::cerr << "FAIL parse '" << input << "': "             \
                      << p.getError() << "\n";                        \
            g_fail++;                                                 \
            break;                                                    \
        }                                                             \
        std::string got = printTree(simplify(e));                     \
        if (got != expected) {                                        \
            std::cerr << "FAIL '" << input << "': got '" << got       \
                      << "' want '" << expected << "'\n";             \
            g_fail++;                                                 \
        }                                                             \
    } while (0)

int main() {
    // ---- primality ----
    CHECK_EQ("isprime(7)", "1");
    CHECK_EQ("isprime(1)", "0");
    CHECK_EQ("isprime(0)", "0");
    CHECK_EQ("isprime(2)", "1");
    CHECK_EQ("isprime(97)", "1");
    CHECK_EQ("isprime(91)", "0");     // 7 * 13
    CHECK_EQ("isprime(1000003)", "1"); // large prime
    CHECK_EQ("isprime(1000001)", "0"); // 101 * 9901

    // ---- factorization ----
    CHECK_EQ("factor(360)", "[[2,3],[3,2],[5,1]]");
    CHECK_EQ("factor(97)", "[[97,1]]");
    CHECK_EQ("factor(1024)", "[[2,10]]");
    CHECK_EQ("factor(1)", "[]");

    // ---- gcd / lcm ----
    CHECK_EQ("gcd(12,18)", "6");
    CHECK_EQ("gcd(17,5)", "1");
    CHECK_EQ("lcm(4,6)", "12");
    CHECK_EQ("lcm(3,7)", "21");

    // ---- modular arithmetic ----
    CHECK_EQ("modinv(3,11)", "4");       // 3*4 = 12 = 1 (mod 11)
    CHECK_EQ("modinv(2,4)", "modinv(2,4)");  // no inverse: stays symbolic
    CHECK_EQ("modpow(2,10,1000)", "24"); // 1024 mod 1000
    CHECK_EQ("modpow(3,4,7)", "4");      // 81 mod 7

    // ---- totient / moebius / divisors ----
    CHECK_EQ("totient(10)", "4");
    CHECK_EQ("totient(97)", "96");
    CHECK_EQ("totient(1)", "1");
    CHECK_EQ("mobius(6)", "1");     // squarefree with 2 primes -> +1
    CHECK_EQ("mobius(4)", "0");     // square factor
    CHECK_EQ("mobius(1)", "1");
    CHECK_EQ("divisors(12)", "[1,2,3,4,6,12]");
    CHECK_EQ("divisorsum(12)", "28");

    // ---- quadratic residues ----
    CHECK_EQ("legendre(3,7)", "-1");   // 3 is a non-residue mod 7
    CHECK_EQ("legendre(2,7)", "1");    // 2 is a residue mod 7
    CHECK_EQ("legendre(0,7)", "0");
    CHECK_EQ("jacobi(3,9)", "0");      // not coprime

    // ---- sequences ----
    CHECK_EQ("fibonacci(0)", "0");
    CHECK_EQ("fibonacci(1)", "1");
    CHECK_EQ("fibonacci(10)", "55");
    CHECK_EQ("fibonacci(50)", "12586269025");
    CHECK_EQ("fibonacci(100)", "354224848179261915075");
    CHECK_EQ("lucas(0)", "2");
    CHECK_EQ("lucas(5)", "11");

    // ---- primes around a number ----
    CHECK_EQ("nextprime(100)", "101");
    CHECK_EQ("nextprime(97)", "101");
    CHECK_EQ("prevprime(100)", "97");

    // ---- binomial / iroots ----
    CHECK_EQ("binomial(10,3)", "120");
    CHECK_EQ("binomial(5,0)", "1");
    CHECK_EQ("iroots(27,3)", "[[3,1]]");

    if (g_fail == 0)
        std::cout << "test_numbertheory: all passed\n";
    else
        std::cout << "test_numbertheory: " << g_fail << " failure(s)\n";
    return g_fail == 0 ? 0 : 1;
}
