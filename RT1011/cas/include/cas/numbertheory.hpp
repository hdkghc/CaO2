/** @file /include/cas/numbertheory.hpp
 *  @brief Number theory functions for the CAS module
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
#ifndef _CAS_NUMBERTHEORY_HPP_
#define _CAS_NUMBERTHEORY_HPP_

#include <string>
#include <vector>

#include "cas/bigint.hpp"
#include "cas/exptree.hpp"

namespace CAS {

// ---- standalone algorithms (no syntax tree involved) ----

/// deterministic Miller-Rabin primality test (exact for all 64-bit inputs)
bool isPrime(const BigInt& n);
/// prime factorization of |n|; empty for 0, 1 or negative input
std::vector<std::pair<BigInt, int64_t>> factorize(const BigInt& n);
/// extended Euclidean algorithm: gcd(a,b) and the Bezout coefficients
BigInt extendedGcd(const BigInt& a, const BigInt& b, BigInt& s, BigInt& t);
/// modular inverse of a modulo m; false when the inverse does not exist
bool modInverse(const BigInt& a, const BigInt& m, BigInt& out);
/// modular exponentiation a^e mod m (repeated squaring)
BigInt modPow(const BigInt& a, const BigInt& e, const BigInt& m);
/// Chinese remainder theorem for pairwise coprime moduli
bool chineseRemainder(const std::vector<BigInt>& residues,
                       const std::vector<BigInt>& moduli, BigInt& out);
/// Euler's totient phi(n)
BigInt eulerPhi(const BigInt& n);
/// Moebius function mu(n)
int mobius(const BigInt& n);
/// number of positive divisors of n
BigInt divisorCount(const BigInt& n);
/// sum of positive divisors of n
BigInt divisorSum(const BigInt& n);
/// Legendre symbol (a|p) for an odd prime p
int legendreSymbol(const BigInt& a, const BigInt& p);
/// Jacobi symbol (a|n) for odd n > 0
int jacobiSymbol(const BigInt& a, const BigInt& n);
/// discrete logarithm base g modulo p (prime p); false when not solvable
bool discreteLog(const BigInt& g, const BigInt& a, const BigInt& p, BigInt& out);
/// simple continued fraction of a rational number
std::vector<BigInt> continuedFraction(const BigInt& num, const BigInt& den);
/// n-th Fibonacci number (exact, fast doubling)
BigInt fibonacci(uint64_t n);
/// n-th Lucas number
BigInt lucas(uint64_t n);
/// primitive roots of p modulo an odd prime p; empty when p has none
std::vector<BigInt> primitiveRoots(const BigInt& p);

/**
 *  @brief Hook for number theory calls in the calculator language.
 *  @details Supported names: isprime, factor, gcd, lcm, modinv, modpow,
 *           crt, totient, mobius, divisors, divisorsum, legendre, jacobi,
 *           fibonacci, lucas, nextprime, prevprime, primroot, binomial,
 *           iroots, nextprime.
 *  @return result tree when handled (args consumed), nullptr to keep the
 *          call symbolic.
 */
Exptree* simplifyNumberTheoryHook(const std::string& f,
                                 const std::vector<Exptree*>& args);

} // namespace CAS

#endif // _CAS_NUMBERTHEORY_HPP_
