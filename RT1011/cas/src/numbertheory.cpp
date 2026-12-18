/** @file /src/numbertheory.cpp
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
#include <algorithm>
#include <functional>
#include <string>
#include <vector>

#include "cas/numbertheory.hpp"
#include "cas/simplify.hpp"

namespace CAS {

namespace {

/// small primes for trial division
const int kSmallPrimes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
                             43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97};

/// modular exponentiation on BigInt
BigInt modPowLocal(const BigInt& base, const BigInt& e, const BigInt& m) {
    if (m.isOne()) return BigInt();
    BigInt result(1);
    BigInt b = base % m;
    if (b.isNeg()) b = b + m;
    BigInt exp = e;
    while (exp.sgn() > 0) {
        if (exp % BigInt(2) != BigInt()) result = (result * b) % m;
        exp = exp / BigInt(2);
        if (exp.sgn() > 0) b = (b * b) % m;
    }
    return result;
}

/// deterministic Miller-Rabin bases for 64-bit range
bool millerRabin(const BigInt& n) {
    if (n < BigInt(2)) return false;
    for (int p : kSmallPrimes) {
        BigInt bp(p);
        if (n == bp) return true;
        if (n % bp == BigInt()) return false;
    }
    // n - 1 = d * 2^s with d odd
    BigInt nm1 = n - BigInt(1);
    BigInt d = nm1;
    int64_t s = 0;
    while (d % BigInt(2) == BigInt()) {
        d = d / BigInt(2);
        ++s;
    }
    // bases that are deterministic for n < 3.3e24
    static const int64_t bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int64_t a : bases) {
        BigInt x = modPowLocal(BigInt(a), d, n);
        if (x == BigInt(1) || x == nm1) continue;
        bool composite = true;
        for (int64_t i = 1; i < s; ++i) {
            x = (x * x) % n;
            if (x == nm1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

/// Pollard rho with Brent's cycle detection
BigInt pollardRho(const BigInt& n) {
    if (n % BigInt(2) == BigInt()) return BigInt(2);
    BigInt c(1);
    BigInt x(0), y(0), d(1);
    auto f = [&](const BigInt& v) { return (v * v + c) % n; };
    while (d == BigInt(1)) {
        x = f(x);
        y = f(f(y));
        BigInt diff = x - y;
        if (diff.isNeg()) diff = -diff;
        d = BigInt::gcd(diff, n);
        if (d == n) {  // retry with a different constant
            c = c + BigInt(1);
            x = BigInt(0);
            y = BigInt(0);
            d = BigInt(1);
        }
    }
    return d;
}

/// small helper: build a numeric literal tree
Exptree* numNode(const BigInt& v) {
    return mkNum(Rational(v));
}

} // namespace

bool isPrime(const BigInt& n) {
    if (n < BigInt(2)) return false;
    if (n % BigInt(2) == BigInt()) return n == BigInt(2);
    return millerRabin(n);
}

std::vector<std::pair<BigInt, int64_t>> factorize(const BigInt& n) {
    std::vector<std::pair<BigInt, int64_t>> out;
    if (n.sgn() <= 0) return out;
    BigInt m = n;
    // trial division by small primes
    for (int p : kSmallPrimes) {
        BigInt bp(p);
        if (m == BigInt(1)) break;
        int64_t cnt = 0;
        while (m % bp == BigInt()) {
            m = m / bp;
            ++cnt;
        }
        if (cnt) out.push_back({bp, cnt});
    }
    // Pollard rho for the rest
    while (m > BigInt(1) && !isPrime(m)) {
        BigInt d = pollardRho(m);
        if (d == BigInt(1) || d == m) break;
        std::vector<std::pair<BigInt, int64_t>> sub = factorize(d);
        for (auto& pr : sub) out.push_back(pr);
        BigInt other = m / d;
        std::vector<std::pair<BigInt, int64_t>> sub2 = factorize(other);
        for (auto& pr : sub2) out.push_back(pr);
        m = BigInt(1);
    }
    if (m > BigInt(1)) {
        // merge with an existing entry
        for (auto& pr : out) {
            if (pr.first == m) {
                pr.second++;
                return out;
            }
        }
        out.push_back({m, 1});
    }
    // sort by prime value
    std::sort(out.begin(), out.end(),
              [](const std::pair<BigInt, int64_t>& a, const std::pair<BigInt, int64_t>& b) {
                  return a.first < b.first;
              });
    // merge duplicates
    std::vector<std::pair<BigInt, int64_t>> merged;
    for (auto& pr : out) {
        if (!merged.empty() && merged.back().first == pr.first) merged.back().second += pr.second;
        else merged.push_back(pr);
    }
    return merged;
}

BigInt extendedGcd(const BigInt& a, const BigInt& b, BigInt& s, BigInt& t) {
    BigInt old_r = a, r = b;
    BigInt old_s(1), sr(0), old_t(0), tr(1);
    while (r.sgn() != 0) {
        BigInt q = old_r / r;
        BigInt tmp = old_r - q * r;
        old_r = r;
        r = tmp;
        tmp = old_s - q * sr;
        old_s = sr;
        sr = tmp;
        tmp = old_t - q * tr;
        old_t = tr;
        tr = tmp;
    }
    s = old_s;
    t = old_t;
    return old_r;
}

bool modInverse(const BigInt& a, const BigInt& m, BigInt& out) {
    if (m.sgn() <= 0) return false;
    BigInt s, t;
    BigInt g = extendedGcd(a % m, m, s, t);
    if (g != BigInt(1)) return false;
    out = s % m;
    if (out.isNeg()) out = out + m;
    return true;
}

BigInt modPow(const BigInt& a, const BigInt& e, const BigInt& m) {
    if (m.sgn() <= 0) return BigInt();
    return modPowLocal(a, e, m);
}

bool chineseRemainder(const std::vector<BigInt>& residues,
                       const std::vector<BigInt>& moduli, BigInt& out) {
    if (residues.size() != moduli.size() || residues.empty()) return false;
    BigInt x = residues[0];
    BigInt m = moduli[0];
    for (size_t i = 1; i < residues.size(); ++i) {
        // solve x + m*k == residues[i] (mod moduli[i])
        BigInt g = BigInt::gcd(m, moduli[i]);
        BigInt diff = residues[i] - x;
        if (diff % g != BigInt()) return false;  // inconsistent system
        BigInt m1 = m / g;
        BigInt m2 = moduli[i] / g;
        BigInt k;
        if (!modInverse(m1 % m2, m2, k)) return false;
        BigInt rhs = (diff / g) % m2;
        if (rhs.isNeg()) rhs = rhs + m2;
        BigInt kk = (k * rhs) % m2;
        if (kk.isNeg()) kk = kk + m2;
        x = x + m * kk;
        m = m * m2;
        x = x % m;
        if (x.isNeg()) x = x + m;
    }
    out = x;
    return true;
}

BigInt eulerPhi(const BigInt& n) {
    if (n.sgn() <= 0) return BigInt();
    if (n == BigInt(1)) return BigInt(1);
    BigInt phi = n;
    auto factors = factorize(n);
    for (const auto& pr : factors) {
        phi = phi / pr.first * (pr.first - BigInt(1));
    }
    return phi;
}

int mobius(const BigInt& n) {
    if (n.sgn() <= 0) return 0;
    if (n == BigInt(1)) return 1;
    auto factors = factorize(n);
    for (const auto& pr : factors)
        if (pr.second > 1) return 0;  // square factor
    return (factors.size() % 2 == 0) ? 1 : -1;
}

BigInt divisorCount(const BigInt& n) {
    if (n.sgn() <= 0) return BigInt();
    BigInt cnt(1);
    for (const auto& pr : factorize(n))
        cnt = cnt * BigInt((int64_t)pr.second + 1);
    return cnt;
}

BigInt divisorSum(const BigInt& n) {
    if (n.sgn() <= 0) return BigInt();
    BigInt sum(1);
    for (const auto& pr : factorize(n)) {
        // 1 + p + p^2 + ... + p^e
        BigInt term(1), acc(1);
        for (int64_t i = 0; i < pr.second; ++i) {
            term = term * pr.first;
            acc = acc + term;
        }
        sum = sum * acc;
    }
    return sum;
}

int legendreSymbol(const BigInt& a, const BigInt& p) {
    if (p.sgn() <= 0 || p % BigInt(2) == BigInt()) return 0;
    BigInt am = a % p;
    if (am.isNeg()) am = am + p;
    if (am.isZero()) return 0;
    BigInt e = (p - BigInt(1)) / BigInt(2);
    BigInt r = modPowLocal(am, e, p);
    if (r == BigInt(1)) return 1;
    if (r == p - BigInt(1)) return -1;
    return 0;
}

int jacobiSymbol(const BigInt& a, const BigInt& n) {
    if (n.sgn() <= 0 || n % BigInt(2) == BigInt()) return 0;
    BigInt am = a % n;
    if (am.isNeg()) am = am + n;
    BigInt nn = n;
    int result = 1;
    while (!nn.isOne()) {
        if (am.isZero()) return 0;
        // remove factors of two from am
        while (am % BigInt(2) == BigInt()) {
            am = am / BigInt(2);
            BigInt r = nn % BigInt(8);
            if (r == BigInt(3) || r == BigInt(5)) result = -result;
        }
        if (am % BigInt(2) != BigInt() && nn % BigInt(2) != BigInt() &&
            am % BigInt(4) == BigInt(3) && nn % BigInt(4) == BigInt(3)) {
            result = -result;
        }
        BigInt t = am;
        am = nn % am;
        nn = t;
    }
    return am.isOne() ? result : 0;
}

bool discreteLog(const BigInt& g, const BigInt& a, const BigInt& p, BigInt& out) {
    // baby-step giant-step in the multiplicative group mod p
    if (p.sgn() <= 0) return false;
    BigInt target = a % p;
    if (target.isNeg()) target = target + p;
    if (target.isZero()) return false;
    BigInt order = p - BigInt(1);
    BigInt m = BigInt::isqrt(order) + BigInt(1);
    // baby steps: g^j -> j
    std::vector<std::pair<BigInt, BigInt>> table;
    BigInt gj(1);
    for (BigInt j = BigInt(0); j < m; j = j + BigInt(1)) {
        table.push_back({gj, j});
        gj = (gj * g) % p;
    }
    // giant steps: target * (g^-m)^i
    BigInt gm = modPowLocal(g, m, p);
    BigInt gInv;
    if (!modInverse(gm, p, gInv)) return false;
    BigInt gamma = target;
    for (BigInt i = BigInt(0); i < m; i = i + BigInt(1)) {
        for (const auto& pr : table) {
            if (pr.first == gamma) {
                out = i * m + pr.second;
                return true;
            }
        }
        gamma = (gamma * gInv) % p;
    }
    return false;
}

std::vector<BigInt> continuedFraction(const BigInt& num, const BigInt& den) {
    std::vector<BigInt> out;
    BigInt n = num, d = den;
    if (d.isZero()) return out;
    if (d.isNeg()) {
        n = -n;
        d = -d;
    }
    while (!d.isZero()) {
        BigInt q = n / d;
        out.push_back(q);
        BigInt tmp = n - q * d;
        n = d;
        d = tmp;
    }
    return out;
}

BigInt fibonacci(uint64_t n) {
    // fast doubling: (F(n), F(n+1))
    std::function<std::pair<BigInt, BigInt>(uint64_t)> pair =
        [&](uint64_t k) -> std::pair<BigInt, BigInt> {
        if (k == 0) return {BigInt(0), BigInt(1)};
        auto h = pair(k / 2);
        BigInt a = h.first, b = h.second;
        BigInt c = a * (b + b - a);      // F(2m)   = F(m) * (2*F(m+1) - F(m))
        BigInt d = a * a + b * b;        // F(2m+1) = F(m)^2 + F(m+1)^2
        if (k % 2 == 0) return {c, d};
        return {d, c + d};
    };
    return pair(n).first;
}

BigInt lucas(uint64_t n) {
    // L(n) = F(n-1) + F(n+1)
    if (n == 0) return BigInt(2);
    BigInt a = fibonacci(n - 1), b = fibonacci(n + 1);
    return a + b;
}

std::vector<BigInt> primitiveRoots(const BigInt& p) {
    std::vector<BigInt> out;
    if (!isPrime(p) || p == BigInt(2)) return out;
    BigInt order = p - BigInt(1);
    auto factors = factorize(order);
    for (BigInt g = BigInt(2); g < p; g = g + BigInt(1)) {
        bool ok = true;
        for (const auto& pr : factors) {
            BigInt e = order / pr.first;
            if (modPowLocal(g, e, p) == BigInt(1)) {
                ok = false;
                break;
            }
        }
        if (ok) out.push_back(g);
    }
    return out;
}

// ---------------------------------------------------------------------------
// syntax-level hook
// ---------------------------------------------------------------------------

Exptree* simplifyNumberTheoryHook(const std::string& f,
                                 const std::vector<Exptree*>& args) {

    // numeric argument accessors
    auto intArg = [&](size_t i, BigInt& out) -> bool {
        if (i >= args.size() || !isNum(args[i])) return false;
        if (!args[i]->num.isInt()) return false;
        out = args[i]->num.num;
        return true;
    };

    // ---- isprime(n) ----
    if (f == "isprime" && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        bool p = isPrime(n);
        freeTree(args[0]);
        return mkNum(Rational(p ? 1 : 0));
    }
    // ---- factor(n) -> list of [prime, exponent] ----
    if (f == "factor" && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        auto fs = factorize(n);
        std::vector<Exptree*> items;
        for (const auto& pr : fs) {
            std::vector<Exptree*> pair;
            pair.push_back(numNode(pr.first));
            pair.push_back(mkNum(Rational(pr.second)));
            items.push_back(mkFuncVec(op::LIST, std::move(pair)));
        }
        freeTree(args[0]);
        return mkFuncVec(op::LIST, std::move(items));
    }
    // ---- gcd(a,b) / lcm(a,b) ----
    if ((f == "gcd" || f == "lcm") && args.size() == 2) {
        BigInt a, b;
        if (!intArg(0, a) || !intArg(1, b)) return nullptr;
        BigInt g = BigInt::gcd(a, b);
        BigInt res = (f == "gcd") ? g : (a / g) * b;
        if (res.isNeg()) res = -res;
        freeTree(args[0]);
        freeTree(args[1]);
        return numNode(res);
    }
    // ---- modinv(a,m) ----
    if (f == "modinv" && args.size() == 2) {
        BigInt a, m;
        if (!intArg(0, a) || !intArg(1, m)) return nullptr;
        BigInt inv;
        if (!modInverse(a, m, inv)) return nullptr;
        freeTree(args[0]);
        freeTree(args[1]);
        return numNode(inv);
    }
    // ---- modpow(a,e,m) ----
    if (f == "modpow" && args.size() == 3) {
        BigInt a, e, m;
        if (!intArg(0, a) || !intArg(1, e) || !intArg(2, m)) return nullptr;
        BigInt r = modPow(a, e, m);
        freeTree(args[0]);
        freeTree(args[1]);
        freeTree(args[2]);
        return numNode(r);
    }
    // ---- totient(n) / mobius(n) / divisors(n) / divisorsum(n) ----
    if (f == "totient" && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        BigInt v = eulerPhi(n);
        freeTree(args[0]);
        return numNode(v);
    }
    if (f == "mobius" && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        int v = mobius(n);
        freeTree(args[0]);
        return mkNum(Rational(v));
    }
    if (f == "divisors" && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        auto ds = BigInt::divisors(n);
        std::sort(ds.begin(), ds.end());
        std::vector<Exptree*> items;
        for (const BigInt& d : ds) items.push_back(numNode(d));
        freeTree(args[0]);
        return mkFuncVec(op::LIST, std::move(items));
    }
    if (f == "divisorsum" && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        BigInt v = divisorSum(n);
        freeTree(args[0]);
        return numNode(v);
    }
    // ---- legendre(a,p) / jacobi(a,n) ----
    if ((f == "legendre" || f == "jacobi") && args.size() == 2) {
        BigInt a, n;
        if (!intArg(0, a) || !intArg(1, n)) return nullptr;
        int v = (f == "legendre") ? legendreSymbol(a, n) : jacobiSymbol(a, n);
        freeTree(args[0]);
        freeTree(args[1]);
        return mkNum(Rational(v));
    }
    // ---- fibonacci(n) / lucas(n) ----
    if ((f == "fibonacci" || f == "lucas") && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n) || n.isNeg()) return nullptr;
        uint64_t idx = (uint64_t)n.toInt64();
        BigInt v = (f == "fibonacci") ? fibonacci(idx) : lucas(idx);
        freeTree(args[0]);
        return numNode(v);
    }
    // ---- nextprime(n) / prevprime(n) ----
    if ((f == "nextprime" || f == "prevprime") && args.size() == 1) {
        BigInt n;
        if (!intArg(0, n)) return nullptr;
        BigInt v = n;
        if (f == "nextprime") {
            v = v + BigInt(1);
            while (!isPrime(v)) v = v + BigInt(1);
        } else {
            v = v - BigInt(1);
            while (v >= BigInt(2) && !isPrime(v)) v = v - BigInt(1);
            if (v < BigInt(2)) return nullptr;
        }
        freeTree(args[0]);
        return numNode(v);
    }
    // ---- primroot(p) -> list of primitive roots ----
    if (f == "primroot" && args.size() == 1) {
        BigInt p;
        if (!intArg(0, p)) return nullptr;
        auto rs = primitiveRoots(p);
        std::vector<Exptree*> items;
        for (const BigInt& r : rs) items.push_back(numNode(r));
        freeTree(args[0]);
        return mkFuncVec(op::LIST, std::move(items));
    }
    // ---- binomial(n,k) ----
    if (f == "binomial" && args.size() == 2) {
        BigInt n, k;
        if (!intArg(0, n) || !intArg(1, k)) return nullptr;
        if (k.isNeg() || n.isNeg() || k > n) return nullptr;
        BigInt res(1);
        BigInt kk = k;
        for (BigInt i = BigInt(0); i < kk; i = i + BigInt(1)) {
            res = res * (n - i) / (i + BigInt(1));
        }
        freeTree(args[0]);
        freeTree(args[1]);
        return numNode(res);
    }
    // ---- iroots(n,k) -> list of integer k-th roots of n ----
    if (f == "iroots" && args.size() == 2) {
        BigInt n, k;
        if (!intArg(0, n) || !intArg(1, k)) return nullptr;
        if (k.isNeg() || k.isZero()) return nullptr;
        std::vector<Exptree*> items;
        BigInt r = BigInt::isqrt(n);
        for (BigInt i = -r; i <= r; i = i + BigInt(1)) {
            BigInt p = i.pow(k);
            if (p == n) {
                std::vector<Exptree*> pair;
                pair.push_back(numNode(i));
                pair.push_back(mkNum(Rational(1)));
                items.push_back(mkFuncVec(op::LIST, std::move(pair)));
            }
        }
        freeTree(args[0]);
        freeTree(args[1]);
        return mkFuncVec(op::LIST, std::move(items));
    }
    return nullptr;
}

} // namespace CAS
