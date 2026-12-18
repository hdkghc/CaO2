/** @file /src/bigint.cpp
 *  @brief Binary-limb big integer implementation for the CAS module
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
#include "cas/bigint.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace CAS {

static void trimVec(LimbVec& v) {
    while (!v.empty() && v.back() == 0) v.pop_back();
}

BigInt::BigInt(int64_t v) {
    if (v == 0) return;
    sign_ = v < 0 ? -1 : 1;
    uint64_t m = v < 0 ? (uint64_t)(-(v + 1)) + 1ull : (uint64_t)v;
    if (m >> 32) {
        mag_.push_back((uint32_t)m);
        mag_.push_back((uint32_t)(m >> 32));
    } else {
        mag_.push_back((uint32_t)m);
    }
}

BigInt::BigInt(const std::string& dec) {
    // parse decimal string; accepts optional sign, ignores leading whitespace
    size_t pos = 0;
    bool neg = false;
    while (pos < dec.size() && (dec[pos] == ' ' || dec[pos] == '\t')) pos++;
    if (pos < dec.size() && (dec[pos] == '+' || dec[pos] == '-')) {
        neg = dec[pos] == '-';
        pos++;
    }
    static const uint64_t pow10[10] = {1ull,        10ull,       100ull,      1000ull,
                                       10000ull,    100000ull,   1000000ull,  10000000ull,
                                       100000000ull, 1000000000ull};
    bool any = false;
    while (pos < dec.size() && dec[pos] >= '0' && dec[pos] <= '9') {
        uint64_t chunk = 0;
        int cnt = 0;
        while (pos < dec.size() && cnt < 9 && dec[pos] >= '0' && dec[pos] <= '9') {
            chunk = chunk * 10 + (uint64_t)(dec[pos] - '0');
            pos++;
            cnt++;
        }
        any = true;
        // acc = acc * 10^cnt + chunk
        if (!mag_.empty()) {
            // multiply magnitude by 10^cnt (cnt <= 9, single 64-bit constant)
            LimbVec c(mag_.size() + 2, 0);
            uint64_t carry = 0;
            for (size_t i = 0; i < mag_.size(); ++i) {
                uint64_t cur = (uint64_t)mag_[i] * pow10[cnt] + carry;
                c[i] = (uint32_t)cur;
                carry = cur >> 32;
            }
            c[mag_.size()] = (uint32_t)carry;
            trimVec(c);
            mag_.swap(c);
        } else {
            sign_ = 1;
        }
        // add chunk
        uint64_t carry2 = chunk;
        for (size_t idx = 0; idx < mag_.size() && carry2; ++idx) {
            uint64_t cur = (uint64_t)mag_[idx] + carry2;
            mag_[idx] = (uint32_t)cur;
            carry2 = cur >> 32;
        }
        if (carry2) mag_.push_back((uint32_t)carry2);
        trimVec(mag_);
    }
    trim();
    if (neg && !mag_.empty()) sign_ = -1;
    (void)any;
}

const BigInt BigInt::zero() { return BigInt(); }
const BigInt BigInt::one() { return BigInt((int64_t)1); }

void BigInt::trim() {
    trimVec(mag_);
    if (mag_.empty()) sign_ = 0;
}

int BigInt::cmpMag(const LimbVec& a, const LimbVec& b) const {
    if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
    for (size_t i = a.size(); i > 0; --i) {
        if (a[i - 1] != b[i - 1]) return a[i - 1] < b[i - 1] ? -1 : 1;
    }
    return 0;
}

LimbVec BigInt::addMag(const LimbVec& a, const LimbVec& b) const {
    const LimbVec& lo = a.size() < b.size() ? a : b;
    const LimbVec& hi = a.size() < b.size() ? b : a;
    LimbVec r;
    r.reserve(hi.size() + 1);
    uint64_t carry = 0;
    for (size_t i = 0; i < hi.size(); ++i) {
        uint64_t cur = (uint64_t)hi[i] + carry + (i < lo.size() ? lo[i] : 0);
        r.push_back((uint32_t)cur);
        carry = cur >> 32;
    }
    if (carry) r.push_back((uint32_t)carry);
    return r;
}

LimbVec BigInt::subMag(const LimbVec& a, const LimbVec& b) const {
    // requires |a| >= |b|
    LimbVec r;
    r.reserve(a.size());
    int64_t borrow = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        int64_t cur = (int64_t)a[i] - borrow - (i < b.size() ? (int64_t)b[i] : 0);
        if (cur < 0) {
            cur += ((int64_t)1 << 32);
            borrow = 1;
        } else {
            borrow = 0;
        }
        r.push_back((uint32_t)cur);
    }
    trimVec(r);
    return r;
}

LimbVec BigInt::mulMag(const LimbVec& a, const LimbVec& b) const {
    if (a.empty() || b.empty()) return {};
    LimbVec c(a.size() + b.size(), 0);
    for (size_t i = 0; i < a.size(); ++i) {
        uint64_t carry = 0;
        for (size_t j = 0; j < b.size(); ++j) {
            uint64_t cur = (uint64_t)a[i] * b[j] + c[i + j] + carry;
            c[i + j] = (uint32_t)cur;
            carry = cur >> 32;
        }
        size_t k = i + b.size();
        while (carry) {
            uint64_t cur = (uint64_t)c[k] + carry;
            c[k] = (uint32_t)cur;
            carry = cur >> 32;
            k++;
        }
    }
    trimVec(c);
    return c;
}

void BigInt::shlLimbs(LimbVec& v, int s) {
    if (s == 0) return;
    uint32_t carry = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        uint32_t nc = v[i] >> (32 - s);
        v[i] = (v[i] << s) | carry;
        carry = nc;
    }
    if (carry) v.push_back(carry);
}

void BigInt::shrLimbs(LimbVec& v, int s) {
    if (s == 0) return;
    for (size_t i = 0; i < v.size(); ++i) {
        uint32_t nc = i + 1 < v.size() ? (v[i + 1] << (32 - s)) : 0;
        v[i] = (v[i] >> s) | nc;
    }
    trimVec(v);
}

void BigInt::divmodMag(const LimbVec& u, const LimbVec& v, LimbVec& q, LimbVec& r) const {
    // Knuth algorithm D (Hacker's Delight divmnu variant), base 2^32
    const uint64_t B = 0x100000000ull;
    int n = (int)v.size(), m = (int)u.size() - n;
    if (n == 1) {
        q.assign(u.size(), 0);
        uint64_t k = 0;
        for (int j = (int)u.size() - 1; j >= 0; --j) {
            uint64_t cur = (k << 32) | u[j];
            q[j] = (uint32_t)(cur / v[0]);
            k = cur % v[0];
        }
        trimVec(q);
        r.assign(1, (uint32_t)k);
        trimVec(r);
        return;
    }
    if (m < 0) {
        q.clear();
        r = u;
        trimVec(r);
        return;
    }

    // normalize so that the top limb of the divisor has its high bit set
    int s = 0;
    uint32_t top = v[n - 1];
    while (!(top & 0x80000000u)) {
        top <<= 1;
        s++;
    }

    LimbVec vn = v;
    if (s) shlLimbs(vn, s);
    LimbVec un(u.size() + 1, 0);
    for (size_t i = 0; i < u.size(); ++i) un[i] = u[i];
    if (s) shlLimbs(un, s);

    q.assign(m + 1, 0);
    for (int j = m; j >= 0; --j) {
        uint64_t num = ((uint64_t)un[j + n] << 32) | un[j + n - 1];
        uint64_t qhat = num / vn[n - 1];
        uint64_t rhat = num % vn[n - 1];
        while (qhat >= B || qhat * vn[n - 2] > (rhat << 32) + un[j + n - 2]) {
            qhat--;
            rhat += vn[n - 1];
            if (rhat >= B) break;
        }
        // multiply and subtract
        int64_t k = 0;
        for (int i = 0; i < n; ++i) {
            uint64_t p = qhat * vn[i];
            int64_t t = (int64_t)un[i + j] - k - (int64_t)(p & 0xFFFFFFFFu);
            un[i + j] = (uint32_t)t;
            k = (int64_t)(p >> 32) - (t >> 32);
        }
        int64_t t = (int64_t)un[j + n] - k;
        un[j + n] = (uint32_t)t;
        q[j] = (uint32_t)qhat;
        if (t < 0) {
            // add back (rare, probability ~2/B)
            q[j]--;
            uint64_t carry = 0;
            for (int i = 0; i < n; ++i) {
                uint64_t sum = (uint64_t)un[i + j] + vn[i] + carry;
                un[i + j] = (uint32_t)sum;
                carry = sum >> 32;
            }
            un[j + n] = (uint32_t)((uint64_t)un[j + n] + carry);
        }
    }
    trimVec(q);
    r.clear();
    for (int i = 0; i < n; ++i) r.push_back(un[i]);
    if (s) shrLimbs(r, s);
    trimVec(r);
}

BigInt BigInt::operator-() const {
    BigInt r = *this;
    if (r.sign_ != 0) r.sign_ = (int8_t)-r.sign_;
    return r;
}

BigInt BigInt::abs() const {
    BigInt r = *this;
    if (r.sign_ < 0) r.sign_ = 1;
    return r;
}

BigInt BigInt::operator+(const BigInt& rhs) const {
    if (nan_ || rhs.nan_) {
        BigInt r;
        r.setNaN();
        return r;
    }
    if (inf_ || rhs.inf_) {
        if (inf_ && rhs.inf_ && sign_ != rhs.sign_) {
            BigInt r;
            r.setNaN();
            return r;
        }
        return inf_ ? *this : rhs;
    }
    BigInt r;
    if (sign_ == 0) return rhs;
    if (rhs.sign_ == 0) return *this;
    if (sign_ == rhs.sign_) {
        r.mag_ = addMag(mag_, rhs.mag_);
        r.sign_ = sign_;
    } else {
        int c = cmpMag(mag_, rhs.mag_);
        if (c == 0) return BigInt();
        if (c > 0) {
            r.mag_ = subMag(mag_, rhs.mag_);
            r.sign_ = sign_;
        } else {
            r.mag_ = subMag(rhs.mag_, mag_);
            r.sign_ = rhs.sign_;
        }
    }
    r.trim();
    return r;
}

BigInt BigInt::operator-(const BigInt& rhs) const { return *this + (-rhs); }

BigInt BigInt::operator*(const BigInt& rhs) const {
    if (nan_ || rhs.nan_) {
        BigInt r;
        r.setNaN();
        return r;
    }
    if (inf_ || rhs.inf_) {
        if (isZero() || rhs.isZero()) {
            BigInt r;
            r.setNaN();
            return r;
        }
        BigInt r;
        r.setInf();
        if ((sign_ < 0) != (rhs.sign_ < 0)) r.sign_ = -1;
        return r;
    }
    BigInt r;
    if (sign_ == 0 || rhs.sign_ == 0) return r;
    r.mag_ = mulMag(mag_, rhs.mag_);
    r.sign_ = (int8_t)(sign_ * rhs.sign_);
    r.trim();
    return r;
}

void BigInt::divmod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r) {
    q = BigInt();
    r = BigInt();
    if (a.nan_ || b.nan_ || b.inf_) {
        q.setNaN();
        r.setNaN();
        return;
    }
    if (a.inf_) {
        q = a;
        r.setNaN();
        return;
    }
    if (a.isZero()) {
        if (b.isZero()) q.setNaN();
        return;
    }
    if (b.isZero()) {
        BigInt w;
        w.setInf();
        q = w;
        r.setNaN();
        return;
    }
    BigInt qq;
    qq.divmodMag(a.mag_, b.mag_, qq.mag_, r.mag_);
    qq.sign_ = (int8_t)(a.sign_ * b.sign_);
    qq.trim();
    r.sign_ = a.sign_;
    r.trim();
    q = qq;
}

BigInt BigInt::operator/(const BigInt& rhs) const {
    BigInt q, r;
    divmod(*this, rhs, q, r);
    return q;
}

BigInt BigInt::operator%(const BigInt& rhs) const {
    BigInt q, r;
    divmod(*this, rhs, q, r);
    return r;
}

BigInt& BigInt::operator+=(const BigInt& rhs) {
    *this = *this + rhs;
    return *this;
}
BigInt& BigInt::operator-=(const BigInt& rhs) {
    *this = *this - rhs;
    return *this;
}
BigInt& BigInt::operator*=(const BigInt& rhs) {
    *this = *this * rhs;
    return *this;
}

bool BigInt::operator==(const BigInt& rhs) const {
    if (nan_ || rhs.nan_) return false;
    if (inf_ || rhs.inf_) return inf_ == rhs.inf_ && sign_ == rhs.sign_;
    if (mag_.empty() && rhs.mag_.empty()) return true;
    return sign_ == rhs.sign_ && mag_ == rhs.mag_;
}

bool BigInt::operator<(const BigInt& rhs) const {
    if (nan_ || rhs.nan_) return false;
    if (inf_ || rhs.inf_) {
        if (inf_ && rhs.inf_) return sign_ < rhs.sign_;
        return inf_ ? (sign_ < 0) : (rhs.sign_ > 0);
    }
    if (sign_ != rhs.sign_) return sign_ < rhs.sign_;
    if (sign_ == 0) return false;
    int c = cmpMag(mag_, rhs.mag_);
    return sign_ > 0 ? c < 0 : c > 0;
}

BigInt BigInt::pow(const BigInt& e) const {
    if (nan_ || e.nan_) {
        BigInt r;
        r.setNaN();
        return r;
    }
    if (e.inf_) {
        if (isInf() || isZero()) {
            BigInt r;
            r.setNaN();
            return r;
        }
        if (*this == BigInt((int64_t)1) || *this == BigInt((int64_t)-1)) return BigInt((int64_t)1);
        if (e.isNeg()) return BigInt();  // x^-inf = 0
        BigInt r;
        r.setInf();
        return r;
    }
    if (isInf()) {
        if (e.isZero()) return BigInt((int64_t)1);  // x^0 = 1 for every x
        if (e.isNeg()) return BigInt();
        return *this;
    }
    if (e.sign_ < 0) return BigInt();  // calculator semantics: negative exponent -> 0
    if (e.mag_.size() > 2) {
        BigInt r;
        r.setInf();
        if (sign_ < 0 && !(e.mag_[0] & 1)) r.sign_ = 1;
        return r;
    }
    uint64_t ex = 0;
    for (size_t i = e.mag_.size(); i > 0; --i) ex = (ex << 32) | e.mag_[i - 1];
    if (ex == 0) return BigInt((int64_t)1);
    if (ex == 1) return *this;
    BigInt base = *this, result((int64_t)1);
    while (ex) {
        if (ex & 1) result = result * base;
        base = base * base;
        ex >>= 1;
    }
    return result;
}

BigInt BigInt::isqrt(const BigInt& n) {
    if (n.isNaN() || n.isZero()) return BigInt();
    if (n.isInf() || n.sign_ < 0) {
        BigInt r;
        r.setNaN();
        return r;
    }
    if (n.mag_.size() == 1) {
        uint64_t x = n.mag_[0];
        uint64_t r0 = (uint64_t)std::sqrt((double)x);
        while (r0 * r0 > x) r0--;
        while ((r0 + 1) * (r0 + 1) <= x) r0++;
        return BigInt((int64_t)r0);
    }
    // Newton iteration: r_{k+1} = (r_k + n/r_k) / 2, seeded at 2^(ceil(bits/2))
    BigInt r((int64_t)1);
    r.mag_.assign((n.bitLen() + 1) / 2 / 32 + 1, 0);
    r.mag_.back() = 1u << ((n.bitLen() + 1) / 2 % 32);
    if (r.mag_.back() == 0) { r.mag_.pop_back(); r.mag_.push_back(1); }
    r.sign_ = 1;
    BigInt prev;
    for (;;) {
        BigInt nr = (r + n / r) / BigInt((int64_t)2);
        if (nr >= r) {
            // converged / oscillating: verify floor
            while (nr * nr > n) nr = nr - BigInt((int64_t)1);
            return nr;
        }
        prev = r;
        r = nr;
        (void)prev;
    }
}

BigInt BigInt::gcd(const BigInt& a, const BigInt& b) {
    if (a.isNaN() || b.isNaN() || a.isInf() || b.isInf()) {
        BigInt r;
        r.setNaN();
        return r;
    }
    BigInt x = a, y = b;
    if (x.sign_ < 0) x.sign_ = 1;
    if (y.sign_ < 0) y.sign_ = 1;
    while (!y.isZero()) {
        BigInt q, rr;
        divmod(x, y, q, rr);
        x = y;
        y = rr;
    }
    return x;
}

std::vector<BigInt> BigInt::divisors(const BigInt& n) {
    std::vector<BigInt> out;
    if (n.isNaN() || n.isInf() || n.isZero()) return out;
    BigInt lim = isqrt(n);
    BigInt i((int64_t)1);
    for (; i <= lim; i += BigInt((int64_t)1)) {
        if ((n % i).isZero()) {
            out.push_back(i);
            BigInt d = n / i;
            if (!(d == i)) out.push_back(d);
        }
    }
    return out;
}

size_t BigInt::bitLen() const {
    if (mag_.empty()) return 0;
    size_t bits = (mag_.size() - 1) * 32;
    uint32_t top = mag_.back();
    while (top) {
        bits++;
        top >>= 1;
    }
    return bits;
}

std::string BigInt::toString() const {
    if (nan_) return "nan";
    if (inf_) return (sign_ < 0 ? "-inf" : "inf");
    if (mag_.empty()) return "0";
    // repeatedly divide the magnitude by 10^9, collecting remainders
    const uint64_t CHUNK = 1000000000ull;
    std::vector<uint32_t> chunks;
    LimbVec cur = mag_;
    while (!cur.empty()) {
        uint64_t k = 0;
        LimbVec q(cur.size(), 0);
        for (size_t j = cur.size(); j > 0; --j) {
            uint64_t num = (k << 32) | cur[j - 1];
            q[j - 1] = (uint32_t)(num / CHUNK);
            k = num % CHUNK;
        }
        trimVec(q);
        chunks.push_back((uint32_t)k);
        cur.swap(q);
    }
    std::string s;
    if (sign_ < 0) s += '-';
    for (size_t i = chunks.size(); i > 0; --i) {
        char buf[16];
        if (i == chunks.size()) snprintf(buf, sizeof buf, "%u", chunks[i - 1]);
        else snprintf(buf, sizeof buf, "%09u", chunks[i - 1]);
        s += buf;
    }
    return s;
}

int64_t BigInt::toInt64() const {
    if (mag_.empty() || nan_ || inf_) return 0;
    if (mag_.size() > 2) return sign_ < 0 ? INT64_MIN : INT64_MAX;
    int64_t v = 0;
    for (size_t i = mag_.size(); i > 0; --i) {
        v = v * ((int64_t)1 << 32) + (int64_t)mag_[i - 1];
    }
    return sign_ < 0 ? -v : v;
}

} // namespace CAS
