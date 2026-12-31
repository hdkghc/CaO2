/** @file /include/cas/bigint.hpp
 *  @brief Arbitrary-precision integer with binary limbs for the CAS module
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
#ifndef _CAS_BIGINT_HPP_
#define _CAS_BIGINT_HPP_

#include <cstdint>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace CAS {

/**
 *  @class LimbVec
 *  @brief Little-endian limb vector with inline storage for small values.
 *  @details Most integers in a calculator fit into 64 bits (two 32-bit limbs).
 *           Storing those inline removes one heap allocation per number,
 *           which is the dominant memory cost on the MCU: every expression
 *           node carries two BigInts and the pool pre-builds thousands of
 *           them. Larger values spill into a heap vector.
 */
class LimbVec {
    public:
        static constexpr size_t kInline = 2;

        LimbVec() = default;
        LimbVec(size_t n, uint32_t v) { assign(n, v); }
        LimbVec(const LimbVec& o) { copyFrom(o); }
        LimbVec(LimbVec&& o) noexcept { steal(o); }
        LimbVec& operator=(const LimbVec& o) {
            if (this != &o) copyFrom(o);
            return *this;
        }
        LimbVec& operator=(LimbVec&& o) noexcept {
            if (this != &o) steal(o);
            return *this;
        }
        ~LimbVec() { delete[] over_; }

        size_t size() const { return size_; }
        bool empty() const { return size_ == 0; }
        uint32_t& operator[](size_t i) { return i < kInline ? inl_[i] : over_[i - kInline]; }
        uint32_t operator[](size_t i) const { return i < kInline ? inl_[i] : over_[i - kInline]; }
        uint32_t& back() { return (*this)[size_ - 1]; }
        uint32_t back() const { return (*this)[size_ - 1]; }
        /// contiguous view of the limbs; nullptr when the value spans the
        /// inline window and the heap (use operator[] instead)
        const uint32_t* data() const { return size_ <= kInline ? inl_ : nullptr; }
        uint32_t* data() { return size_ <= kInline ? inl_ : nullptr; }
        const uint32_t* begin() const { return data(); }
        uint32_t* begin() { return data(); }
        const uint32_t* end() const { return data() ? data() + size_ : nullptr; }
        uint32_t* end() { return data() ? data() + size_ : nullptr; }

        void clear() {
            size_ = 0;
            inl_[0] = inl_[1] = 0;
            if (over_) { delete[] over_; over_ = nullptr; }
            overCap_ = 0;
            overUsed_ = 0;   // must follow over_/overCap_: a stale count
                              // makes growOverflow() read the freed array
        }
        void pop_back() {
            if (!size_) return;
            --size_;
            if (size_ >= kInline) {
                // the dropped element was the last overflow entry
                --overUsed_;
            } else if (size_ == kInline - 1) {
                // the dropped element was the second inline slot
                inl_[kInline - 1] = 0;
            }
        }
        void push_back(uint32_t v) {
            if (size_ < kInline) {
                inl_[size_++] = v;
            } else {
                if (overUsed_ + 1 > overCap_) growOverflow(overUsed_ + 1);
                over_[overUsed_++] = v;
                ++size_;
            }
        }
        void assign(size_t n, uint32_t v) {
            clear();
            for (size_t i = 0; i < n; ++i) push_back(v);
        }
        void assign(const uint32_t* p, size_t n) {
            clear();
            for (size_t i = 0; i < n; ++i) push_back(p[i]);
        }
        void assign(const uint32_t* first, const uint32_t* last) {
            clear();
            for (const uint32_t* p = first; p != last; ++p) push_back(*p);
        }        void reserve(size_t n) {
            if (n > kInline) growOverflow(n - kInline);
        }
        void resize(size_t n, uint32_t v = 0) {
            while (size_ > n) pop_back();
            while (size_ < n) push_back(v);
        }
        void swap(LimbVec& o) {
            // swap the inline window, the heap and the size atomically
            uint32_t t0 = inl_[0], t1 = inl_[1];
            inl_[0] = o.inl_[0];
            inl_[1] = o.inl_[1];
            o.inl_[0] = t0;
            o.inl_[1] = t1;
            std::swap(over_, o.over_);
            std::swap(overCap_, o.overCap_);
            std::swap(overUsed_, o.overUsed_);
            size_t ts = size_;
            size_ = o.size_;
            o.size_ = ts;
        }
        bool operator==(const LimbVec& o) const {
            if (size_ != o.size_) return false;
            for (size_t i = 0; i < size_; ++i)
                if ((*this)[i] != o[i]) return false;
            return true;
        }

    private:
        /// copy every limb individually (the source may be partly inline)
        void copyFrom(const LimbVec& o) {
            clear();
            overCap_ = 0;
            size_ = o.size_;
            for (size_t i = 0; i < o.size_; ++i) {
                if (i < kInline) {
                    inl_[i] = o[i];
                } else {
                    if (overUsed_ + 1 > overCap_) growOverflow(overUsed_ + 1);
                    over_[overUsed_++] = o[i];
                }
            }
        }

        /// take over the contents of o (leaving o empty)
        void steal(LimbVec& o) {
            size_ = o.size_;
            inl_[0] = o.inl_[0];
            inl_[1] = o.inl_[1];
            over_ = o.over_;
            overCap_ = o.overCap_;
            overUsed_ = o.overUsed_;
            o.over_ = nullptr;
            o.overCap_ = 0;
            o.overUsed_ = 0;
            o.size_ = 0;
            o.inl_[0] = o.inl_[1] = 0;
        }

        /// ensure the overflow array can hold n entries
        void growOverflow(size_t n) {
            if (n <= overCap_) return;
            size_t cap = overCap_ ? (size_t)overCap_ * 2 : 4;
            while (cap < n) cap *= 2;
            uint32_t* p = new uint32_t[cap];
            for (size_t i = 0; i < overUsed_; ++i) p[i] = over_[i];
            delete[] over_;
            over_ = p;
            overCap_ = cap;
        }

        uint32_t inl_[kInline] = {0, 0};
        uint16_t size_ = 0;          ///< number of valid limbs (bounded by 64k)
        uint16_t overUsed_ = 0;      ///< limbs stored in the overflow array
        uint16_t overCap_ = 0;       ///< capacity of the overflow array
        uint32_t* over_ = nullptr;   ///< limbs beyond the inline capacity
};

/**
 *  @class BigInt
 *  @brief Arbitrary-precision signed integer, magnitude stored as
 *         little-endian 32-bit limbs (base 2^32).
 *  @details Replaces the previous base-100 BCD representation. Binary limbs
 *           make add/sub ~16x, mul/div much faster, and allow textbook
 *           Knuth algorithm D division plus Euclidean GCD without
 *           repeated subtraction.
 *           Special states: infinity (+/-) and NaN are kept as flags so
 *           calculator semantics (1/0 = inf) survive unchanged.
 */
class BigInt {
    public:
        BigInt() = default;
        BigInt(int64_t v);
        explicit BigInt(const std::string& dec);

        static const BigInt zero();
        static const BigInt one();

        bool isInf() const { return inf_; }
        bool isNaN() const { return nan_; }
        bool isNeg() const { return sign_ < 0; }
        bool isZero() const { return !inf_ && !nan_ && mag_.empty(); }
        bool isOne() const { return !inf_ && !nan_ && sign_ == 1 && mag_.size() == 1 && mag_[0] == 1; }
        bool isNegOne() const { return !inf_ && !nan_ && sign_ == -1 && mag_.size() == 1 && mag_[0] == 1; }

        /// 1 if > 0, -1 if < 0, 0 if == 0 (NaN/Inf comparisons report 0)
        int sgn() const { return sign_; }

        void setInf() { inf_ = true; if (sign_ == 0) sign_ = 1; mag_.clear(); }
        void setNaN() { nan_ = true; mag_.clear(); }

        BigInt operator-() const;
        BigInt abs() const;
        BigInt operator+(const BigInt& rhs) const;
        BigInt operator-(const BigInt& rhs) const;
        BigInt operator*(const BigInt& rhs) const;
        BigInt operator/(const BigInt& rhs) const;
        BigInt operator%(const BigInt& rhs) const;
        BigInt& operator+=(const BigInt& rhs);
        BigInt& operator-=(const BigInt& rhs);
        BigInt& operator*=(const BigInt& rhs);

        bool operator==(const BigInt& rhs) const;
        bool operator!=(const BigInt& rhs) const { return !(*this == rhs); }
        bool operator<(const BigInt& rhs) const;
        bool operator>(const BigInt& rhs) const { return rhs < *this; }
        bool operator<=(const BigInt& rhs) const { return !(rhs < *this); }
        bool operator>=(const BigInt& rhs) const { return !(*this < rhs); }

        /// fast exponentiation, negative exponent gives 0 (calculator semantics)
        BigInt pow(const BigInt& e) const;
        /// integer square root (floor), NaN for negative input
        static BigInt isqrt(const BigInt& n);
        static BigInt gcd(const BigInt& a, const BigInt& b);
        /// quotient and remainder, both with the sign of the dividend (C semantics)
        static void divmod(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r);
        /// all positive divisors of |n| (n must be finite, non-NaN)
        static std::vector<BigInt> divisors(const BigInt& n);

        std::string toString() const;
        int64_t toInt64() const;
        /// approximate bit length of magnitude (0 for zero)
        size_t bitLen() const;

    private:
        LimbVec mag_;                ///< little-endian limbs, no leading zero limb
        int8_t sign_ = 0;            ///< -1, 0 or +1 (sign of zero is 0)
        bool inf_ = false;
        bool nan_ = false;

        void trim();
        int cmpMag(const LimbVec& a, const LimbVec& b) const;
        LimbVec addMag(const LimbVec& a, const LimbVec& b) const;
        /// |a| - |b|, requires |a| >= |b|
        LimbVec subMag(const LimbVec& a, const LimbVec& b) const;
        LimbVec mulMag(const LimbVec& a, const LimbVec& b) const;
        void divmodMag(const LimbVec& u, const LimbVec& v, LimbVec& q, LimbVec& r) const;
        static void shlLimbs(LimbVec& v, int s);
        static void shrLimbs(LimbVec& v, int s);
};

} // namespace CAS

#endif // _CAS_BIGINT_HPP_
