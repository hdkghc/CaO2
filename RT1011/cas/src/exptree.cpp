/** @file /src/exptree.cpp
 *  @brief Expression tree pool and node factory implementation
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
#include <cstdio>
#include "cas/exptree.hpp"

#include <cstdlib>
#include <new>
#include <cstdint>
#include <cstddef>

namespace CAS {

namespace {
    void* (*cas_alloc)(size_t) = [](size_t n) { return std::malloc(n); };
    void (*cas_release)(void*) = [](void* p) { std::free(p); };
}

void ExptreePool::setBacking(void* (*m)(size_t), void (*f)(void*)) {
    if (m) cas_alloc = m;
    if (f) cas_release = f;
}

ExptreePool::ExptreePool(size_t size) : size_(size) {
    slots_ = static_cast<Slot*>(cas_alloc(size_ * sizeof(Slot)));
    if (!slots_) throw std::bad_alloc();
    // build the free list: every slot starts available
    for (size_t i = 0; i < size_; ++i) {
        // placement-new each slot; nodes start empty
        new (&slots_[i].node) Exptree();
        slots_[i].used = false;
        slots_[i].next = (i + 1 < size_) ? static_cast<uint32_t>(i + 1) : UINT32_MAX;
    }
    freeHead_ = size_ ? 0 : UINT32_MAX;
}

ExptreePool::~ExptreePool() {
    for (size_t i = 0; i < size_; ++i) {
        slots_[i].node.~Exptree();
    }
    cas_release(slots_);
}

Exptree* ExptreePool::allocate() {
    // free list: O(1) allocation, no linear scan over the slots
    if (freeHead_ != UINT32_MAX) {
        uint32_t idx = freeHead_;
        freeHead_ = slots_[idx].next;
        slots_[idx].used = true;
        used_++;
        Exptree* n = &slots_[idx].node;
        n->t = Exptree::T::Null;
        n->num = Rational();
        n->var.clear();
        n->child.clear();
        return n;
    }
    // pool exhausted: fall back to real heap (PSRAM on RT1011)
    heapFallback_ = true;
    Exptree* n = new Exptree();
    return n;
}

void ExptreePool::free(Exptree* node) {
    if (!node) return;
    // nodes created by the pool live inside slots_; heap nodes are beyond
    if (slots_) {
        uintptr_t off = (uintptr_t)node - (uintptr_t)&slots_[0].node;
        if (off < size_ * sizeof(Slot) && off % sizeof(Slot) == offsetof(Slot, node)) {
#ifdef POOL_DBG
            {
                size_t idx = off / sizeof(Slot);
                if (!slots_[idx].used)
                    fprintf(stderr, "[pool] DOUBLE FREE slot %zu\n", idx);
            }
#endif
            size_t idx = off / sizeof(Slot);
            if (!slots_[idx].used) {
                // double free: the slot is already on the free list. Pushing
                // it again would create a cycle in the free list and hand the
                // same slot out twice, so the push is skipped.
#ifdef POOL_DBG
                fprintf(stderr, "[pool] DOUBLE FREE slot %zu\n", idx);
#endif
                return;
            }
            slots_[idx].used = false;
            node->child.clear();
            node->var.clear();
            // push the slot back onto the free list (O(1))
            slots_[idx].next = freeHead_;
            freeHead_ = static_cast<uint32_t>(idx);
            if (used_ > 0) used_--;
            return;
        }
    }
    delete node;
    if (used_ > 0) used_--;
}

ExptreePool& g_pool() {
    static ExptreePool pool;
    return pool;
}

Exptree* mkNum(Rational v) {
    Exptree* n = g_pool().allocate();
    n->t = Exptree::T::Num;
    n->num = std::move(v);
    return n;
}

Exptree* mkNum(int64_t v) { return mkNum(Rational(v)); }

Exptree* mkVar(const std::string& name) {
    Exptree* n = g_pool().allocate();
    n->t = Exptree::T::Var;
    n->var = name;
    return n;
}

Exptree* mkFunc(const std::string& name, std::initializer_list<Exptree*> args) {
    Exptree* n = g_pool().allocate();
    n->t = Exptree::T::Func;
    n->var = name;
    for (Exptree* a : args) n->child.push_back(a);
    return n;
}

Exptree* mkFuncVec(const std::string& name, std::vector<Exptree*> args) {
    Exptree* n = g_pool().allocate();
    n->t = Exptree::T::Func;
    n->var = name;
    n->child = std::move(args);
    return n;
}

Exptree* cloneTree(const Exptree* n) {
    if (!n) return nullptr;
    Exptree* c = g_pool().allocate();
    c->t = n->t;
    c->num = n->num;
    c->var = n->var;
    for (const Exptree* ch : n->child) c->child.push_back(cloneTree(ch));
    return c;
}

namespace {

/// FNV-1a mixing step
inline uint64_t hashMix(uint64_t h, uint64_t v) {
    h ^= v;
    h *= 0x100000001b3ull;
    return h;
}

/// hash of a byte range (string content)
inline uint64_t hashBytes(const std::string& s, uint64_t h) {
    for (char c : s) h = hashMix(h, (uint64_t)(unsigned char)c);
    return hashMix(h, 0xffu);  // terminator
}

} // namespace

bool sameTree(const Exptree* a, const Exptree* b) {
    if (a == b) return true;
    if (!a || !b) return false;
    if (a->t != b->t) return false;
    switch (a->t) {
        case Exptree::T::Num:
            return a->num == b->num;
        case Exptree::T::Var:
            return a->var == b->var;
        case Exptree::T::Func: {
            if (a->var != b->var) return false;
            if (a->child.size() != b->child.size()) return false;
            for (size_t i = 0; i < a->child.size(); ++i)
                if (!sameTree(a->child[i], b->child[i])) return false;
            return true;
        }
        default:
            return true;
    }
}

uint64_t treeHash(const Exptree* n) {
    uint64_t h = 0x100000001b3ull;
    switch (n->t) {
        case Exptree::T::Num: {
            h = hashMix(h, 1);
            h = hashMix(h, (uint64_t)n->num.num.toInt64());
            h = hashMix(h, (uint64_t)n->num.den.toInt64());
            break;
        }
        case Exptree::T::Var:
            h = hashMix(h, 2);
            h = hashBytes(n->var, h);
            break;
        case Exptree::T::Func:
            h = hashMix(h, 3);
            h = hashBytes(n->var, h);
            h = hashMix(h, (uint64_t)n->child.size());
            for (const Exptree* ch : n->child) h = hashMix(h, treeHash(ch));
            break;
        default:
            h = hashMix(h, 0);
            break;
    }
    return h;
}

void freeTree(Exptree* n) {
    if (!n) return;
    for (Exptree* ch : n->child) freeTree(ch);
    n->child.clear();
    g_pool().free(n);
}

bool isNum(const Exptree* n) { return n && n->t == Exptree::T::Num; }
bool isVar(const Exptree* n, const char* name) { return n && n->t == Exptree::T::Var && n->var == name; }

} // namespace CAS
