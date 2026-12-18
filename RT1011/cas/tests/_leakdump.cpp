/** @file /tests/_leakdump.cpp
 *  @brief Pool introspection helper shared by the memory diagnostics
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
#include <set>

// the pool internals are private; the diagnostics need to look at the slots
#define private public
#define protected public
#include "cas/exptree.hpp"
#include "cas/printer.hpp"
#undef private
#undef protected

using namespace CAS;

/// print every slot that is still marked as occupied
void dumpLeaks() {
    ExptreePool& pool = g_pool();
    if (!pool.slots_) return;
    std::set<const void*> seen;
    for (size_t i = 0; i < pool.size_; ++i) {
        if (pool.slots_[i].used) {
            const Exptree* n = &pool.slots_[i].node;
            if (seen.count(n)) continue;
            std::printf("LEAK slot %zu: %s\n", i, printTree(n).c_str());
        }
    }
}

/// number of slots that are currently occupied
size_t countUsedSlots() {
    ExptreePool& pool = g_pool();
    size_t c = 0;
    for (size_t i = 0; i < pool.size_; ++i)
        if (pool.slots_[i].used) ++c;
    return c;
}
