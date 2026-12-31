/** @file /src/groebner.cpp
 *  @brief Multivariate polynomials and Buchberger Groebner basis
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
#include "cas/groebner.hpp"

#include <algorithm>
#include <utility>

#include "cas/simplify.hpp"

namespace CAS {

namespace {

std::vector<int> monoLcm(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> r(a.size(), 0);
    for (size_t i = 0; i < a.size(); ++i) r[i] = std::max(a[i], b[i]);
    return r;
}

bool monoDivides(const std::vector<int>& a, const std::vector<int>& b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] > b[i]) return false;
    return true;
}

std::vector<int> monoSub(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> r(a.size(), 0);
    for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] - b[i];
    return r;
}

/// a * x^shift
MPoly monoShift(const MPoly& a, const std::vector<int>& shift, const Rational& coeff) {
    MPoly r;
    if (coeff.isZero()) return r;
    for (const auto& kv : a.terms) {
        std::vector<int> e(kv.first.size(), 0);
        for (size_t i = 0; i < e.size(); ++i) e[i] = kv.first[i] + shift[i];
        r.terms[e] = kv.second * coeff;
    }
    r.normalize();
    return r;
}

/// in-place p -= shift * g * factor
void subMulShift(MPoly& p, const MPoly& g, const Rational& factor,
                 const std::vector<int>& shift) {
    for (const auto& kv : g.terms) {
        std::vector<int> e(kv.first.size(), 0);
        for (size_t i = 0; i < e.size(); ++i) e[i] = kv.first[i] + shift[i];
        auto it = p.terms.find(e);
        Rational val = kv.second * factor;
        if (it == p.terms.end()) {
            if (!val.isZero()) p.terms[e] = -val;
        } else {
            it->second -= val;
            if (it->second.isZero()) p.terms.erase(it);
        }
    }
}

/// multivariate division remainder of f by G
MPoly polyReduce(const MPoly& f, const std::vector<MPoly>& G) {
    MPoly p = f;
    MPoly r;
    int guard = 0;
    while (!p.terms.empty() && guard++ < 100000) {
        auto lead = p.terms.begin();
        const std::vector<int> lm = lead->first;
        const Rational lc = lead->second;
        bool reduced = false;
        for (const MPoly& g : G) {
            if (g.terms.empty()) continue;
            const auto& gl = *g.terms.begin();
            if (monoDivides(gl.first, lm)) {
                Rational factor = lc / gl.second;
                std::vector<int> shift = monoSub(lm, gl.first);
                p.terms.erase(p.terms.begin());
                subMulShift(p, g, factor, shift);
                reduced = true;
                break;
            }
        }
        if (!reduced) {
            r.terms[lm] = lc;
            p.terms.erase(p.terms.begin());
        }
    }
    r.normalize();
    return r;
}

MPoly sPoly(const MPoly& f, const MPoly& g) {
    if (f.terms.empty() || g.terms.empty()) return MPoly();
    auto lf = *f.terms.begin();
    auto lg = *g.terms.begin();
    std::vector<int> l = monoLcm(lf.first, lg.first);
    MPoly a = monoShift(f, monoSub(l, lf.first), Rational(1) / lf.second);
    MPoly b = monoShift(g, monoSub(l, lg.first), Rational(1) / lg.second);
    return mpSub(a, b);
}

bool relativelyPrime(const std::vector<int>& a, const std::vector<int>& b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] > 0 && b[i] > 0) return false;
    return true;
}

} // namespace

void MPoly::normalize() {
    for (auto it = terms.begin(); it != terms.end();) {
        if (it->second.isZero()) it = terms.erase(it);
        else ++it;
    }
}

bool MPoly::isOne() const {
    if (terms.size() != 1) return false;
    const auto& kv = *terms.begin();
    if (!kv.second.isOne()) return false;
    for (int e : kv.first)
        if (e != 0) return false;
    return true;
}

MPoly mpAdd(const MPoly& a, const MPoly& b) {
    MPoly r = a;
    for (const auto& kv : b.terms) {
        auto it = r.terms.find(kv.first);
        if (it == r.terms.end()) {
            if (!kv.second.isZero()) r.terms[kv.first] = kv.second;
        } else {
            it->second += kv.second;
            if (it->second.isZero()) r.terms.erase(it);
        }
    }
    return r;
}

MPoly mpSub(const MPoly& a, const MPoly& b) {
    MPoly r = a;
    for (const auto& kv : b.terms) {
        auto it = r.terms.find(kv.first);
        if (it == r.terms.end()) {
            if (!kv.second.isZero()) r.terms[kv.first] = -kv.second;
        } else {
            it->second -= kv.second;
            if (it->second.isZero()) r.terms.erase(it);
        }
    }
    return r;
}

MPoly mpMul(const MPoly& a, const MPoly& b) {
    MPoly r;
    if (a.terms.empty() || b.terms.empty()) return r;
    for (const auto& ka : a.terms) {
        for (const auto& kb : b.terms) {
            std::vector<int> e(ka.first.size(), 0);
            for (size_t i = 0; i < e.size(); ++i) e[i] = ka.first[i] + kb.first[i];
            Rational v = ka.second * kb.second;
            auto it = r.terms.find(e);
            if (it == r.terms.end()) {
                if (!v.isZero()) r.terms[e] = v;
            } else {
                it->second += v;
                if (it->second.isZero()) r.terms.erase(it);
            }
        }
    }
    return r;
}

MPoly mpScale(const MPoly& a, const Rational& c) {
    MPoly r;
    if (c.isZero()) return r;
    for (const auto& kv : a.terms) r.terms[kv.first] = kv.second * c;
    r.normalize();
    return r;
}

MPoly mpMonic(const MPoly& a) {
    if (a.terms.empty()) return a;
    Rational lc = a.terms.begin()->second;
    return mpScale(a, Rational(1) / lc);
}

std::vector<MPoly> groebnerBasis(const std::vector<MPoly>& gens, int nvars) {
    std::vector<MPoly> G;
    for (const MPoly& g : gens) {
        if (g.terms.empty()) continue;
        MPoly m = mpMonic(g);
        // skip duplicates of leading monomial/term
        bool dup = false;
        for (const MPoly& e : G)
            if (e.terms == m.terms) { dup = true; break; }
        if (!dup) G.push_back(m);
    }
    std::vector<std::pair<size_t, size_t>> pairs;
    for (size_t i = 0; i < G.size(); ++i)
        for (size_t j = i + 1; j < G.size(); ++j) pairs.push_back({i, j});
    int guard = 0;
    while (!pairs.empty() && guard++ < 20000) {
        auto pr = pairs.back();
        pairs.pop_back();
        if (pr.first >= G.size() || pr.second >= G.size()) continue;
        const MPoly& fi = G[pr.first];
        const MPoly& fj = G[pr.second];
        if (fi.terms.empty() || fj.terms.empty()) continue;
        if (relativelyPrime(fi.terms.begin()->first, fj.terms.begin()->first)) continue;
        MPoly s = sPoly(fi, fj);
        MPoly r = polyReduce(s, G);
        if (!r.terms.empty()) {
            r = mpMonic(r);
            size_t idx = G.size();
            G.push_back(r);
            for (size_t k = 0; k < idx; ++k) pairs.push_back({k, idx});
        }
        (void)nvars;
    }
    // interreduce: drop polys whose LM is divisible by another LM, then reduce
    std::vector<MPoly> minimal;
    for (size_t i = 0; i < G.size(); ++i) {
        if (G[i].terms.empty()) continue;
        bool redundant = false;
        const auto& lmi = G[i].terms.begin()->first;
        for (size_t j = 0; j < G.size(); ++j) {
            if (i == j || G[j].terms.empty()) continue;
            const auto& lmj = G[j].terms.begin()->first;
            if (lmj == lmi) {
                if (j < i) { redundant = true; break; }
                continue;
            }
            if (monoDivides(lmj, lmi)) { redundant = true; break; }
        }
        if (!redundant) minimal.push_back(G[i]);
    }
    std::vector<MPoly> out;
    for (size_t i = 0; i < minimal.size(); ++i) {
        std::vector<MPoly> others;
        for (size_t j = 0; j < minimal.size(); ++j)
            if (j != i) others.push_back(minimal[j]);
        MPoly r = polyReduce(minimal[i], others);
        if (!r.terms.empty()) {
            r = mpMonic(r);
            bool dup = false;
            for (const MPoly& e : out)
                if (e.terms == r.terms) { dup = true; break; }
            if (!dup) out.push_back(r);
        }
    }
    return out;
}

bool toMPoly(const Exptree* e, const std::vector<std::string>& vars, MPoly& out) {
    out = MPoly();
    if (!e) return false;
    int n = (int)vars.size();
    auto unit = [&](int idx) {
        MPoly m;
        std::vector<int> ex(n, 0);
        ex[idx] = 1;
        m.terms[ex] = Rational(1);
        return m;
    };
    if (e->t == Exptree::T::Num) {
        if (!e->num.isZero()) out.terms[std::vector<int>(n, 0)] = e->num;
        return true;
    }
    if (e->t == Exptree::T::Var) {
        for (int i = 0; i < n; ++i) {
            if (vars[i] == e->var) { out = unit(i); return true; }
        }
        return false;
    }
    if (e->t != Exptree::T::Func) return false;
    const std::string& f = e->var;
    if (f == "=" && e->child.size() == 2) {
        MPoly a, b;
        if (!toMPoly(e->child[0], vars, a) || !toMPoly(e->child[1], vars, b)) return false;
        out = mpSub(a, b);
        return true;
    }
    if (f == op::ADD || f == op::SUB) {
        if (e->child.size() != 2) return false;
        MPoly a, b;
        if (!toMPoly(e->child[0], vars, a) || !toMPoly(e->child[1], vars, b)) return false;
        out = (f == op::ADD) ? mpAdd(a, b) : mpSub(a, b);
        return true;
    }
    if (f == op::NEG && e->child.size() == 1) {
        if (!toMPoly(e->child[0], vars, out)) return false;
        out = mpScale(out, Rational(-1));
        return true;
    }
    if (f == op::MUL) {
        MPoly acc;
        acc.terms[std::vector<int>(n, 0)] = Rational(1);
        for (const Exptree* ch : e->child) {
            MPoly a;
            if (!toMPoly(ch, vars, a)) return false;
            acc = mpMul(acc, a);
        }
        out = acc;
        return true;
    }
    if (f == op::DIV && e->child.size() == 2) {
        if (!isNum(e->child[1]) || e->child[1]->num.isZero()) return false;
        if (!toMPoly(e->child[0], vars, out)) return false;
        out = mpScale(out, Rational(1) / e->child[1]->num);
        return true;
    }
    if (f == op::POW && e->child.size() == 2) {
        if (!isNum(e->child[1]) || !e->child[1]->num.isInt() || e->child[1]->num.isNeg()) return false;
        int64_t k = e->child[1]->num.num.toInt64();
        if (k > 1000) return false;
        MPoly base;
        if (!toMPoly(e->child[0], vars, base)) return false;
        MPoly acc;
        acc.terms[std::vector<int>(n, 0)] = Rational(1);
        while (k > 0) {
            if (k & 1) acc = mpMul(acc, base);
            k >>= 1;
            if (k) base = mpMul(base, base);
        }
        out = acc;
        return true;
    }
    return false;
}

Exptree* fromMPoly(const MPoly& p, const std::vector<std::string>& vars) {
    if (p.terms.empty()) return mkNum(0);
    Exptree* sum = nullptr;
    for (const auto& kv : p.terms) {
        Exptree* term = mkNum(kv.second);
        for (size_t i = 0; i < vars.size(); ++i) {
            int e = kv.first[i];
            if (e <= 0) continue;
            Exptree* v = mkVar(vars[i]);
            Exptree* fac = e == 1 ? v : mkFunc(op::POW, {v, mkNum((int64_t)e)});
            if (isNum(term) && term->num.isOne()) {
                g_pool().free(term);
                term = fac;
            } else {
                term = mkFunc(op::MUL, {term, fac});
            }
        }
        sum = sum ? mkFunc(op::ADD, {sum, term}) : term;
    }
    return sum ? sum : mkNum(0);
}

Exptree* simplifyGroebnerHook(const std::string& f, const std::vector<Exptree*>& args) {
    if (f != op::GROEBNER || args.size() != 2) return nullptr;
    Exptree* polyList = args[0];
    Exptree* varList = args[1];
    if (polyList->t != Exptree::T::Func || polyList->var != op::LIST) return nullptr;
    if (varList->t != Exptree::T::Func || varList->var != op::LIST) return nullptr;
    std::vector<std::string> vars;
    for (Exptree* v : varList->child) {
        if (v->t != Exptree::T::Var) return nullptr;
        vars.push_back(v->var);
    }
    if (vars.empty()) return nullptr;
    std::vector<MPoly> gens;
    for (Exptree* pe : polyList->child) {
        MPoly mp;
        if (!toMPoly(pe, vars, mp)) return nullptr;
        if (!mp.terms.empty()) gens.push_back(mp);
    }
    std::vector<MPoly> basis = groebnerBasis(gens, (int)vars.size());
    if (basis.empty()) {
        std::vector<Exptree*> items;
        Exptree* res = mkFuncVec(op::LIST, std::move(items));
        for (Exptree* a : args) freeTree(a);
        return res;
    }
    std::vector<Exptree*> items;
    for (const MPoly& g : basis) items.push_back(simplify(fromMPoly(g, vars)));
    Exptree* res = mkFuncVec(op::LIST, std::move(items));
    for (Exptree* a : args) freeTree(a);
    return res;
}

} // namespace CAS
