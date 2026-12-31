/** @file src/circuit.cpp
 *  @brief Analog circuit simulation: closed-form helpers + MNA solvers
 *  @author hdkghc
 *  @version 0.2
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
#include "cao2/circuit/circuit.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace cao2 {
namespace circuit {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEps = 1e-14;
constexpr double kThermalVoltage = 0.025852;  // kT/q at 300 K
constexpr double kGmin = 1e-12;               // junction conductance floor (convergence aid)

bool validNode(int node, int nodeCount) { return node >= 0 && node <= nodeCount; }

// Dense Gaussian elimination with partial pivoting on A*x = b.
// Returns false when the matrix is (numerically) singular.
bool solveDense(std::vector<std::vector<double>>& A, std::vector<double>& b,
                std::vector<double>& x) {
    const int n = static_cast<int>(b.size());
    x.assign(static_cast<std::size_t>(n), 0.0);
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::fabs(A[col][col]);
        for (int r = col + 1; r < n; ++r) {
            const double v = std::fabs(A[r][col]);
            if (v > best) {
                best = v;
                piv = r;
            }
        }
        if (best <= kEps) return false;
        if (piv != col) {
            std::swap(A[piv], A[col]);
            std::swap(b[piv], b[col]);
        }
        const double diag = A[col][col];
        for (int r = col + 1; r < n; ++r) {
            const double factor = A[r][col] / diag;
            if (factor == 0.0) continue;
            A[r][col] = 0.0;
            for (int c = col + 1; c < n; ++c) A[r][c] -= factor * A[col][c];
            b[r] -= factor * b[col];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double sum = b[r];
        for (int c = r + 1; c < n; ++c) sum -= A[r][c] * x[c];
        x[r] = sum / A[r][r];
    }
    return true;
}

bool solveDenseComplex(std::vector<std::vector<std::complex<double>>>& A,
                       std::vector<std::complex<double>>& b,
                       std::vector<std::complex<double>>& x) {
    const int n = static_cast<int>(b.size());
    using C = std::complex<double>;
    x.assign(static_cast<std::size_t>(n), C(0.0, 0.0));
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(A[col][col]);
        for (int r = col + 1; r < n; ++r) {
            const double v = std::abs(A[r][col]);
            if (v > best) {
                best = v;
                piv = r;
            }
        }
        if (best <= kEps) return false;
        if (piv != col) {
            std::swap(A[piv], A[col]);
            std::swap(b[piv], b[col]);
        }
        const C diag = A[col][col];
        for (int r = col + 1; r < n; ++r) {
            const C factor = A[r][col] / diag;
            if (std::abs(factor) == 0.0) continue;
            A[r][col] = C(0.0, 0.0);
            for (int c = col + 1; c < n; ++c) A[r][c] -= factor * A[col][c];
            b[r] -= factor * b[col];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        C sum = b[r];
        for (int c = r + 1; c < n; ++c) sum -= A[r][c] * x[c];
        x[r] = sum / A[r][r];
    }
    return true;
}

bool validateElements(const std::vector<Element>& elements, int nodeCount) {
    if (nodeCount < 0) return false;
    for (std::size_t i = 0; i < elements.size(); ++i) {
        const Element& e = elements[i];
        if (!validNode(e.nodeA, nodeCount) || !validNode(e.nodeB, nodeCount)) return false;
        if (!std::isfinite(e.value) || !std::isfinite(e.phaseDeg)) return false;
        switch (e.type) {
        case ElementType::Resistor:
        case ElementType::Capacitor:
        case ElementType::Inductor:
            if (!(e.value > 0.0)) return false;
            break;
        case ElementType::VoltageSource:
        case ElementType::CurrentSource:
            break;
        case ElementType::Vcvs:
        case ElementType::Vccs:
            if (!validNode(e.ctrlA, nodeCount) || !validNode(e.ctrlB, nodeCount)) return false;
            break;
        case ElementType::Cccs:
        case ElementType::Ccvs: {
            if (e.ctrlElem < 0 || static_cast<std::size_t>(e.ctrlElem) >= elements.size())
                return false;
            if (elements[static_cast<std::size_t>(e.ctrlElem)].type != ElementType::VoltageSource)
                return false;
            break;
        }
        case ElementType::Diode:
            if (!(e.diodeIs > 0.0) || !(e.diodeN > 0.0) || !std::isfinite(e.diodeIs) ||
                !std::isfinite(e.diodeN))
                return false;
            break;
        }
    }
    return true;
}

int countBranches(const std::vector<Element>& elements, bool includeInductors) {
    int n = 0;
    for (const Element& e : elements) {
        if (e.type == ElementType::VoltageSource || e.type == ElementType::Vcvs ||
            e.type == ElementType::Ccvs)
            ++n;
        else if (includeInductors && e.type == ElementType::Inductor)
            ++n;
    }
    return n;
}

// MNA unknown index of each element's branch current (-1 when none).
std::vector<int> branchIndices(const std::vector<Element>& elements, bool includeInductors,
                               int nodeCount) {
    std::vector<int> idx(elements.size(), -1);
    int next = nodeCount;
    for (std::size_t i = 0; i < elements.size(); ++i) {
        const Element& e = elements[i];
        if (e.type == ElementType::VoltageSource || e.type == ElementType::Vcvs ||
            e.type == ElementType::Ccvs || (includeInductors && e.type == ElementType::Inductor))
            idx[i] = next++;
    }
    return idx;
}

// Stamp a conductance y between nodes a and b into A (real).
void stampConductance(std::vector<std::vector<double>>& A, int a, int b, double y) {
    if (a > 0) A[a - 1][a - 1] += y;
    if (b > 0) A[b - 1][b - 1] += y;
    if (a > 0 && b > 0) {
        A[a - 1][b - 1] -= y;
        A[b - 1][a - 1] -= y;
    }
}

// Stamp a complex admittance y between nodes a and b into A.
void stampConductance(std::vector<std::vector<std::complex<double>>>& A, int a, int b,
                      std::complex<double> y) {
    if (a > 0) A[a - 1][a - 1] += y;
    if (b > 0) A[b - 1][b - 1] += y;
    if (a > 0 && b > 0) {
        A[a - 1][b - 1] -= y;
        A[b - 1][a - 1] -= y;
    }
}

// Inject current `i` into node a and out of node b (real RHS).
void injectCurrent(std::vector<double>& rhs, int a, int b, double i) {
    if (a > 0) rhs[a - 1] += i;
    if (b > 0) rhs[b - 1] -= i;
}

// Stamp a voltage-source-style branch (also used for VCVS/CCVS/inductor short):
// branch current leaves node a into the source; constraint row is v(a)-v(b) = rhs.
void stampBranch(std::vector<std::vector<double>>& A, std::vector<double>& rhs, int idx,
                 int a, int b, double value) {
    if (a > 0) A[a - 1][idx] += 1.0;
    if (b > 0) A[b - 1][idx] -= 1.0;
    if (a > 0) A[idx][a - 1] += 1.0;
    if (b > 0) A[idx][b - 1] -= 1.0;
    rhs[idx] = value;
}

// VCCS stamping: current nodeA->nodeB = gm * (v(ctrlA) - v(ctrlB)).
void stampVccs(std::vector<std::vector<double>>& A, int a, int b, int ctrlA, int ctrlB,
               double gm) {
    if (a > 0 && ctrlA > 0) A[a - 1][ctrlA - 1] += gm;
    if (a > 0 && ctrlB > 0) A[a - 1][ctrlB - 1] -= gm;
    if (b > 0 && ctrlA > 0) A[b - 1][ctrlA - 1] -= gm;
    if (b > 0 && ctrlB > 0) A[b - 1][ctrlB - 1] += gm;
}

void stampVccs(std::vector<std::vector<std::complex<double>>>& A, int a, int b, int ctrlA,
               int ctrlB, double gm) {
    using C = std::complex<double>;
    if (a > 0 && ctrlA > 0) A[a - 1][ctrlA - 1] += C(gm, 0.0);
    if (a > 0 && ctrlB > 0) A[a - 1][ctrlB - 1] -= C(gm, 0.0);
    if (b > 0 && ctrlA > 0) A[b - 1][ctrlA - 1] -= C(gm, 0.0);
    if (b > 0 && ctrlB > 0) A[b - 1][ctrlB - 1] += C(gm, 0.0);
}

// Evaluate an independent source waveform at time t (used by transientSolve).
double sourceValueAt(const Element& e, double t) {
    switch (e.waveform) {
    case Waveform::Dc:
        return e.value;
    case Waveform::Sine:
        return e.sineOffset + e.sineAmplitude * std::sin(2.0 * kPi * e.sineFreq * t);
    case Waveform::Pulse: {
        const double v1 = e.pulseV1;
        const double v2 = e.pulseV2;
        const double tr = e.pulseRise > 0.0 ? e.pulseRise : 0.0;
        const double tf = e.pulseFall > 0.0 ? e.pulseFall : 0.0;
        const double pw = e.pulseWidth > 0.0 ? e.pulseWidth : 0.0;
        if (t < e.pulseDelay) return v1;
        double tt = t - e.pulseDelay;
        if (e.pulsePeriod > 0.0) tt = std::fmod(tt, e.pulsePeriod);
        if (tr > 0.0 && tt < tr) return v1 + (v2 - v1) * (tt / tr);
        if (tt < tr + pw) return v2;
        if (tf > 0.0 && tt < tr + pw + tf) return v2 + (v1 - v2) * ((tt - tr - pw) / tf);
        return v1;
    }
    }
    return e.value;
}

} // namespace

const char* version() { return "circuit-0.3"; }

// ============================================================================
// Basic analog helpers
// ============================================================================

double seriesResistance(const std::vector<double>& ohms) {
    double sum = 0.0;
    for (double r : ohms) {
        if (r < 0.0 || !std::isfinite(r)) return 0.0;
        sum += r;
    }
    return sum;
}

double parallelResistance(const std::vector<double>& ohms) {
    double inv = 0.0;
    for (double r : ohms) {
        if (r <= 0.0) return 0.0;
        inv += 1.0 / r;
    }
    return inv ? 1.0 / inv : 0.0;
}

double parallelCapacitance(const std::vector<double>& farads) {
    double sum = 0.0;
    for (double c : farads) {
        if (c < 0.0 || !std::isfinite(c)) return 0.0;
        sum += c;
    }
    return sum;
}

double seriesCapacitance(const std::vector<double>& farads) {
    double inv = 0.0;
    for (double c : farads) {
        if (c <= 0.0) return 0.0;
        inv += 1.0 / c;
    }
    return inv ? 1.0 / inv : 0.0;
}

double seriesInductance(const std::vector<double>& henries) {
    double sum = 0.0;
    for (double l : henries) {
        if (l < 0.0 || !std::isfinite(l)) return 0.0;
        sum += l;
    }
    return sum;
}

double parallelInductance(const std::vector<double>& henries) {
    double inv = 0.0;
    for (double l : henries) {
        if (l <= 0.0) return 0.0;
        inv += 1.0 / l;
    }
    return inv ? 1.0 / inv : 0.0;
}

double voltageDivider(double vin, double r1, double r2) {
    return (r1 + r2 == 0.0) ? 0.0 : vin * r2 / (r1 + r2);
}

double currentDivider(double itotal, double r1, double r2) {
    if (r1 <= 0.0 || r2 <= 0.0) return 0.0;
    return itotal * r2 / (r1 + r2);
}

double dcPower(double v, double i) { return v * i; }

double rmsFromPeak(double peak) { return peak / std::sqrt(2.0); }

double rcStep(double v, double r, double c, double t) {
    if (r <= 0.0 || c <= 0.0) return 0.0;
    return v * (1.0 - std::exp(-t / (r * c)));
}

double rcDischarge(double v0, double r, double c, double t) {
    if (r <= 0.0 || c <= 0.0) return 0.0;
    return v0 * std::exp(-t / (r * c));
}

double rlStep(double v, double r, double l, double t) {
    if (r <= 0.0 || l <= 0.0) return 0.0;
    return (v / r) * (1.0 - std::exp(-r * t / l));
}

double rlDecay(double i0, double r, double l, double t) {
    if (r <= 0.0 || l <= 0.0) return 0.0;
    return i0 * std::exp(-r * t / l);
}

double rcTimeConstant(double r, double c) {
    if (r <= 0.0 || c <= 0.0) return 0.0;
    return r * c;
}

double rlTimeConstant(double r, double l) {
    if (r <= 0.0 || l <= 0.0) return 0.0;
    return l / r;
}

double capacitiveReactance(double c, double f) {
    if (c <= 0.0 || f <= 0.0) return 0.0;
    return 1.0 / (2.0 * kPi * f * c);
}

double inductiveReactance(double l, double f) {
    if (l < 0.0 || f <= 0.0) return 0.0;
    return 2.0 * kPi * f * l;
}

double impedance(double r, double f, double c, double l) {
    const double xc = capacitiveReactance(c, f);
    const double xl = inductiveReactance(l, f);
    const double x = xl - xc;
    return std::sqrt(r * r + x * x);
}

double impedancePhaseDeg(double r, double f, double c, double l) {
    const double xc = capacitiveReactance(c, f);
    const double xl = inductiveReactance(l, f);
    return std::atan2(xl - xc, r) * 180.0 / kPi;
}

std::complex<double> impedanceComplex(double r, double f, double c, double l) {
    const double xc = capacitiveReactance(c, f);
    const double xl = inductiveReactance(l, f);
    return std::complex<double>(r, xl - xc);
}

double resonantFrequency(double l, double c) {
    if (l <= 0.0 || c <= 0.0) return 0.0;
    return 1.0 / (2.0 * kPi * std::sqrt(l * c));
}

double seriesRlcDampingRatio(double r, double l, double c) {
    if (r < 0.0 || l <= 0.0 || c <= 0.0) return 0.0;
    return (r / 2.0) * std::sqrt(c / l);
}

double seriesRlcQuality(double r, double l, double c) {
    if (r <= 0.0 || l <= 0.0 || c <= 0.0) return 0.0;
    return (1.0 / r) * std::sqrt(l / c);
}

double parallelRlcQuality(double r, double l, double c) {
    if (r <= 0.0 || l <= 0.0 || c <= 0.0) return 0.0;
    return r * std::sqrt(c / l);
}

double cutoffFrequencyRC(double r, double c) {
    if (r <= 0.0 || c <= 0.0) return 0.0;
    return 1.0 / (2.0 * kPi * r * c);
}

double cutoffFrequencyRL(double r, double l) {
    if (r <= 0.0 || l <= 0.0) return 0.0;
    return r / (2.0 * kPi * l);
}

namespace {

// clamped exponent argument for the Shockley law (avoids overflow)
double diodeExponentArgument(double v, double ideality) {
    const double a = v / (ideality * kThermalVoltage);
    if (a > 40.0) return 40.0;
    if (a < -40.0) return -40.0;
    return a;
}

} // namespace

double diodeCurrent(double v, double saturationCurrent, double ideality) {
    if (ideality <= 0.0) return 0.0;
    return saturationCurrent * (std::exp(diodeExponentArgument(v, ideality)) - 1.0);
}

double diodeConductance(double v, double saturationCurrent, double ideality) {
    if (ideality <= 0.0) return 0.0;
    return (saturationCurrent / (ideality * kThermalVoltage)) *
           std::exp(diodeExponentArgument(v, ideality));
}

// ============================================================================
// Element factories
// ============================================================================

Element resistor(int a, int b, double ohms) {
    Element e;
    e.type = ElementType::Resistor;
    e.nodeA = a;
    e.nodeB = b;
    e.value = ohms;
    return e;
}

Element capacitor(int a, int b, double farads) {
    Element e;
    e.type = ElementType::Capacitor;
    e.nodeA = a;
    e.nodeB = b;
    e.value = farads;
    return e;
}

Element inductor(int a, int b, double henries) {
    Element e;
    e.type = ElementType::Inductor;
    e.nodeA = a;
    e.nodeB = b;
    e.value = henries;
    return e;
}

Element voltageSource(int a, int b, double volts) {
    Element e;
    e.type = ElementType::VoltageSource;
    e.nodeA = a;
    e.nodeB = b;
    e.value = volts;
    return e;
}

Element currentSource(int a, int b, double amps) {
    Element e;
    e.type = ElementType::CurrentSource;
    e.nodeA = a;
    e.nodeB = b;
    e.value = amps;
    return e;
}

Element vcvs(int a, int b, int ctrlA, int ctrlB, double gain) {
    Element e;
    e.type = ElementType::Vcvs;
    e.nodeA = a;
    e.nodeB = b;
    e.ctrlA = ctrlA;
    e.ctrlB = ctrlB;
    e.value = gain;
    return e;
}

Element vccs(int a, int b, int ctrlA, int ctrlB, double gm) {
    Element e;
    e.type = ElementType::Vccs;
    e.nodeA = a;
    e.nodeB = b;
    e.ctrlA = ctrlA;
    e.ctrlB = ctrlB;
    e.value = gm;
    return e;
}

Element cccs(int a, int b, int ctrlElem, double gain) {
    Element e;
    e.type = ElementType::Cccs;
    e.nodeA = a;
    e.nodeB = b;
    e.ctrlElem = ctrlElem;
    e.value = gain;
    return e;
}

Element ccvs(int a, int b, int ctrlElem, double rm) {
    Element e;
    e.type = ElementType::Ccvs;
    e.nodeA = a;
    e.nodeB = b;
    e.ctrlElem = ctrlElem;
    e.value = rm;
    return e;
}

Element diode(int a, int b, double saturationCurrent, double ideality) {
    Element e;
    e.type = ElementType::Diode;
    e.nodeA = a;
    e.nodeB = b;
    e.diodeIs = saturationCurrent;
    e.diodeN = ideality;
    return e;
}

// ============================================================================
// DC operating point (MNA)
// ============================================================================

namespace {

// Solve one linearised DC MNA system. diodeVoltages holds the assumed diode
// voltages in element order among Diode elements.
bool solveDcSystem(const std::vector<Element>& elements, int nodeCount,
                   const std::vector<double>& diodeVoltages, std::vector<double>& out) {
    const int branchCount = countBranches(elements, true);
    const int size = nodeCount + branchCount;
    std::vector<std::vector<double>> A(static_cast<std::size_t>(size),
                                       std::vector<double>(static_cast<std::size_t>(size), 0.0));
    std::vector<double> rhs(static_cast<std::size_t>(size), 0.0);
    const std::vector<int> branchIdx = branchIndices(elements, true, nodeCount);
    std::size_t diodeIndex = 0;

    for (std::size_t i = 0; i < elements.size(); ++i) {
        const Element& e = elements[i];
        switch (e.type) {
        case ElementType::Resistor:
            stampConductance(A, e.nodeA, e.nodeB, 1.0 / e.value);
            break;
        case ElementType::Capacitor:
            break;  // open circuit in DC
        case ElementType::Inductor:
            // ideal short: v(a) - v(b) = 0 with an explicit branch current
            stampBranch(A, rhs, branchIdx[i], e.nodeA, e.nodeB, 0.0);
            break;
        case ElementType::VoltageSource:
            stampBranch(A, rhs, branchIdx[i], e.nodeA, e.nodeB, e.value);
            break;
        case ElementType::CurrentSource:
            injectCurrent(rhs, e.nodeA, e.nodeB, e.value);
            break;
        case ElementType::Vcvs: {
            const int idx = branchIdx[i];
            if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
            if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
            if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
            if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
            if (e.ctrlA > 0) A[idx][e.ctrlA - 1] -= e.value;
            if (e.ctrlB > 0) A[idx][e.ctrlB - 1] += e.value;
            rhs[idx] = 0.0;
            break;
        }
        case ElementType::Vccs:
            stampVccs(A, e.nodeA, e.nodeB, e.ctrlA, e.ctrlB, e.value);
            break;
        case ElementType::Cccs: {
            const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
            if (e.nodeA > 0) A[e.nodeA - 1][bi] += e.value;
            if (e.nodeB > 0) A[e.nodeB - 1][bi] -= e.value;
            break;
        }
        case ElementType::Ccvs: {
            const int idx = branchIdx[i];
            const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
            if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
            if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
            if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
            if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
            A[idx][bi] -= e.value;
            rhs[idx] = 0.0;
            break;
        }
        case ElementType::Diode: {
            const double vd = diodeVoltages[diodeIndex++];
            const double gr = diodeConductance(vd, e.diodeIs, e.diodeN);
            const double ir = diodeCurrent(vd, e.diodeIs, e.diodeN);
            stampConductance(A, e.nodeA, e.nodeB, gr + kGmin);
            injectCurrent(rhs, e.nodeA, e.nodeB, gr * vd - ir);
            break;
        }
        }
    }

    std::vector<double> x;
    if (!solveDense(A, rhs, x)) return false;

    out.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    for (int n = 1; n <= nodeCount; ++n) out[static_cast<std::size_t>(n)] = x[n - 1];
    return true;
}

} // namespace

std::vector<double> dcSolve(const std::vector<Element>& elements, int nodeCount) {
    if (!validateElements(elements, nodeCount)) return {};

    std::size_t diodeCount = 0;
    for (const Element& e : elements)
        if (e.type == ElementType::Diode) ++diodeCount;

    std::vector<double> diodeV(diodeCount, 0.0);
    std::vector<double> out;
    if (diodeCount == 0) {
        if (!solveDcSystem(elements, nodeCount, diodeV, out)) return {};
        return out;
    }

    // Newton-Raphson on the Shockley junctions (damped update for robustness)
    for (int iter = 0; iter < 100; ++iter) {
        if (!solveDcSystem(elements, nodeCount, diodeV, out)) return {};
        double maxDiff = 0.0;
        double maxV = 0.0;
        for (int n = 1; n <= nodeCount; ++n)
            maxV = std::max(maxV, std::fabs(out[static_cast<std::size_t>(n)]));
        std::size_t k = 0;
        for (const Element& e : elements) {
            if (e.type != ElementType::Diode) continue;
            const double vnew = out[static_cast<std::size_t>(e.nodeA)] -
                                out[static_cast<std::size_t>(e.nodeB)];
            maxDiff = std::max(maxDiff, std::fabs(vnew - diodeV[k]));
            ++k;
        }
        if (maxDiff <= 1e-9 * (1.0 + maxV)) return out;
        k = 0;
        for (const Element& e : elements) {
            if (e.type != ElementType::Diode) continue;
            const double vnew = out[static_cast<std::size_t>(e.nodeA)] -
                                out[static_cast<std::size_t>(e.nodeB)];
            double delta = vnew - diodeV[k];
            if (delta > 0.5) delta = 0.5;
            else if (delta < -0.5) delta = -0.5;
            diodeV[k] += delta;
            ++k;
        }
    }
    return {};
}

// ============================================================================
// AC steady state (complex MNA)
// ============================================================================

std::vector<std::complex<double>> acSolve(const std::vector<Element>& elements,
                                          int nodeCount, double freq) {
    using C = std::complex<double>;
    if (!(freq > 0.0) || !std::isfinite(freq)) return {};
    if (!validateElements(elements, nodeCount)) return {};

    const double w = 2.0 * kPi * freq;
    const int branchCount = countBranches(elements, false);
    const int size = nodeCount + branchCount;
    std::vector<std::vector<C>> A(static_cast<std::size_t>(size),
                                  std::vector<C>(static_cast<std::size_t>(size), C(0.0, 0.0)));
    std::vector<C> rhs(static_cast<std::size_t>(size), C(0.0, 0.0));
    const std::vector<int> branchIdx = branchIndices(elements, false, nodeCount);

    auto phasor = [](double mag, double phaseDeg) {
        const double rad = phaseDeg * kPi / 180.0;
        return C(mag * std::cos(rad), mag * std::sin(rad));
    };

    for (std::size_t i = 0; i < elements.size(); ++i) {
        const Element& e = elements[i];
        switch (e.type) {
        case ElementType::Resistor:
            stampConductance(A, e.nodeA, e.nodeB, C(1.0 / e.value, 0.0));
            break;
        case ElementType::Capacitor:
            stampConductance(A, e.nodeA, e.nodeB, C(0.0, w * e.value));
            break;
        case ElementType::Inductor:
            stampConductance(A, e.nodeA, e.nodeB, C(0.0, -1.0 / (w * e.value)));
            break;
        case ElementType::Diode:
            return {};  // nonlinear device: linearise it into a resistor first
        case ElementType::VoltageSource: {
            const int idx = branchIdx[i];
            if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
            if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
            if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
            if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
            rhs[idx] = phasor(e.value, e.phaseDeg);
            break;
        }
        case ElementType::CurrentSource: {
            const C ph = phasor(e.value, e.phaseDeg);
            if (e.nodeA > 0) rhs[e.nodeA - 1] += ph;
            if (e.nodeB > 0) rhs[e.nodeB - 1] -= ph;
            break;
        }
        case ElementType::Vcvs: {
            const int idx = branchIdx[i];
            if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
            if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
            if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
            if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
            if (e.ctrlA > 0) A[idx][e.ctrlA - 1] -= e.value;
            if (e.ctrlB > 0) A[idx][e.ctrlB - 1] += e.value;
            rhs[idx] = C(0.0, 0.0);
            break;
        }
        case ElementType::Vccs:
            stampVccs(A, e.nodeA, e.nodeB, e.ctrlA, e.ctrlB, e.value);
            break;
        case ElementType::Cccs: {
            const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
            const C g(e.value, 0.0);
            if (e.nodeA > 0) A[e.nodeA - 1][bi] += g;
            if (e.nodeB > 0) A[e.nodeB - 1][bi] -= g;
            break;
        }
        case ElementType::Ccvs: {
            const int idx = branchIdx[i];
            const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
            if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
            if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
            if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
            if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
            A[idx][bi] -= C(e.value, 0.0);
            rhs[idx] = C(0.0, 0.0);
            break;
        }
        }
    }

    std::vector<C> x;
    if (!solveDenseComplex(A, rhs, x)) return {};

    std::vector<C> out(static_cast<std::size_t>(nodeCount) + 1, C(0.0, 0.0));
    for (int n = 1; n <= nodeCount; ++n) out[static_cast<std::size_t>(n)] = x[n - 1];
    return out;
}

// ============================================================================
// Transient analysis (companion models, fixed step)
// ============================================================================

TransientResult transientSolve(const std::vector<Element>& elements, int nodeCount,
                               double dt, int steps, IntegrationMethod method) {
    TransientResult res;
    if (!(dt > 0.0) || !std::isfinite(dt) || steps < 1) return res;
    if (!validateElements(elements, nodeCount)) return res;

    const int branchCount = countBranches(elements, false);
    const int size = nodeCount + branchCount;
    const std::size_t nElem = elements.size();
    const bool trap = (method == IntegrationMethod::Trapezoidal);
    const std::vector<int> branchIdx = branchIndices(elements, false, nodeCount);

    std::size_t diodeCount = 0;
    for (const Element& e : elements)
        if (e.type == ElementType::Diode) ++diodeCount;
    std::vector<double> diodeV(diodeCount, 0.0);

    // Per-element companion state:
    //   capacitor: sV = v(a)-v(b) at previous step, sI = current a->b
    //   inductor : sV = v(a)-v(b) at previous step, sI = current a->b
    std::vector<double> sV(nElem, 0.0);
    std::vector<double> sI(nElem, 0.0);

    res.time.resize(static_cast<std::size_t>(steps) + 1);
    for (int k = 0; k <= steps; ++k) res.time[static_cast<std::size_t>(k)] = k * dt;
    res.nodeVoltages.assign(static_cast<std::size_t>(nodeCount) + 1,
                            std::vector<double>(static_cast<std::size_t>(steps) + 1, 0.0));

    auto nodeVoltageAt = [](const std::vector<double>& x, int node) {
        return (node > 0) ? x[static_cast<std::size_t>(node - 1)] : 0.0;
    };

    for (int step = 1; step <= steps; ++step) {
        const double t = step * dt;
        std::vector<double> x;
        bool converged = (diodeCount == 0);
        const int maxIter = diodeCount ? 100 : 1;

        for (int iter = 0; iter < maxIter; ++iter) {
            std::vector<std::vector<double>> A(static_cast<std::size_t>(size),
                                               std::vector<double>(static_cast<std::size_t>(size), 0.0));
            std::vector<double> rhs(static_cast<std::size_t>(size), 0.0);
            std::size_t diodeIndex = 0;

            for (std::size_t i = 0; i < nElem; ++i) {
                const Element& e = elements[i];
                switch (e.type) {
                case ElementType::Resistor:
                    stampConductance(A, e.nodeA, e.nodeB, 1.0 / e.value);
                    break;
                case ElementType::Capacitor: {
                    const double geq = trap ? 2.0 * e.value / dt : e.value / dt;
                    stampConductance(A, e.nodeA, e.nodeB, geq);
                    const double ieq = trap ? (geq * sV[i] + sI[i]) : (geq * sV[i]);
                    injectCurrent(rhs, e.nodeA, e.nodeB, ieq);
                    break;
                }
                case ElementType::Inductor: {
                    const double geq = trap ? dt / (2.0 * e.value) : dt / e.value;
                    stampConductance(A, e.nodeA, e.nodeB, geq);
                    // i_n = i_{n-1} + geq*v_n (+ geq*v_{n-1} for trapezoidal);
                    // the history current leaves node a, hence negative injection
                    const double ieq = trap ? -(sI[i] + geq * sV[i]) : -sI[i];
                    injectCurrent(rhs, e.nodeA, e.nodeB, ieq);
                    break;
                }
                case ElementType::VoltageSource:
                    stampBranch(A, rhs, branchIdx[i], e.nodeA, e.nodeB, sourceValueAt(e, t));
                    break;
                case ElementType::CurrentSource:
                    injectCurrent(rhs, e.nodeA, e.nodeB, sourceValueAt(e, t));
                    break;
                case ElementType::Vcvs: {
                    const int idx = branchIdx[i];
                    if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
                    if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
                    if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
                    if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
                    if (e.ctrlA > 0) A[idx][e.ctrlA - 1] -= e.value;
                    if (e.ctrlB > 0) A[idx][e.ctrlB - 1] += e.value;
                    rhs[idx] = 0.0;
                    break;
                }
                case ElementType::Vccs:
                    stampVccs(A, e.nodeA, e.nodeB, e.ctrlA, e.ctrlB, e.value);
                    break;
                case ElementType::Cccs: {
                    const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
                    if (e.nodeA > 0) A[e.nodeA - 1][bi] += e.value;
                    if (e.nodeB > 0) A[e.nodeB - 1][bi] -= e.value;
                    break;
                }
                case ElementType::Ccvs: {
                    const int idx = branchIdx[i];
                    const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
                    if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
                    if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
                    if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
                    if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
                    A[idx][bi] -= e.value;
                    rhs[idx] = 0.0;
                    break;
                }
                case ElementType::Diode: {
                    const double vd = diodeV[diodeIndex++];
                    const double gr = diodeConductance(vd, e.diodeIs, e.diodeN);
                    const double ir = diodeCurrent(vd, e.diodeIs, e.diodeN);
                    stampConductance(A, e.nodeA, e.nodeB, gr + kGmin);
                    injectCurrent(rhs, e.nodeA, e.nodeB, gr * vd - ir);
                    break;
                }
                }
            }

            if (!solveDense(A, rhs, x)) return TransientResult{};
            if (diodeCount == 0) {
                converged = true;
                break;
            }

            // Newton convergence check + damped junction update
            double maxDiff = 0.0;
            double maxV = 0.0;
            for (int n = 1; n <= nodeCount; ++n)
                maxV = std::max(maxV, std::fabs(x[static_cast<std::size_t>(n - 1)]));
            std::size_t k = 0;
            for (const Element& e : elements) {
                if (e.type != ElementType::Diode) continue;
                const double vnew = nodeVoltageAt(x, e.nodeA) - nodeVoltageAt(x, e.nodeB);
                maxDiff = std::max(maxDiff, std::fabs(vnew - diodeV[k]));
                ++k;
            }
            if (maxDiff <= 1e-9 * (1.0 + maxV)) {
                converged = true;
                break;
            }
            k = 0;
            for (const Element& e : elements) {
                if (e.type != ElementType::Diode) continue;
                const double vnew = nodeVoltageAt(x, e.nodeA) - nodeVoltageAt(x, e.nodeB);
                double delta = vnew - diodeV[k];
                if (delta > 0.5) delta = 0.5;
                else if (delta < -0.5) delta = -0.5;
                diodeV[k] += delta;
                ++k;
            }
        }
        if (!converged) return TransientResult{};

        for (int n = 1; n <= nodeCount; ++n)
            res.nodeVoltages[static_cast<std::size_t>(n)][static_cast<std::size_t>(step)] =
                x[static_cast<std::size_t>(n - 1)];

        // advance reactive element states
        for (std::size_t i = 0; i < nElem; ++i) {
            const Element& e = elements[i];
            if (e.type != ElementType::Capacitor && e.type != ElementType::Inductor) continue;
            const double va = (e.nodeA > 0) ? x[e.nodeA - 1] : 0.0;
            const double vb = (e.nodeB > 0) ? x[e.nodeB - 1] : 0.0;
            const double vNew = va - vb;
            if (e.type == ElementType::Capacitor) {
                const double geq = trap ? 2.0 * e.value / dt : e.value / dt;
                const double iNew = trap ? (geq * (vNew - sV[i]) - sI[i])
                                         : (geq * (vNew - sV[i]));
                sV[i] = vNew;
                sI[i] = iNew;
            } else {
                const double geq = trap ? dt / (2.0 * e.value) : dt / e.value;
                const double iNew = trap ? (sI[i] + geq * (vNew + sV[i]))
                                         : (sI[i] + geq * vNew);
                sV[i] = vNew;
                sI[i] = iNew;
            }
        }
    }

    res.ok = true;
    return res;
}

// ============================================================================
// Thevenin equivalent
// ============================================================================

TheveninResult thevenin(const std::vector<Element>& elements, int nodeCount,
                        int outA, int outB) {
    TheveninResult res;
    if (!validNode(outA, nodeCount) || !validNode(outB, nodeCount) || outA == outB) return res;
    if (!validateElements(elements, nodeCount)) return res;

    const std::vector<double> open = dcSolve(elements, nodeCount);
    if (open.empty()) return res;
    res.vth = open[static_cast<std::size_t>(outA)] - open[static_cast<std::size_t>(outB)];

    // deactivate independent sources: voltage sources -> short, current sources -> open
    std::vector<Element> dead;
    dead.reserve(elements.size() + 1);
    for (const Element& e : elements) {
        if (e.type == ElementType::VoltageSource) {
            Element shorted = e;
            shorted.value = 0.0;
            dead.push_back(shorted);
        } else if (e.type == ElementType::CurrentSource) {
            // open: omitted
        } else {
            dead.push_back(e);
        }
    }
    // apply a 1 A test current into outA and out of outB: v(outA)-v(outB) = Rth
    dead.push_back(currentSource(outA, outB, 1.0));
    const std::vector<double> test = dcSolve(dead, nodeCount);
    if (test.empty()) return res;
    res.rth = test[static_cast<std::size_t>(outA)] - test[static_cast<std::size_t>(outB)];
    res.ok = true;
    return res;
}

} // namespace circuit
} // namespace cao2
