/** @file src/circuit.cpp
 *  @brief Analog circuit simulation: closed-form helpers + MNA solvers
 *  @author hdkghc
 *  @version 0.4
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
#include <cstdlib>
#include <cstdio>
#include <utility>
#include <vector>

static bool gCao2SwDebug = std::getenv("CAO2_NEWTON_DEBUG") != nullptr;

namespace cao2 {
namespace circuit {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEps = 1e-14;
constexpr double kThermalVoltage = 0.025852;  // kT/q at 300 K
constexpr double kGmin = 1e-12;               // junction conductance floor (convergence aid)

bool validNode(int node, int nodeCount) { return node >= 0 && node <= nodeCount; }

// Flat row-major dense matrix: one allocation per system instead of n+1
// row vectors, which removes most heap traffic in Newton loops and sweeps.
template <typename T>
struct DenseMatrix {
    int n = 0;
    std::vector<T> data;
    DenseMatrix() = default;
    explicit DenseMatrix(int size)
        : n(size),
          data(static_cast<std::size_t>(size) * static_cast<std::size_t>(size)) {}
    T* operator[](int r) {
        return data.data() + static_cast<std::size_t>(r) * static_cast<std::size_t>(n);
    }
    const T* operator[](int r) const {
        return data.data() + static_cast<std::size_t>(r) * static_cast<std::size_t>(n);
    }
    void swapRows(int a, int b) {
        if (a == b || n <= 0) return;
        T* ra = (*this)[a];
        T* rb = (*this)[b];
        for (int c = 0; c < n; ++c) std::swap(ra[c], rb[c]);
    }
};

// Dense Gaussian elimination with partial pivoting on A*x = b.
// Returns false when the matrix is (numerically) singular.
bool solveDense(DenseMatrix<double>& A, std::vector<double>& b,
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
            A.swapRows(piv, col);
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

bool solveDenseComplex(DenseMatrix<std::complex<double>>& A,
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
            A.swapRows(piv, col);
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

bool isNonlinear(ElementType t) {
    return t == ElementType::Diode || t == ElementType::Bjt || t == ElementType::Mosfet ||
           t == ElementType::Jfet;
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
        case ElementType::Bjt:
            if (!validNode(e.nodeC, nodeCount)) return false;
            if (!(e.bjtIs > 0.0) || !(e.bjtBf > 0.0) || !(e.bjtBr > 0.0) ||
                !std::isfinite(e.bjtIs) || !std::isfinite(e.bjtBf) || !std::isfinite(e.bjtBr))
                return false;
            break;
        case ElementType::Mosfet:
            if (!validNode(e.nodeC, nodeCount)) return false;
            if (!(e.mosKp > 0.0) || !(e.mosLambda >= 0.0) || !std::isfinite(e.mosVto) ||
                !std::isfinite(e.mosKp) || !std::isfinite(e.mosLambda))
                return false;
            break;
        case ElementType::Jfet:
            if (!validNode(e.nodeC, nodeCount)) return false;
            if (!(e.jfetBeta > 0.0) || !(e.jfetLambda >= 0.0) || !std::isfinite(e.jfetVto) ||
                !std::isfinite(e.jfetBeta) || !std::isfinite(e.jfetLambda))
                return false;
            break;
        case ElementType::Switch:
            if (!validNode(e.ctrlA, nodeCount) || !validNode(e.ctrlB, nodeCount)) return false;
            if (!(e.switchRon > 0.0) || !(e.switchRoff > 0.0) || !(e.switchHys >= 0.0) ||
                !std::isfinite(e.switchVth))
                return false;
            break;
        case ElementType::OpAmp:
            if (!validNode(e.ctrlA, nodeCount) || !validNode(e.ctrlB, nodeCount)) return false;
            break;
        }
    }
    return true;
}

int countBranches(const std::vector<Element>& elements, bool includeInductors) {
    int n = 0;
    for (const Element& e : elements) {
        if (e.type == ElementType::VoltageSource || e.type == ElementType::Vcvs ||
            e.type == ElementType::Ccvs || e.type == ElementType::OpAmp)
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
            e.type == ElementType::Ccvs || e.type == ElementType::OpAmp ||
            (includeInductors && e.type == ElementType::Inductor))
            idx[i] = next++;
    }
    return idx;
}

// Stamp a conductance y between nodes a and b into A (real).
void stampConductance(DenseMatrix<double>& A, int a, int b, double y) {
    if (a > 0) A[a - 1][a - 1] += y;
    if (b > 0) A[b - 1][b - 1] += y;
    if (a > 0 && b > 0) {
        A[a - 1][b - 1] -= y;
        A[b - 1][a - 1] -= y;
    }
}

// Stamp a complex admittance y between nodes a and b into A.
void stampConductance(DenseMatrix<std::complex<double>>& A, int a, int b,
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

// Stamp a voltage-source-style branch (also used for VCVS/CCVS/opamp/inductor short):
// branch current leaves node a into the source; constraint row is v(a)-v(b) = rhs.
void stampBranch(DenseMatrix<double>& A, std::vector<double>& rhs, int idx,
                 int a, int b, double value) {
    if (a > 0) A[a - 1][idx] += 1.0;
    if (b > 0) A[b - 1][idx] -= 1.0;
    if (a > 0) A[idx][a - 1] += 1.0;
    if (b > 0) A[idx][b - 1] -= 1.0;
    rhs[idx] = value;
}

void stampBranchComplex(DenseMatrix<std::complex<double>>& A,
                        std::vector<std::complex<double>>& rhs, int idx, int a, int b,
                        std::complex<double> value) {
    using C = std::complex<double>;
    if (a > 0) A[static_cast<std::size_t>(a - 1)][static_cast<std::size_t>(idx)] += C(1.0, 0.0);
    if (b > 0) A[static_cast<std::size_t>(b - 1)][static_cast<std::size_t>(idx)] -= C(1.0, 0.0);
    if (a > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(a - 1)] += C(1.0, 0.0);
    if (b > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(b - 1)] -= C(1.0, 0.0);
    rhs[static_cast<std::size_t>(idx)] = value;
}

// VCCS stamping: current nodeA->nodeB = gm * (v(ctrlA) - v(ctrlB)).
void stampVccs(DenseMatrix<double>& A, int a, int b, int ctrlA, int ctrlB,
               double gm) {
    if (a > 0 && ctrlA > 0) A[a - 1][ctrlA - 1] += gm;
    if (a > 0 && ctrlB > 0) A[a - 1][ctrlB - 1] -= gm;
    if (b > 0 && ctrlA > 0) A[b - 1][ctrlA - 1] -= gm;
    if (b > 0 && ctrlB > 0) A[b - 1][ctrlB - 1] += gm;
}

void stampVccs(DenseMatrix<std::complex<double>>& A, int a, int b, int ctrlA,
               int ctrlB, double gm) {
    using C = std::complex<double>;
    if (a > 0 && ctrlA > 0) A[a - 1][ctrlA - 1] += C(gm, 0.0);
    if (a > 0 && ctrlB > 0) A[a - 1][ctrlB - 1] -= C(gm, 0.0);
    if (b > 0 && ctrlA > 0) A[b - 1][ctrlA - 1] -= C(gm, 0.0);
    if (b > 0 && ctrlB > 0) A[b - 1][ctrlB - 1] += C(gm, 0.0);
}

} // namespace

// Evaluate an independent source waveform at time t (used by transientSolve).
double sourceValueAt(const Element& e, double t) {
    switch (e.waveform) {
    case Waveform::Dc:
        return e.value;
    case Waveform::Sine:
        return e.sineOffset + e.sineAmplitude * std::sin(2.0 * kPi * e.sineFreq * t);
    case Waveform::Pwl: {
        if (e.pwl.empty()) return e.value;
        if (t <= e.pwl.front().first) return e.pwl.front().second;
        for (std::size_t i = 1; i < e.pwl.size(); ++i) {
            const double t0 = e.pwl[i - 1].first, v0 = e.pwl[i - 1].second;
            const double t1 = e.pwl[i].first, v1 = e.pwl[i].second;
            if (t <= t1) {
                if (!(t1 > t0)) return v1;
                return v0 + (v1 - v0) * ((t - t0) / (t1 - t0));
            }
        }
        return e.pwl.back().second;
    }
    case Waveform::Exp: {
        if (t <= e.expTd1) return e.expV1;
        const double rise = (e.expV2 - e.expV1) *
                            (1.0 - std::exp(-(t - e.expTd1) / std::max(e.expTau1, 1e-30)));
        if (t <= e.expTd2) return e.expV1 + rise;
        const double fall = (e.expV1 - e.expV2) *
                            (1.0 - std::exp(-(t - e.expTd2) / std::max(e.expTau2, 1e-30)));
        return e.expV1 + rise + fall;
    }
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

namespace {

inline double nodeVoltage(const std::vector<double>& nodeV, int node) {
    return (node > 0 && static_cast<std::size_t>(node) < nodeV.size())
               ? nodeV[static_cast<std::size_t>(node)]
               : 0.0;
}

inline double clampExpArg(double a) {
    if (a > 40.0) return 40.0;
    if (a < -40.0) return -40.0;
    return a;
}

// ---------------------------------------------------------------------------
// Nonlinear device evaluation (linearised at a stored device state)
// ---------------------------------------------------------------------------

struct DeviceState {
    double v0 = 0.0;  // diode vd | BJT vbe' | MOSFET/JFET vgs'
    double v1 = 0.0;  // BJT vbc' | MOSFET/JFET vds'
};

struct DeviceEval {
    int n = 0;
    int nodes[3] = {0, 0, 0};
    double vlin[3] = {0.0, 0.0, 0.0};  // virtual terminal voltages of the linearisation point
    double current[3] = {0.0, 0.0, 0.0};  // currents entering element at each terminal
    double jac[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
};

// Device state derived from actual node voltages (state uses "effective"
// voltages so that the core equations are always NPN/NMOS/N-channel).
DeviceState deviceStateFromNodes(const Element& e, const std::vector<double>& nodeV) {
    DeviceState st;
    const double s = e.pnp ? -1.0 : 1.0;
    switch (e.type) {
    case ElementType::Diode:
        st.v0 = nodeVoltage(nodeV, e.nodeA) - nodeVoltage(nodeV, e.nodeB);
        break;
    case ElementType::Bjt:
        st.v0 = s * (nodeVoltage(nodeV, e.nodeB) - nodeVoltage(nodeV, e.nodeC));  // vbe'
        st.v1 = s * (nodeVoltage(nodeV, e.nodeB) - nodeVoltage(nodeV, e.nodeA));  // vbc'
        break;
    case ElementType::Mosfet:
    case ElementType::Jfet:
        st.v0 = s * (nodeVoltage(nodeV, e.nodeB) - nodeVoltage(nodeV, e.nodeC));  // vgs'
        st.v1 = s * (nodeVoltage(nodeV, e.nodeA) - nodeVoltage(nodeV, e.nodeC));  // vds'
        break;
    default:
        break;
    }
    return st;
}

// Level-1 MOSFET core (vds >= 0): returns drain current and derivatives.
void mosCore(double vgs, double vds, double vto, double kp, double lambda, double& id,
             double& gm, double& gds) {
    const double vov = vgs - vto;
    if (vov <= 0.0) {
        id = 0.0;
        gm = 0.0;
        gds = 0.0;
    } else if (vds < vov) {
        const double t = 1.0 + lambda * vds;
        id = kp * (vov * vds - 0.5 * vds * vds) * t;
        gm = kp * vds * t;
        gds = kp * ((vov - vds) * t + (vov * vds - 0.5 * vds * vds) * lambda);
    } else {
        const double t = 1.0 + lambda * vds;
        id = 0.5 * kp * vov * vov * t;
        gm = kp * vov * t;
        gds = 0.5 * kp * vov * vov * lambda;
    }
}

// JFET core (Shockley, vds >= 0, vto usually negative).
void jfetCore(double vgs, double vds, double vto, double beta, double lambda, double& id,
              double& gm, double& gds) {
    const double vov = vgs - vto;
    if (vov <= 0.0) {
        id = 0.0;
        gm = 0.0;
        gds = 0.0;
    } else if (vds < vov) {
        const double t = 1.0 + lambda * vds;
        id = beta * (2.0 * vov * vds - vds * vds) * t;
        gm = 2.0 * beta * vds * t;
        gds = beta * ((2.0 * vov - 2.0 * vds) * t + (2.0 * vov * vds - vds * vds) * lambda);
    } else {
        const double t = 1.0 + lambda * vds;
        id = beta * vov * vov * t;
        gm = 2.0 * beta * vov * t;
        gds = beta * vov * vov * lambda;
    }
}

// Evaluate a nonlinear device at `st`: terminal currents, virtual
// linearisation point and Jacobian dI_k / dV(node_j).
void evalNonlinear(const Element& e, const DeviceState& st, DeviceEval& ev) {
    ev = DeviceEval{};
    const double Vt = kThermalVoltage;
    switch (e.type) {
    case ElementType::Diode: {
        ev.n = 2;
        ev.nodes[0] = e.nodeA;
        ev.nodes[1] = e.nodeB;
        ev.vlin[0] = st.v0;
        ev.vlin[1] = 0.0;
        const double vd = st.v0;
        const double id = diodeCurrent(vd, e.diodeIs, e.diodeN) + kGmin * vd;
        const double gd = diodeConductance(vd, e.diodeIs, e.diodeN) + kGmin;
        ev.current[0] = id;
        ev.current[1] = -id;
        ev.jac[0][0] = gd;
        ev.jac[0][1] = -gd;
        ev.jac[1][0] = -gd;
        ev.jac[1][1] = gd;
        break;
    }
    case ElementType::Bjt: {
        const double s = e.pnp ? -1.0 : 1.0;
        const double vbe = st.v0;
        const double vbc = st.v1;
        const double e1 = std::exp(clampExpArg(vbe / Vt));
        const double e2 = std::exp(clampExpArg(vbc / Vt));
        const double gdF = e.bjtIs / Vt * e1 + kGmin;
        const double gdR = e.bjtIs / Vt * e2 + kGmin;
        const double IF = e.bjtIs * (e1 - 1.0) + kGmin * vbe;
        const double IR = e.bjtIs * (e2 - 1.0) + kGmin * vbc;
        const double IB = IF / e.bjtBf + IR / e.bjtBr;
        const double IC = IF - IR * (1.0 + 1.0 / e.bjtBr);
        const double IE = -(IB + IC);
        const double aB = gdF / e.bjtBf;
        const double bB = gdR / e.bjtBr;
        const double aC = gdF;
        const double bC = -gdR * (1.0 + 1.0 / e.bjtBr);
        const double aE = -(aB + aC);
        const double bE = -(bB + bC);

        ev.n = 3;
        ev.nodes[0] = e.nodeA;  // collector
        ev.nodes[1] = e.nodeB;  // base
        ev.nodes[2] = e.nodeC;  // emitter
        ev.vlin[0] = s * (vbe - vbc);  // Vc with Ve = 0
        ev.vlin[1] = s * vbe;          // Vb
        ev.vlin[2] = 0.0;              // Ve
        ev.current[0] = s * IC;
        ev.current[1] = s * IB;
        ev.current[2] = s * IE;

        // columns: 0 = C(nodeA), 1 = B(nodeB), 2 = E(nodeC)
        // rows   : 0 = C, 1 = B, 2 = E
        ev.jac[0][0] = -bC;
        ev.jac[0][1] = aC + bC;
        ev.jac[0][2] = -aC;
        ev.jac[1][0] = -bB;
        ev.jac[1][1] = aB + bB;
        ev.jac[1][2] = -aB;
        ev.jac[2][0] = -bE;
        ev.jac[2][1] = aE + bE;
        ev.jac[2][2] = -aE;
        break;
    }
    case ElementType::Mosfet:
    case ElementType::Jfet: {
        const double s = e.pnp ? -1.0 : 1.0;
        const double vgs = st.v0;
        const double vds = st.v1;
        double id = 0.0, gm = 0.0, gds = 0.0;
        const bool mos = (e.type == ElementType::Mosfet);
        const double vto = s * (mos ? e.mosVto : e.jfetVto);  // effective threshold
        const double kpar = mos ? e.mosKp : e.jfetBeta;
        const double lambda = mos ? e.mosLambda : e.jfetLambda;
        if (vds >= 0.0) {
            if (mos) mosCore(vgs, vds, vto, kpar, lambda, id, gm, gds);
            else jfetCore(vgs, vds, vto, kpar, lambda, id, gm, gds);
        } else {
            // swap drain/source roles for reverse vds
            const double vgs2 = vgs - vds;
            const double vds2 = -vds;
            double id2 = 0.0, gm2 = 0.0, gds2 = 0.0;
            if (mos) mosCore(vgs2, vds2, vto, kpar, lambda, id2, gm2, gds2);
            else jfetCore(vgs2, vds2, vto, kpar, lambda, id2, gm2, gds2);
            id = -id2;
            gm = -gm2;
            gds = gm2 + gds2;
        }
        id += kGmin * vds;
        gds += kGmin;

        ev.n = 3;
        ev.nodes[0] = e.nodeA;  // drain
        ev.nodes[1] = e.nodeB;  // gate
        ev.nodes[2] = e.nodeC;  // source
        ev.vlin[0] = s * vds;
        ev.vlin[1] = s * vgs;
        ev.vlin[2] = 0.0;
        ev.current[0] = s * id;
        ev.current[1] = 0.0;
        ev.current[2] = -s * id;

        // columns: 0 = D, 1 = G, 2 = S
        ev.jac[0][0] = gds;
        ev.jac[0][1] = gm;
        ev.jac[0][2] = -(gm + gds);
        ev.jac[2][0] = -gds;
        ev.jac[2][1] = -gm;
        ev.jac[2][2] = gm + gds;
        break;
    }
    default:
        break;
    }
}

// ---------------------------------------------------------------------------
// Real MNA assembly + Newton driver (DC / transient)
// ---------------------------------------------------------------------------

struct TransientCtx {
    double dt = 0.0;
    double t = 0.0;
    bool trap = false;
    const std::vector<double>* sV = nullptr;  // per-element companion history voltage
    const std::vector<double>* sI = nullptr;  // per-element companion history current
};

// Assemble one real MNA system. `nodeGuess` is the linearisation point for
// nonlinear devices; `swClosed` holds the switch state per element.
bool solveRealSystem(const std::vector<Element>& elements, int nodeCount, bool dcMode,
                     const std::vector<double>& nodeGuess,
                     const std::vector<DeviceState>& devStates,
                     const std::vector<char>& swClosed, const TransientCtx* tr,
                     std::vector<double>& outNodeV, std::vector<double>& outX,
                     std::vector<int>& outBranchIdx, bool smoothSw = false,
                     bool gminDiag = false) {
    const int branchCount = countBranches(elements, dcMode);
    const int size = nodeCount + branchCount;
    DenseMatrix<double> A(size);
    std::vector<double> rhs(static_cast<std::size_t>(size), 0.0);
    const std::vector<int> branchIdx = branchIndices(elements, dcMode, nodeCount);
    const std::size_t nElem = elements.size();

    for (std::size_t i = 0; i < nElem; ++i) {
        const Element& e = elements[i];
        switch (e.type) {
        case ElementType::Resistor:
            stampConductance(A, e.nodeA, e.nodeB, 1.0 / e.value);
            break;
        case ElementType::Capacitor:
            if (!dcMode && tr) {
                const double geq = tr->trap ? 2.0 * e.value / tr->dt : e.value / tr->dt;
                stampConductance(A, e.nodeA, e.nodeB, geq);
                const double svi = (*tr->sV)[i];
                const double sii = (*tr->sI)[i];
                const double ieq = tr->trap ? (geq * svi + sii) : (geq * svi);
                injectCurrent(rhs, e.nodeA, e.nodeB, ieq);
            }
            break;  // open circuit in DC
        case ElementType::Inductor:
            if (dcMode) {
                stampBranch(A, rhs, branchIdx[i], e.nodeA, e.nodeB, 0.0);
            } else if (tr) {
                const double geq = tr->trap ? tr->dt / (2.0 * e.value) : tr->dt / e.value;
                stampConductance(A, e.nodeA, e.nodeB, geq);
                const double svi = (*tr->sV)[i];
                const double sii = (*tr->sI)[i];
                const double ieq = tr->trap ? -(sii + geq * svi) : -sii;
                injectCurrent(rhs, e.nodeA, e.nodeB, ieq);
            }
            break;
        case ElementType::VoltageSource:
            stampBranch(A, rhs, branchIdx[i], e.nodeA, e.nodeB,
                        (dcMode || !tr) ? e.value : sourceValueAt(e, tr->t));
            break;
        case ElementType::CurrentSource:
            injectCurrent(rhs, e.nodeA, e.nodeB,
                          (dcMode || !tr) ? e.value : sourceValueAt(e, tr->t));
            break;
        case ElementType::Vcvs:
        case ElementType::OpAmp: {
            const int idx = branchIdx[i];
            const double gain = (e.type == ElementType::OpAmp && e.value == 0.0) ? 1e6 : e.value;
            if (e.nodeA > 0) A[e.nodeA - 1][idx] += 1.0;
            if (e.nodeB > 0) A[e.nodeB - 1][idx] -= 1.0;
            if (e.nodeA > 0) A[idx][e.nodeA - 1] += 1.0;
            if (e.nodeB > 0) A[idx][e.nodeB - 1] -= 1.0;
            if (e.ctrlA > 0) A[idx][e.ctrlA - 1] -= gain;
            if (e.ctrlB > 0) A[idx][e.ctrlB - 1] += gain;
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
        case ElementType::Switch: {
            if (smoothSw) {
                // Smooth (soft) switch: conductance varies continuously with
                // the control voltage so the very first solve of a bistable
                // switch network (sequential-IC latch loops) has a well
                // defined trajectory instead of locking onto an arbitrary
                // oscillation phase.  The logistic transition width (~1 V)
                // keeps clean 0/5 V controls essentially fully on/off.
                const double vc = nodeVoltage(nodeGuess, e.ctrlA) - nodeVoltage(nodeGuess, e.ctrlB);
                // gentle slope: a steep logistic makes the fixed-point
                // iteration cycle between the two logic wells; ~2 V width
                // converges while clean 0/5 V controls still saturate
                const double t = 1.0 / (1.0 + std::exp(-(vc - e.switchVth)));
                const double g = 1.0 / e.switchRoff + t * (1.0 / e.switchRon - 1.0 / e.switchRoff);
                if (gCao2SwDebug)
                    std::fprintf(stderr, "[smooth %zu vc=%.3g vth=%.3g g=%.3g]\n", i, vc,
                                 e.switchVth, g);
                stampConductance(A, e.nodeA, e.nodeB, g);
            } else {
                const bool closed = swClosed[i] != 0;
                const double g = closed ? 1.0 / e.switchRon : 1.0 / e.switchRoff;
                stampConductance(A, e.nodeA, e.nodeB, g);
            }
            break;
        }
        case ElementType::Diode:
        case ElementType::Bjt:
        case ElementType::Mosfet:
        case ElementType::Jfet: {
            DeviceEval ev;
            evalNonlinear(e, devStates[i], ev);
            for (int k = 0; k < ev.n; ++k) {
                const int nk = ev.nodes[k];
                if (nk <= 0) continue;
                double acc = -ev.current[k];
                for (int j = 0; j < ev.n; ++j) acc += ev.jac[k][j] * ev.vlin[j];
                rhs[static_cast<std::size_t>(nk - 1)] += acc;
                for (int j = 0; j < ev.n; ++j) {
                    const int nj = ev.nodes[j];
                    if (nj > 0) A[static_cast<std::size_t>(nk - 1)][static_cast<std::size_t>(nj - 1)] +=
                                    ev.jac[k][j];
                }
            }
            break;
        }
        }
    }

    // GMIN: a small conductance from every node to ground (SPICE-style).
    // Keeps nodes that are only referenced through cutoff transistors or
    // switch roff well-conditioned; without it the LU solve amplifies
    // round-off noise by ~1/kGmin on such nodes and the Newton iteration
    // diverges or converges to false mid-rail states.  Only applied when
    // nonlinear devices or switches are present: purely resistive networks
    // are well-conditioned and must keep their exact analytic solution.
    if (gminDiag)
        for (int n = 1; n <= nodeCount; ++n)
            A[static_cast<std::size_t>(n - 1)][static_cast<std::size_t>(n - 1)] += kGmin;

    if (gCao2SwDebug) {
        double minDiag = 1e30;
        int minIdx = -1;
        for (int n = 1; n <= nodeCount; ++n) {
            const double d = std::fabs(A[static_cast<std::size_t>(n - 1)]
                                       [static_cast<std::size_t>(n - 1)]);
            if (d < minDiag) {
                minDiag = d;
                minIdx = n;
            }
        }
        std::fprintf(stderr, "[sys] minDiag=%.3g node=%d rhs3=%.3g\n", minDiag, minIdx,
                     rhs[2]);
    }
    std::vector<double> x;
    if (!solveDense(A, rhs, x)) return false;

    outNodeV.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    for (int n = 1; n <= nodeCount; ++n)
        outNodeV[static_cast<std::size_t>(n)] = x[static_cast<std::size_t>(n - 1)];
    outX = std::move(x);
    outBranchIdx = branchIdx;
    (void)nodeGuess;
    return true;
}

struct RealSolveResult {
    bool ok = false;
    std::vector<double> nodeV;       // size nodeCount+1
    std::vector<double> x;           // raw MNA unknowns
    std::vector<int> branchIdx;      // per-element branch unknown index (-1)
    std::vector<char> swClosed;      // final switch states
};

// SPICE-style pn-junction voltage limiting (DEVlim): damps forward-bias
// jumps of exponential junctions.  Applied only to diode/BJT junction
// voltages; MOS devices use plain Newton-Raphson (their polynomial model is
// well behaved and limiting the linearisation point would desynchronise it
// from the iterate).
double pnjlim(double vnew, double vold, double vt, double vcrit) {
    if (vnew > vcrit && std::fabs(vnew - vold) > vt + vt) {
        if (vold > 0.0) {
            const double arg = (vnew - vold) / vt;
            vnew = vold + vt * (2.0 + std::log(arg > 1.0 ? arg : 1.0));
        } else {
            vnew = vcrit;
        }
    }
    return vnew;
}

RealSolveResult solveRealNewton(const std::vector<Element>& elements, int nodeCount, bool dcMode,
                                const TransientCtx* tr,
                                const std::vector<double>& initialGuess,
                                const std::vector<char>& initialSw, bool smoothSw = false) {
    RealSolveResult r;
    bool hasNl = false;
    bool hasSw = false;
    for (const Element& e : elements) {
        if (isNonlinear(e.type)) hasNl = true;
        if (e.type == ElementType::Switch) hasSw = true;
    }
    const std::size_t nElem = elements.size();
    std::vector<double> guess = initialGuess;
    if (static_cast<int>(guess.size()) != nodeCount + 1)
        guess.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    guess[0] = 0.0;
    std::vector<char> sw = initialSw;
    if (sw.size() != nElem) sw.assign(nElem, 0);

    if (!hasNl && !hasSw) {
        std::vector<DeviceState> devStates(nElem);
        return [&]() {
            std::vector<double> nodeV, x;
            std::vector<int> bi;
            if (solveRealSystem(elements, nodeCount, dcMode, guess, devStates, sw, tr, nodeV, x,
                                bi, false, false)) {
                r.ok = true;
                r.nodeV = std::move(nodeV);
                r.x = std::move(x);
                r.branchIdx = std::move(bi);
                r.swClosed = sw;
            }
            return r;
        }();
    }

    // Initialise device states from the initial node voltage guess.
    std::vector<DeviceState> devStates(nElem);
    for (std::size_t i = 0; i < nElem; ++i) {
        if (isNonlinear(elements[i].type))
            devStates[i] = deviceStateFromNodes(elements[i], guess);
    }

    int maxIter = 300;
    // Bistable circuits (cross-coupled latches built from switch-based gate
    // chips) have no single-valued DC state: the switch-state iteration can
    // oscillate forever between the two wells.  If switches are still
    // toggling after kSwFreezeIter iterations, freeze their states and let
    // the remaining Newton loop converge to the nearest consistent solution.
    const int kSwFreezeIter = 48;
    bool swFrozen = false;
    int itersUsed = 0;
    double lastMaxDiff = 0.0;
    bool lastSwChanged = false;
    bool everDamped = false;
    // damped steps (see below) make slow but steady progress at >=5% of the
    // raw update per iteration; give them 4x the budget before declaring
    // failure, otherwise stiff exponential transitions (BJT gate chains fed
    // by an instantly-changed input source) run out of iterations mid-crawl
    const int maxIterDamped = 4 * maxIter;
    for (int iter = 0; iter < maxIter;) {
        itersUsed = iter + 1;
        // Standard Newton-Raphson: linearise every nonlinear device AT the
        // current iterate.  Linearising from a lagging, separately limited
        // device-state vector instead makes the linear system inconsistent
        // with the iterate (gm * (vlin - v) residual terms reach ampere
        // scale), which ill-conditioned rows then amplify to hundreds of
        // volts and the iteration diverges or locks onto false mid-rail
        // states.  Exponential junctions (diodes, BJT) are the one
        // exception: their implied junction voltages get SPICE pnjlim
        // damping relative to the previous iterate, which tames the
        // exponential without desynchronising the polynomial MOS devices.
        for (std::size_t i = 0; i < nElem; ++i) {
            if (!isNonlinear(elements[i].type)) continue;
            const Element& e = elements[i];
            DeviceState nst = deviceStateFromNodes(e, guess);
            if (e.type == ElementType::Diode) {
                const double vt = kThermalVoltage * e.diodeN;
                const double vcrit = vt * std::log(vt / (std::sqrt(2.0) * e.diodeIs));
                nst.v0 = pnjlim(nst.v0, devStates[i].v0, vt, vcrit);
            } else if (e.type == ElementType::Bjt) {
                const double vcrit =
                    kThermalVoltage * std::log(kThermalVoltage / (std::sqrt(2.0) * e.bjtIs));
                nst.v0 = pnjlim(nst.v0, devStates[i].v0, kThermalVoltage, vcrit);
                nst.v1 = pnjlim(nst.v1, devStates[i].v1, kThermalVoltage, vcrit);
            }
            devStates[i] = nst;
        }
        std::vector<double> newV, x;
        std::vector<int> bi;
        if (!solveRealSystem(elements, nodeCount, dcMode, guess, devStates, sw, tr, newV, x, bi,
                             smoothSw, hasNl || hasSw)) {
            if (gCao2SwDebug) std::fprintf(stderr, "[solveRealSystem fail]\n");
            return r;
        }

        // Reject ill-conditioned linear solves: nodes whose only reference is
        // a cutoff transistor's gmin floor can produce nonsense voltages that
        // derail the iteration (they may even "converge" to a false mid-rail
        // state).  First damp the step: if the raw update pushes any node
        // beyond the excursion bound, scale the whole step back so the worst
        // node lands on the bound.  This keeps the Newton direction intact
        // (global-convergence behaviour) while taming exponential blowups;
        // only an iterate that is still out of bounds after damping is
        // treated as a failed solve so the caller's source/GMIN-stepping
        // fallbacks take over.
        {
            const double kVoltBound = 25.0;
            double scale = 1.0;
            for (int n = 1; n <= nodeCount; ++n) {
                const double v = newV[static_cast<std::size_t>(n)];
                const double g = guess[static_cast<std::size_t>(n)];
                if (std::fabs(v) <= kVoltBound) continue;
                const double span = std::fabs(v - g);
                if (span > 1e-12)
                    scale = std::min(scale, std::max(0.05, 1.0 - (std::fabs(v) - kVoltBound) / span));
            }
            if (scale < 1.0) {
                everDamped = true;
                for (int n = 1; n <= nodeCount; ++n) {
                    const double g = guess[static_cast<std::size_t>(n)];
                    newV[static_cast<std::size_t>(n)] =
                        g + scale * (newV[static_cast<std::size_t>(n)] - g);
                }
                if (gCao2SwDebug)
                    std::fprintf(stderr, "[step damp x=%.3g]\n", scale);
            }
        }
        for (int n = 1; n <= nodeCount; ++n) {
            if (!(std::fabs(newV[static_cast<std::size_t>(n)]) < 1000.0)) {
                if (gCao2SwDebug) std::fprintf(stderr, "[bound reject node=%d V=%.3g]\n", n,
                                               newV[static_cast<std::size_t>(n)]);
                return r;
            }
        }

        bool swChanged = false;
        if (!smoothSw && !swFrozen) {
            for (std::size_t i = 0; i < nElem; ++i) {
                if (elements[i].type != ElementType::Switch) continue;
                const Element& e = elements[i];
                const double vc = nodeVoltage(newV, e.ctrlA) - nodeVoltage(newV, e.ctrlB);
                char closed;
                if (e.switchHys > 0.0) {
                    closed =
                        sw[i] ? (vc > e.switchVth - e.switchHys) : (vc > e.switchVth + e.switchHys);
                } else {
                    closed = (vc > e.switchVth);
                }
                if (gCao2SwDebug && iter < 2)
                    std::fprintf(stderr, "[sw %zu vc=%.3g vth=%.3g hys=%.3g cur=%d new=%d]\n", i,
                                 vc, e.switchVth, e.switchHys, (int)sw[i], (int)closed);
                if (closed != sw[i]) {
                    sw[i] = closed;
                    swChanged = true;
                }
            }
            if (swChanged && iter >= kSwFreezeIter) swFrozen = true;
        }

        double maxDiff = 0.0;
        double maxV = 0.0;
        for (int n = 1; n <= nodeCount; ++n)
            maxV = std::max(maxV, std::fabs(newV[static_cast<std::size_t>(n)]));
        if (smoothSw) {
            // smooth switches are voltage-dependent conductances, so measure
            // plain node-voltage movement between iterations
            for (int n = 1; n <= nodeCount; ++n)
                maxDiff = std::max(maxDiff, std::fabs(newV[static_cast<std::size_t>(n)] -
                                                      guess[static_cast<std::size_t>(n)]));
        } else if (hasNl) {
            for (std::size_t i = 0; i < nElem; ++i) {
                if (!isNonlinear(elements[i].type)) continue;
                const DeviceState nst = deviceStateFromNodes(elements[i], newV);
                maxDiff = std::max(maxDiff, std::fabs(nst.v0 - devStates[i].v0));
                if (elements[i].type != ElementType::Diode)
                    maxDiff = std::max(maxDiff, std::fabs(nst.v1 - devStates[i].v1));
            }
        }
        const double tol = 1e-9 * (1.0 + maxV);
        lastMaxDiff = maxDiff;
        lastSwChanged = swChanged;
        if (gCao2SwDebug) {
            int argN = 1;
            for (int n = 1; n <= nodeCount; ++n)
                if (std::fabs(newV[static_cast<std::size_t>(n)]) >
                    std::fabs(newV[static_cast<std::size_t>(argN)]))
                    argN = n;
            std::fprintf(stderr, "[it %d] maxDiff=%.3g maxV=%.3g node=%d V=%.3g\n", iter, maxDiff,
                         maxV, argN, newV[static_cast<std::size_t>(argN)]);
        }
        if (!swChanged && (smoothSw ? maxDiff <= tol : (!hasNl || maxDiff <= tol))) {
            r.ok = true;
            r.nodeV = std::move(newV);
            r.x = std::move(x);
            r.branchIdx = std::move(bi);
            r.swClosed = std::move(sw);
            return r;
        }

        for (int n = 1; n <= nodeCount; ++n)
            guess[static_cast<std::size_t>(n)] = newV[static_cast<std::size_t>(n)];
        ++iter;
        if (everDamped && iter == maxIter) maxIter = maxIterDamped;  // extend once
    }
    if (gCao2SwDebug)
        std::fprintf(stderr, "[newton fail] iters=%d swFrozen=%d hasNl=%d lastSwChanged=%d lastMaxDiff=%.3g\n",
                     itersUsed, swFrozen ? 1 : 0, hasNl ? 1 : 0, lastSwChanged ? 1 : 0,
                     lastMaxDiff);
    return r;
}

// Source-stepping fallback for bistable circuits (latches / flip-flops built
// from gate-chip subcircuits): their DC state is not uniquely defined, so a
// cold Newton solve can diverge or oscillate.  Ramp all independent sources
// from ~0 to full value, warm-starting each stage; the circuit settles into
// one of its stable states along the way.  Only used when the direct solve
// fails, so well-behaved circuits are unaffected.
RealSolveResult sourceSteppedSolve(const std::vector<Element>& elements, int nodeCount, bool dcMode,
                                   const TransientCtx* tr, const std::vector<double>& guess,
                                   const std::vector<char>& initialSw) {
    static const double kFactors[] = {0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.75, 0.9, 1.0};
    const std::size_t nElem = elements.size();
    std::vector<Element> scaled = elements;
    std::vector<double> base(static_cast<std::size_t>(nElem));
    for (std::size_t i = 0; i < nElem; ++i) base[i] = scaled[i].value;
    std::vector<double> g = guess;
    if (static_cast<int>(g.size()) != nodeCount + 1) g.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    g[0] = 0.0;
    std::vector<char> sw = initialSw;
    if (sw.size() != nElem) sw.assign(nElem, 0);
    RealSolveResult last;
    for (double f : kFactors) {
        for (std::size_t i = 0; i < nElem; ++i) {
            if (scaled[i].type == ElementType::VoltageSource ||
                scaled[i].type == ElementType::CurrentSource)
                scaled[i].value = base[i] * f;
        }
        RealSolveResult step = solveRealNewton(scaled, nodeCount, dcMode, tr, g, sw);
        if (gCao2SwDebug)
            std::fprintf(stderr, "[srcstep f=%.2g ok=%d]\n", f, step.ok ? 1 : 0);
        if (!step.ok) return RealSolveResult{};
        g = step.nodeV;
        sw = step.swClosed;
        last = std::move(step);
    }
    return last;
}

// GMIN-stepping fallback: parallel a large conductance from every node to
// ground to kill the loop gain of cross-coupled latches, then reduce it.
// Finishes with a clean solve warm-started from the last stepped solution so
// the returned result has no artificial elements in it (unless that final
// solve fails, in which case the last stepped result is used as-is).
RealSolveResult gminSteppedSolve(const std::vector<Element>& elements, int nodeCount, bool dcMode,
                                 const TransientCtx* tr, const std::vector<double>& guess,
                                 const std::vector<char>& initialSw, bool smoothSw = false) {
    // half-decade ladder: cross-coupled latch pairs snap between stages, and a
    // warm-started Newton only follows if the loop gain changes gradually
    static const double kGmins[] = {1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5,
                                    3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8};
    std::vector<double> g = guess;
    if (static_cast<int>(g.size()) != nodeCount + 1)
        g.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    g[0] = 0.0;
    std::vector<char> sw = initialSw;
    if (sw.size() != elements.size()) sw.assign(elements.size(), 0);
    RealSolveResult last;
    for (double gm : kGmins) {
        std::vector<Element> withG = elements;
        withG.reserve(elements.size() + static_cast<std::size_t>(nodeCount));
        for (int n = 1; n <= nodeCount; ++n) {
            Element shunt;
            shunt.type = ElementType::Resistor;
            shunt.nodeA = n;
            shunt.nodeB = 0;
            shunt.value = 1.0 / gm;
            withG.push_back(shunt);
        }
        // one retry at the same level: a failed stage often converges when
        // restarted from the (bad but finite) point it bailed out at
        RealSolveResult step = solveRealNewton(withG, nodeCount, dcMode, tr, g, sw, smoothSw);
        if (!step.ok) {
            if (gCao2SwDebug)
                std::fprintf(stderr, "[gminstep gm=%.0e retry]\n", gm);
            step = solveRealNewton(withG, nodeCount, dcMode, tr, g, sw, smoothSw);
        }
        if (gCao2SwDebug)
            std::fprintf(stderr, "[gminstep gm=%.0e ok=%d]\n", gm, step.ok ? 1 : 0);
        if (!step.ok) return RealSolveResult{};
        g = step.nodeV;
        sw = step.swClosed;
        last = std::move(step);
    }
    RealSolveResult clean = solveRealNewton(elements, nodeCount, dcMode, tr, g, sw, smoothSw);
    if (gCao2SwDebug)
        std::fprintf(stderr, "[gmin clean ok=%d]\n", clean.ok ? 1 : 0);
    return clean.ok ? clean : last;
}

// ---------------------------------------------------------------------------
// Element state extraction
// ---------------------------------------------------------------------------

ElementState buildElementState(const std::vector<Element>& elements, std::size_t i,
                               const std::vector<double>& nodeV, const std::vector<double>& x,
                               const std::vector<int>& branchIdx, const std::vector<char>& swClosed,
                               const std::vector<double>* reactiveCurrents) {
    const Element& e = elements[i];
    auto V = [&](int n) { return nodeVoltage(nodeV, n); };
    auto branchI = [&](int elemIndex) -> double {
        if (elemIndex < 0 || static_cast<std::size_t>(elemIndex) >= branchIdx.size()) return 0.0;
        const int bi = branchIdx[static_cast<std::size_t>(elemIndex)];
        if (bi < 0 || static_cast<std::size_t>(bi) >= x.size()) return 0.0;
        return x[static_cast<std::size_t>(bi)];
    };
    double ia = 0.0, ib = 0.0, ic = 0.0;
    bool three = false;
    switch (e.type) {
    case ElementType::Resistor:
        ia = (V(e.nodeA) - V(e.nodeB)) / e.value;
        ib = -ia;
        break;
    case ElementType::Capacitor:
        ia = reactiveCurrents ? (*reactiveCurrents)[i] : 0.0;
        ib = -ia;
        break;
    case ElementType::Inductor:
        ia = reactiveCurrents ? (*reactiveCurrents)[i] : branchI(static_cast<int>(i));
        ib = -ia;
        break;
    case ElementType::VoltageSource:
    case ElementType::Vcvs:
    case ElementType::Ccvs:
    case ElementType::OpAmp:
        ia = branchI(static_cast<int>(i));
        ib = -ia;
        break;
    case ElementType::CurrentSource:
        ia = -e.value;
        ib = e.value;
        break;
    case ElementType::Vccs:
        ia = e.value * (V(e.ctrlA) - V(e.ctrlB));
        ib = -ia;
        break;
    case ElementType::Cccs:
        ia = e.value * branchI(e.ctrlElem);
        ib = -ia;
        break;
    case ElementType::Switch: {
        const bool closed = swClosed.empty() ? false : (swClosed[i] != 0);
        const double g = closed ? 1.0 / e.switchRon : 1.0 / e.switchRoff;
        ia = g * (V(e.nodeA) - V(e.nodeB));
        ib = -ia;
        break;
    }
    case ElementType::Diode:
    case ElementType::Bjt:
    case ElementType::Mosfet:
    case ElementType::Jfet: {
        DeviceState ds = deviceStateFromNodes(e, nodeV);
        DeviceEval ev;
        evalNonlinear(e, ds, ev);
        if (ev.n >= 3) three = true;
        ia = ev.current[0];
        ib = ev.current[1];
        if (three) ic = ev.current[2];
        break;
    }
    }

    ElementState st;
    st.voltage = V(e.nodeA) - V(e.nodeB);
    st.current = ia;
    if (three) {
        st.terminalCurrents = {ia, ib, ic};
        st.power = V(e.nodeA) * ia + V(e.nodeB) * ib + V(e.nodeC) * ic;
    } else {
        st.terminalCurrents = {ia, ib};
        st.power = V(e.nodeA) * ia + V(e.nodeB) * ib;
    }
    return st;
}

std::vector<ElementState> buildAllElementStates(const std::vector<Element>& elements,
                                                const std::vector<double>& nodeV,
                                                const std::vector<double>& x,
                                                const std::vector<int>& branchIdx,
                                                const std::vector<char>& swClosed,
                                                const std::vector<double>* reactiveCurrents) {
    std::vector<ElementState> out;
    out.reserve(elements.size());
    for (std::size_t i = 0; i < elements.size(); ++i)
        out.push_back(buildElementState(elements, i, nodeV, x, branchIdx, swClosed,
                                        reactiveCurrents));
    return out;
}

std::complex<double> phasor(double mag, double phaseDeg) {
    const double rad = phaseDeg * kPi / 180.0;
    return std::complex<double>(mag * std::cos(rad), mag * std::sin(rad));
}

} // namespace

const char* version() { return "circuit-0.5"; }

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

// ---- diode helpers ----

double diodeCurrent(double v, double saturationCurrent, double ideality) {
    if (ideality <= 0.0) return 0.0;
    const double a = clampExpArg(v / (ideality * kThermalVoltage));
    return saturationCurrent * (std::exp(a) - 1.0);
}

double diodeConductance(double v, double saturationCurrent, double ideality) {
    if (ideality <= 0.0) return 0.0;
    const double a = clampExpArg(v / (ideality * kThermalVoltage));
    return (saturationCurrent / (ideality * kThermalVoltage)) * std::exp(a);
}

// ---- BJT / MOSFET / JFET helpers ----

double bjtCollectorCurrent(double vbe, double vbc, double saturationCurrent, double forwardBeta,
                           double reverseBeta) {
    if (forwardBeta <= 0.0 || reverseBeta <= 0.0) return 0.0;
    const double e1 = std::exp(clampExpArg(vbe / kThermalVoltage));
    const double e2 = std::exp(clampExpArg(vbc / kThermalVoltage));
    const double IF = saturationCurrent * (e1 - 1.0);
    const double IR = saturationCurrent * (e2 - 1.0);
    return IF - IR * (1.0 + 1.0 / reverseBeta);
}

double mosfetDrainCurrent(double vgs, double vds, double vto, double kp, double lambda) {
    double id = 0.0, gm = 0.0, gds = 0.0;
    if (vds >= 0.0) {
        mosCore(vgs, vds, vto, kp, lambda, id, gm, gds);
    } else {
        double id2 = 0.0, gm2 = 0.0, gds2 = 0.0;
        mosCore(vgs - vds, -vds, vto, kp, lambda, id2, gm2, gds2);
        id = -id2;
    }
    return id;
}

double jfetDrainCurrent(double vgs, double vds, double vto, double beta, double lambda) {
    double id = 0.0, gm = 0.0, gds = 0.0;
    if (vds >= 0.0) {
        jfetCore(vgs, vds, vto, beta, lambda, id, gm, gds);
    } else {
        double id2 = 0.0, gm2 = 0.0, gds2 = 0.0;
        jfetCore(vgs - vds, -vds, vto, beta, lambda, id2, gm2, gds2);
        id = -id2;
    }
    return id;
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

Element bjt(int c, int b, int eNode, bool pnp, double saturationCurrent, double forwardBeta,
            double reverseBeta) {
    Element e;
    e.type = ElementType::Bjt;
    e.nodeA = c;
    e.nodeB = b;
    e.nodeC = eNode;
    e.pnp = pnp;
    e.bjtIs = saturationCurrent;
    e.bjtBf = forwardBeta;
    e.bjtBr = reverseBeta;
    return e;
}

Element mosfet(int d, int g, int s, bool pmos, double vto, double kp, double lambda) {
    Element e;
    e.type = ElementType::Mosfet;
    e.nodeA = d;
    e.nodeB = g;
    e.nodeC = s;
    e.pnp = pmos;
    e.mosVto = vto;
    e.mosKp = kp;
    e.mosLambda = lambda;
    return e;
}

Element jfet(int d, int g, int s, bool pchannel, double vto, double beta, double lambda) {
    Element e;
    e.type = ElementType::Jfet;
    e.nodeA = d;
    e.nodeB = g;
    e.nodeC = s;
    e.pnp = pchannel;
    e.jfetVto = vto;
    e.jfetBeta = beta;
    e.jfetLambda = lambda;
    return e;
}

Element vcSwitch(int a, int b, int ctrlA, int ctrlB, double vth, double ron, double roff,
                 double hys) {
    Element e;
    e.type = ElementType::Switch;
    e.nodeA = a;
    e.nodeB = b;
    e.ctrlA = ctrlA;
    e.ctrlB = ctrlB;
    e.switchVth = vth;
    e.switchRon = ron;
    e.switchRoff = roff;
    e.switchHys = hys;
    return e;
}

Element opamp(int a, int b, int ctrlA, int ctrlB, double gain) {
    Element e;
    e.type = ElementType::OpAmp;
    e.nodeA = a;
    e.nodeB = b;
    e.ctrlA = ctrlA;
    e.ctrlB = ctrlB;
    e.value = gain;
    return e;
}

// ============================================================================
// DC operating point (MNA + damped Newton for nonlinear devices)
// ============================================================================

DcAnalysis dcAnalyze(const std::vector<Element>& elements, int nodeCount) {
    DcAnalysis res;
    if (!validateElements(elements, nodeCount)) return res;
    const std::vector<double> guess(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    const std::vector<char> sw(elements.size(), 0);
    RealSolveResult sr = solveRealNewton(elements, nodeCount, true, nullptr, guess, sw);
    if (!sr.ok) return res;
    res.ok = true;
    res.nodeVoltages = std::move(sr.nodeV);
    res.elements = buildAllElementStates(elements, res.nodeVoltages, sr.x, sr.branchIdx,
                                         sr.swClosed, nullptr);
    return res;
}

std::vector<double> dcSolve(const std::vector<Element>& elements, int nodeCount) {
    DcAnalysis a = dcAnalyze(elements, nodeCount);
    if (!a.ok) return {};
    return a.nodeVoltages;
}

// ============================================================================
// AC steady state (complex MNA, nonlinear devices linearised at DC op)
// ============================================================================

namespace {
AcAnalysis acAnalyzeImpl(const std::vector<Element>& elements, int nodeCount, double freq,
                         const std::vector<double>* opOverride) {
    using C = std::complex<double>;
    AcAnalysis res;
    if (!(freq > 0.0) || !std::isfinite(freq)) return res;
    if (!validateElements(elements, nodeCount)) return res;

    const double w = 2.0 * kPi * freq;
    const std::size_t nElem = elements.size();

    bool hasNl = false;
    bool hasSw = false;
    for (const Element& e : elements) {
        if (isNonlinear(e.type)) hasNl = true;
        if (e.type == ElementType::Switch) hasSw = true;
    }
    std::vector<double> opV(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    std::vector<char> sw(nElem, 0);
    if (opOverride) {
        if (opOverride->size() != static_cast<std::size_t>(nodeCount) + 1) return res;
        opV = *opOverride;
        for (std::size_t i = 0; i < nElem; ++i) {
            if (elements[i].type != ElementType::Switch) continue;
            const Element& e = elements[i];
            sw[i] = (nodeVoltage(opV, e.ctrlA) - nodeVoltage(opV, e.ctrlB)) > e.switchVth;
        }
    } else if (hasNl || hasSw) {
        RealSolveResult op = solveRealNewton(elements, nodeCount, true, nullptr, opV, sw);
        if (!op.ok) return res;
        opV = op.nodeV;
        sw = op.swClosed;
    }

    const int branchCount = countBranches(elements, false);
    const int size = nodeCount + branchCount;
    DenseMatrix<C> A(size);
    std::vector<C> rhs(static_cast<std::size_t>(size), C(0.0, 0.0));
    const std::vector<int> branchIdx = branchIndices(elements, false, nodeCount);

    for (std::size_t i = 0; i < nElem; ++i) {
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
        case ElementType::VoltageSource: {
            const int idx = branchIdx[i];
            stampBranchComplex(A, rhs, idx, e.nodeA, e.nodeB, phasor(e.value, e.phaseDeg));
            break;
        }
        case ElementType::CurrentSource: {
            const C ph = phasor(e.value, e.phaseDeg);
            if (e.nodeA > 0) rhs[static_cast<std::size_t>(e.nodeA - 1)] += ph;
            if (e.nodeB > 0) rhs[static_cast<std::size_t>(e.nodeB - 1)] -= ph;
            break;
        }
        case ElementType::Vcvs:
        case ElementType::OpAmp: {
            const int idx = branchIdx[i];
            const double gain = (e.type == ElementType::OpAmp && e.value == 0.0) ? 1e6 : e.value;
            if (e.nodeA > 0) A[static_cast<std::size_t>(e.nodeA - 1)][static_cast<std::size_t>(idx)] += 1.0;
            if (e.nodeB > 0) A[static_cast<std::size_t>(e.nodeB - 1)][static_cast<std::size_t>(idx)] -= 1.0;
            if (e.nodeA > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(e.nodeA - 1)] += 1.0;
            if (e.nodeB > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(e.nodeB - 1)] -= 1.0;
            if (e.ctrlA > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(e.ctrlA - 1)] -= gain;
            if (e.ctrlB > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(e.ctrlB - 1)] += gain;
            rhs[static_cast<std::size_t>(idx)] = C(0.0, 0.0);
            break;
        }
        case ElementType::Vccs:
            stampVccs(A, e.nodeA, e.nodeB, e.ctrlA, e.ctrlB, e.value);
            break;
        case ElementType::Cccs: {
            const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
            const C g(e.value, 0.0);
            if (e.nodeA > 0) A[static_cast<std::size_t>(e.nodeA - 1)][static_cast<std::size_t>(bi)] += g;
            if (e.nodeB > 0) A[static_cast<std::size_t>(e.nodeB - 1)][static_cast<std::size_t>(bi)] -= g;
            break;
        }
        case ElementType::Ccvs: {
            const int idx = branchIdx[i];
            const int bi = branchIdx[static_cast<std::size_t>(e.ctrlElem)];
            if (e.nodeA > 0) A[static_cast<std::size_t>(e.nodeA - 1)][static_cast<std::size_t>(idx)] += 1.0;
            if (e.nodeB > 0) A[static_cast<std::size_t>(e.nodeB - 1)][static_cast<std::size_t>(idx)] -= 1.0;
            if (e.nodeA > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(e.nodeA - 1)] += 1.0;
            if (e.nodeB > 0) A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(e.nodeB - 1)] -= 1.0;
            A[static_cast<std::size_t>(idx)][static_cast<std::size_t>(bi)] -= C(e.value, 0.0);
            rhs[static_cast<std::size_t>(idx)] = C(0.0, 0.0);
            break;
        }
        case ElementType::Switch: {
            const double g = sw[i] ? 1.0 / e.switchRon : 1.0 / e.switchRoff;
            stampConductance(A, e.nodeA, e.nodeB, C(g, 0.0));
            break;
        }
        case ElementType::Diode:
        case ElementType::Bjt:
        case ElementType::Mosfet:
        case ElementType::Jfet: {
            DeviceState ds = deviceStateFromNodes(e, opV);
            DeviceEval ev;
            evalNonlinear(e, ds, ev);
            for (int k = 0; k < ev.n; ++k) {
                const int nk = ev.nodes[k];
                if (nk <= 0) continue;
                for (int j = 0; j < ev.n; ++j) {
                    const int nj = ev.nodes[j];
                    if (nj > 0)
                        A[static_cast<std::size_t>(nk - 1)][static_cast<std::size_t>(nj - 1)] +=
                            C(ev.jac[k][j], 0.0);
                }
            }
            (void)branchIdx;
            break;
        }
        }
    }

    std::vector<C> x;
    if (!solveDenseComplex(A, rhs, x)) return res;

    res.nodeVoltages.assign(static_cast<std::size_t>(nodeCount) + 1, C(0.0, 0.0));
    for (int n = 1; n <= nodeCount; ++n)
        res.nodeVoltages[static_cast<std::size_t>(n)] = x[static_cast<std::size_t>(n - 1)];

    // ---- element phasor states ----
    auto V = [&](int n) -> C {
        return (n > 0 && static_cast<std::size_t>(n) < res.nodeVoltages.size())
                   ? res.nodeVoltages[static_cast<std::size_t>(n)]
                   : C(0.0, 0.0);
    };
    auto branchI = [&](int elemIndex) -> C {
        if (elemIndex < 0 || static_cast<std::size_t>(elemIndex) >= branchIdx.size())
            return C(0.0, 0.0);
        const int bi = branchIdx[static_cast<std::size_t>(elemIndex)];
        if (bi < 0 || static_cast<std::size_t>(bi) >= x.size()) return C(0.0, 0.0);
        return x[static_cast<std::size_t>(bi)];
    };
    res.elements.resize(nElem);
    for (std::size_t i = 0; i < nElem; ++i) {
        const Element& e = elements[i];
        C ia(0.0, 0.0), ib(0.0, 0.0), ic(0.0, 0.0);
        bool three = false;
        switch (e.type) {
        case ElementType::Resistor:
            ia = (V(e.nodeA) - V(e.nodeB)) / e.value;
            ib = -ia;
            break;
        case ElementType::Capacitor:
            ia = C(0.0, w * e.value) * (V(e.nodeA) - V(e.nodeB));
            ib = -ia;
            break;
        case ElementType::Inductor:
            ia = (V(e.nodeA) - V(e.nodeB)) / C(0.0, w * e.value);
            ib = -ia;
            break;
        case ElementType::VoltageSource:
        case ElementType::Vcvs:
        case ElementType::Ccvs:
        case ElementType::OpAmp:
            ia = branchI(static_cast<int>(i));
            ib = -ia;
            break;
        case ElementType::CurrentSource:
            ia = -phasor(e.value, e.phaseDeg);
            ib = -ia;
            break;
        case ElementType::Vccs:
            ia = e.value * (V(e.ctrlA) - V(e.ctrlB));
            ib = -ia;
            break;
        case ElementType::Cccs:
            ia = e.value * branchI(e.ctrlElem);
            ib = -ia;
            break;
        case ElementType::Switch: {
            const double g = sw[i] ? 1.0 / e.switchRon : 1.0 / e.switchRoff;
            ia = g * (V(e.nodeA) - V(e.nodeB));
            ib = -ia;
            break;
        }
        case ElementType::Diode:
        case ElementType::Bjt:
        case ElementType::Mosfet:
        case ElementType::Jfet: {
            DeviceState ds = deviceStateFromNodes(e, opV);
            DeviceEval ev;
            evalNonlinear(e, ds, ev);
            C cur[3] = {C(0.0, 0.0), C(0.0, 0.0), C(0.0, 0.0)};
            for (int k = 0; k < ev.n; ++k) {
                double acc = 0.0;  // linear map J*v (real entries)
                (void)acc;
                C sum(0.0, 0.0);
                for (int j = 0; j < ev.n; ++j)
                    sum += ev.jac[k][j] * V(ev.nodes[j]);
                cur[k] = sum;
            }
            three = (ev.n >= 3);
            ia = cur[0];
            ib = cur[1];
            if (three) ic = cur[2];
            break;
        }
        }
        AcElementState st;
        st.voltage = V(e.nodeA) - V(e.nodeB);
        st.current = ia;
        if (three)
            st.power = V(e.nodeA) * std::conj(ia) + V(e.nodeB) * std::conj(ib) +
                       V(e.nodeC) * std::conj(ic);
        else
            st.power = V(e.nodeA) * std::conj(ia) + V(e.nodeB) * std::conj(ib);
        res.elements[i] = st;
    }
    res.ok = true;
    return res;
}
} // namespace

AcAnalysis acAnalyze(const std::vector<Element>& elements, int nodeCount, double freq) {
    return acAnalyzeImpl(elements, nodeCount, freq, nullptr);
}

AcAnalysis acAnalyzeFromOp(const std::vector<Element>& elements, int nodeCount, double freq,
                           const std::vector<double>& dcOpNodeVoltages) {
    return acAnalyzeImpl(elements, nodeCount, freq, &dcOpNodeVoltages);
}

std::vector<std::complex<double>> acSolve(const std::vector<Element>& elements, int nodeCount,
                                          double freq) {
    AcAnalysis a = acAnalyze(elements, nodeCount, freq);
    if (!a.ok) return {};
    return a.nodeVoltages;
}

// ============================================================================
// Transient analysis: incremental session + batch wrapper (companion models)
// ============================================================================

TransientSession::TransientSession(const std::vector<Element>& elements, int nodeCount, double dt,
                                   IntegrationMethod method) {
    configure(elements, nodeCount, dt, method);
}

bool TransientSession::configure(const std::vector<Element>& elements, int nodeCount, double dt,
                                 IntegrationMethod method) {
    elements_.clear();
    sV_.clear();
    sI_.clear();
    sw_.clear();
    prevV_.clear();
    nodeVoltages_.clear();
    states_.clear();
    nodeCount_ = nodeCount;
    dt_ = dt;
    method_ = method;
    step_ = 0;
    valid_ = false;
    if (!(dt > 0.0) || !std::isfinite(dt)) return false;
    if (!validateElements(elements, nodeCount)) return false;

    elements_ = elements;
    const std::size_t nElem = elements_.size();
    sV_.assign(nElem, 0.0);
    sI_.assign(nElem, 0.0);
    sw_.assign(nElem, 0);
    prevV_.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    nodeVoltages_.assign(static_cast<std::size_t>(nodeCount) + 1, 0.0);
    states_.assign(nElem, ElementState{});
    valid_ = true;
    return true;
}

double TransientSession::time() const { return static_cast<double>(step_) * dt_; }

bool TransientSession::advance() {
    if (!valid_) return false;
    const bool trap = (method_ == IntegrationMethod::Trapezoidal);

    TransientCtx tc;
    tc.dt = dt_;
    tc.t = static_cast<double>(step_ + 1) * dt_;
    tc.trap = trap;
    tc.sV = &sV_;
    tc.sI = &sI_;

    if (gCao2SwDebug) std::fprintf(stderr, "[step %d]\n", step_ + 1);
    RealSolveResult sr;
    bool smoothPowerUp = false;
    if (step_ == 0) {
        // Power-up trajectory: solve the first step with smoothly varying
        // switch conductances (plus GMIN stepping to kill the loop gain of
        // bistable latch loops) so sequential ICs settle continuously into
        // the bias-selected well.  A cold discrete solve would instead lock
        // onto an arbitrary oscillation phase of the switch-state fixed-point
        // iteration and freeze a contradictory configuration (0 V / 0 V
        // latch outputs).
        smoothPowerUp = true;
        sr = solveRealNewton(elements_, nodeCount_, false, &tc, prevV_, sw_, true);
        if (!sr.ok) sr = gminSteppedSolve(elements_, nodeCount_, false, &tc, prevV_, sw_, true);
        if (!sr.ok) smoothPowerUp = false;  // fall through to the discrete chain
    }
    if (!smoothPowerUp) {
        sr = solveRealNewton(elements_, nodeCount_, false, &tc, prevV_, sw_);
        if (!sr.ok) {
            // bistable gate-chip latches may have no well-defined cold state:
            // retry with source stepping and then GMIN stepping before giving up
            sr = sourceSteppedSolve(elements_, nodeCount_, false, &tc, prevV_, sw_);
            if (!sr.ok) sr = gminSteppedSolve(elements_, nodeCount_, false, &tc, prevV_, sw_);
        }
    }
    if (!sr.ok) return false;
    if (smoothPowerUp) {
        // Discretise the switch states for the following steps but KEEP the
        // smooth solution's voltages for this step: re-solving discretely
        // here would let the bistable latch loops oscillate/freeze again and
        // destroy the well the smooth solve selected.  From step 2 on the
        // discrete solver warm-starts from these consistent states.
        std::vector<char> dsw = sw_;
        if (static_cast<int>(dsw.size()) != static_cast<int>(elements_.size()))
            dsw.assign(elements_.size(), 0);
        for (std::size_t i = 0; i < elements_.size(); ++i) {
            if (elements_[i].type != ElementType::Switch) continue;
            const Element& e = elements_[i];
            const double vc = nodeVoltage(sr.nodeV, e.ctrlA) - nodeVoltage(sr.nodeV, e.ctrlB);
            const double band = e.switchHys > 0.0 ? e.switchHys : 0.0;
            dsw[i] = (vc > e.switchVth + band) ? 1 : ((vc < e.switchVth - band) ? 0 : dsw[i]);
        }
        sr.swClosed = std::move(dsw);
    }
    sw_ = sr.swClosed;

    // advance reactive element states using the pre-update companion history
    const std::size_t nElem = elements_.size();
    for (std::size_t i = 0; i < nElem; ++i) {
        const Element& e = elements_[i];
        if (e.type != ElementType::Capacitor && e.type != ElementType::Inductor) continue;
        const double vNew =
            nodeVoltage(sr.nodeV, e.nodeA) - nodeVoltage(sr.nodeV, e.nodeB);
        if (e.type == ElementType::Capacitor) {
            const double geq = trap ? 2.0 * e.value / dt_ : e.value / dt_;
            const double iNew = trap ? (geq * (vNew - sV_[i]) - sI_[i]) : (geq * (vNew - sV_[i]));
            sV_[i] = vNew;
            sI_[i] = iNew;
        } else {
            const double geq = trap ? dt_ / (2.0 * e.value) : dt_ / e.value;
            const double iNew = trap ? (sI_[i] + geq * (vNew + sV_[i])) : (sI_[i] + geq * vNew);
            sV_[i] = vNew;
            sI_[i] = iNew;
        }
    }

    states_ = buildAllElementStates(elements_, sr.nodeV, sr.x, sr.branchIdx, sw_, &sI_);
    prevV_ = std::move(sr.nodeV);
    nodeVoltages_ = prevV_;
    ++step_;
    return true;
}

bool TransientSession::setElementValue(int index, double value) {
    if (!valid_ || index < 0 || static_cast<std::size_t>(index) >= elements_.size()) return false;
    const std::size_t i = static_cast<std::size_t>(index);
    const Element saved = elements_[i];
    elements_[i].value = value;
    if (!validateElements(elements_, nodeCount_)) {
        elements_[i] = saved;
        return false;
    }
    return true;
}

bool TransientSession::setElement(int index, const Element& e) {
    if (!valid_ || index < 0 || static_cast<std::size_t>(index) >= elements_.size()) return false;
    const std::size_t i = static_cast<std::size_t>(index);
    const Element saved = elements_[i];
    elements_[i] = e;
    if (!validateElements(elements_, nodeCount_)) {
        elements_[i] = saved;
        return false;
    }
    if (e.type != saved.type) {
        sV_[i] = 0.0;
        sI_[i] = 0.0;
        sw_[i] = 0;
    }
    return true;
}

void TransientSession::reset() {
    if (!valid_) return;
    std::fill(sV_.begin(), sV_.end(), 0.0);
    std::fill(sI_.begin(), sI_.end(), 0.0);
    std::fill(sw_.begin(), sw_.end(), 0);
    std::fill(prevV_.begin(), prevV_.end(), 0.0);
    std::fill(nodeVoltages_.begin(), nodeVoltages_.end(), 0.0);
    std::fill(states_.begin(), states_.end(), ElementState{});
    step_ = 0;
}

TransientResult transientSolve(const std::vector<Element>& elements, int nodeCount, double dt,
                               int steps, IntegrationMethod method) {
    TransientResult res;
    if (!(dt > 0.0) || !std::isfinite(dt) || steps < 1) return res;
    TransientSession session(elements, nodeCount, dt, method);
    if (!session.valid()) return res;

    const std::size_t nElem = elements.size();
    const std::size_t nTime = static_cast<std::size_t>(steps) + 1;
    res.time.resize(nTime);
    for (int k = 0; k <= steps; ++k) res.time[static_cast<std::size_t>(k)] = k * dt;
    res.nodeVoltages.assign(static_cast<std::size_t>(nodeCount) + 1,
                            std::vector<double>(nTime, 0.0));
    res.elementVoltages.assign(nElem, std::vector<double>(nTime, 0.0));
    res.elementCurrents.assign(nElem, std::vector<double>(nTime, 0.0));

    for (int step = 1; step <= steps; ++step) {
        if (!session.advance()) return TransientResult{};
        const auto& nv = session.nodeVoltages();
        for (int n = 1; n <= nodeCount; ++n)
            res.nodeVoltages[static_cast<std::size_t>(n)][static_cast<std::size_t>(step)] =
                nv[static_cast<std::size_t>(n)];
        const auto& states = session.elementStates();
        for (std::size_t i = 0; i < nElem && i < states.size(); ++i) {
            res.elementVoltages[i][static_cast<std::size_t>(step)] = states[i].voltage;
            res.elementCurrents[i][static_cast<std::size_t>(step)] = states[i].current;
        }
    }

    res.ok = true;
    return res;
}

// ============================================================================
// Thevenin equivalent
// ============================================================================

TheveninResult thevenin(const std::vector<Element>& elements, int nodeCount, int outA,
                        int outB) {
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
